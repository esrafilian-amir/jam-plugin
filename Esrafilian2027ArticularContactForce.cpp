/* -------------------------------------------------------------------------- *
 *                 Esrafilian2027ArticularContactForce.cpp                         *
 * -------------------------------------------------------------------------- *
 * The OpenSim API is a toolkit for musculoskeletal modeling and simulation.  *
 * See http://opensim.stanford.edu and the NOTICE file for more information.  *
 * OpenSim is developed at Stanford University and supported by the US        *
 * National Institutes of Health (U54 GM072970, R24 HD065690) and by DARPA    *
 * through the Warrior Web program.                                           *
 *                                                                            *
 * Author(s): Colin Smith                                                     *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may    *
 * not use this file except in compliance with the License. You may obtain a  *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.         *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */



//=============================================================================
// INCLUDES
//=============================================================================
#include <OpenSim/Simulation/Model/Model.h>
#include <OpenSim/Simulation/Model/BodySet.h>
#include <OpenSim/Common/Storage.h>
#include <OpenSim/Common/Constant.h>
#include <OpenSim/Common/PiecewiseLinearFunction.h>
#include <OpenSim/Common/GCVSpline.h>
#include "Esrafilian2027ArticularContactForce.h"
#include "Esrafilian2027BeamMeniscus.h"
#include "Esrafilian2027ContactMesh.h"
#include "Esrafilian2027DistanceField.h"
#include <map>
#include <mutex>
#include <cctype>
#include <cmath>

//=============================================================================
// USING
//=============================================================================
using namespace OpenSim;
using namespace SimTK;

//=============================================================================
// CONSTRUCTOR(S) 
//=============================================================================

Esrafilian2027ArticularContactForce::Esrafilian2027ArticularContactForce() : Force()
{
    setNull();
    constructProperties();
}

Esrafilian2027ArticularContactForce::Esrafilian2027ArticularContactForce(
    const std::string& name,
    Esrafilian2027ContactMesh& target_mesh,Esrafilian2027ContactMesh& casting_mesh)
{
    setNull();
    constructProperties();

    setName(name);

    updSocket<Esrafilian2027ContactMesh>("target_mesh").connect(target_mesh);
    updSocket<Esrafilian2027ContactMesh>("casting_mesh").connect(casting_mesh);
}

void Esrafilian2027ArticularContactForce::setNull()
{
    _distance_field_cache = std::make_shared<DistanceFieldCache>();
    setAuthors("Colin Smith");
    setReferences(
        "Smith, C. R., Won Choi, K., Negrut, D., & Thelen, D. G. (2018)."
        "Efficient computation of cartilage contact pressures within dynamic "
        "simulations of movement. Computer Methods in Biomechanics and "
        "Biomedical Engineering: Imaging & Visualization, 6(5), 491-498.");
}

void Esrafilian2027ArticularContactForce::constructProperties()
{
    constructProperty_min_proximity(0.00);
    constructProperty_max_proximity(0.01);
    constructProperty_elastic_foundation_formulation("nonlinear");
    constructProperty_use_lumped_contact_model(true);
    constructProperty_max_strain(0.8);
    constructProperty_frpve_warm_start(true);
    constructProperty_frpve_modulus();
    constructProperty_frpve_shear_modulus();
    constructProperty_frpve_casting_modulus();
    constructProperty_frpve_casting_shear_modulus();
    constructProperty_frpve_casting_spreading_exponent();
    constructProperty_frpve_thickness_exponent(1.0);
    constructProperty_frpve_reference_thickness(0.002);
    constructProperty_frpve_spreading_thickness_exponent(3.0);
    constructProperty_frpve_stiffening_onset();
    constructProperty_frpve_stiffening_sharpness();
    constructProperty_frpve_casting_stiffening_exponent();
    constructProperty_frpve_target_stiffening_exponent();
    constructProperty_frpve_target_modulus();
    constructProperty_frpve_target_shear_modulus();
    constructProperty_frpve_target_spreading_exponent();
    constructProperty_target_pressure_method("force_transfer");
    constructProperty_target_transfer_subdivision(2);
    constructProperty_contact_method("distance_field");
    constructProperty_field_voxel_size(0.001);
    constructProperty_field_edge_taper_width(0.003);
    constructProperty_field_grid_snap(true);
}

// Strain scale of the load-dependent spreading of the 'frpve' law: the
// spreading term of a layer is multiplied by (1 + e / onset)^m, e = overlap
// divided by the summed thickness. Fixed (unlike frpve_stiffening_onset): the
// fitted exponents m of the tissue table belong to this value.
static constexpr double kFrpveSpreadingOnset = 0.1;

// Factor on the depth of a triangle found with the distance field: 1 up to
// 80% of max_proximity, then down to 0 at max_proximity with a continuous
// slope. A triangle deeper than max_proximity has no contact (the distance
// field ends there); without the fade-out its force dropped to zero in one
// step, a jump that no integrator or solver of the beam meniscus shape can
// converge across.
static inline double depthLimitFade(double depth, double max_proximity)
{
    const double start = 0.8 * max_proximity;
    if (depth <= start) return 1.0;
    if (depth >= max_proximity) return 0.0;
    const double t = (depth - start) / (max_proximity - start);
    return 1.0 - t * t * (3.0 - 2.0 * t);
}

// Thickness of the layer of 'mesh' (the mesh of the distance field that gave
// q) at the query point: the trilinear weights of the 8 grid nodes times the
// thickness of the nearest triangle of each node. The thickness of the single
// nearest triangle (q.triangle) jumps where the nearest node switches to a
// triangle of another thickness; this is continuous in the position. Nodes
// without a triangle are left out and the weights renormalized. Returns -1 if
// no node has a triangle.
static double interpolatedThickness(const Esrafilian2027ContactMesh& mesh,
    const Esrafilian2027DistanceField::Query& q)
{
    double sum_w = 0.0, sum_h = 0.0;
    for (int k = 0; k < 8; ++k) {
        const int t = q.node_triangle[k];
        if (t < 0 || t >= mesh.getNumFaces()) { continue; }
        sum_w += q.node_weight[k];
        sum_h += q.node_weight[k] * mesh.getTriangleThickness(t);
    }
    return (sum_w > 0.0) ? sum_h / sum_w : -1.0;
}

// Signed distance grids of the meshes used as target (contact_method
// 'distance_field'), built on first use.
// The contact of the casting mesh at the last pose of the two mesh frames
// that was computed (contact_method distance_field). When only other bodies
// of the model moved since then (a perturbation of another joint), the two
// frames are exactly where they were and the stored contact is used again
// instead of the loops over the triangles. A new one is made whenever the
// system is built (extendAddToSystem), so it is never used across a change
// of the properties, and a copy of the force does not keep that of the
// original.
struct Esrafilian2027ArticularContactForce::PoseMemo {
    std::mutex mutex;
    bool valid = false;
    SimTK::Transform casting_in_ground, target_in_ground;
    SimTK::Vector proximity, pressure, energy;
    SimTK::Vector_<SimTK::Vec3> force, resultant;
    std::vector<int> target_triangle;
    int n_active = 0, n_contacting = 0, n_same = 0, n_neighbor = 0,
        n_different = 0;

    static bool same(const SimTK::Transform& a, const SimTK::Transform& b) {
        for (int i = 0; i < 3; ++i) {
            if (a.p()[i] != b.p()[i]) { return false; }
            for (int j = 0; j < 3; ++j) {
                if (a.R()[i][j] != b.R()[i][j]) { return false; }
            }
        }
        return true;
    }
};

struct Esrafilian2027ArticularContactForce::DistanceFieldCache {
    std::mutex mutex;
    // The contact force that owns this cache. A copy of a force gets the
    // pointer to the cache of the force it was copied from; it takes a cache
    // of its own in extendAddToSystem(). Otherwise the grids of every copy
    // (e.g. the model copy of each JointMechanicsTool run) would stay in the
    // cache of the first force for as long as that one lives.
    const void* owner = nullptr;
    // keyed by the contact force object and the mesh: two forces can have the
    // same target mesh with different max_proximity
    typedef std::pair<const void*, const Esrafilian2027ContactMesh*> Key;
    std::map<Key, std::shared_ptr<Esrafilian2027DistanceField>> fields;
    std::map<Key, double> signatures;
};

const Esrafilian2027DistanceField& Esrafilian2027ArticularContactForce::getDistanceField(
    const Esrafilian2027ContactMesh& mesh) const
{
    std::lock_guard<std::mutex> lock(_distance_field_cache->mutex);
    const DistanceFieldCache::Key key(this, &mesh);
    auto& slot = _distance_field_cache->fields[key];
    // rebuild if the mesh or the settings changed (the mesh object can be
    // the same after a new mesh_file was set)
    const SimTK::Vector_<SimTK::Vec3>& verts = mesh.getVertexLocations();
    double signature = get_field_voxel_size() * 1e3 + get_max_proximity() * 1e5 +
        getMinProximityUsed() * 1e4 +
        get_field_edge_taper_width() * 1e7 +
        (get_field_grid_snap() ? 1e9 : 0.0) +
        verts.size() * 1e-3;
    for (int k = 0; k < 8 && verts.size() > 0; ++k) {
        const SimTK::Vec3& v = verts[(int)((long long)(verts.size() - 1) * k / 7)];
        signature += (k + 1) * (v[0] * 1.3 + v[1] * 2.7 + v[2] * 5.1);
    }
    auto sig_it = _distance_field_cache->signatures.find(key);
    if (sig_it == _distance_field_cache->signatures.end() ||
        sig_it->second != signature) {
        slot.reset();
        _distance_field_cache->signatures[key] = signature;
    }
    if (!slot) {
        // shared with every contact force in the process that has the same
        // mesh and settings (the copies of this model), so the nodes are
        // computed once
        slot = Esrafilian2027DistanceField::getShared(
            mesh.getVertexLocations(), mesh.getTriangleConnectivity(),
            get_field_voxel_size(), std::max(get_max_proximity(), 0.0),
            get_field_edge_taper_width(), get_field_grid_snap());
        log_info("{}: distance field of '{}' at {} m{}.",
            getName(), mesh.getName(), slot->getVoxelSize(),
            slot->isClosed() ? " (closed mesh)" :
            " (open mesh, " + std::to_string(slot->getNumBoundaryEdges()) +
            " free edges)");
    }
    return *slot;
}

void Esrafilian2027ArticularContactForce::checkPropertyValues() const
{
    const std::string& formulation = get_elastic_foundation_formulation();
    OPENSIM_THROW_IF_FRMOBJ(formulation != "linear" && formulation != "nonlinear" &&
        formulation != "frpve",
        InvalidPropertyValue, getProperty_elastic_foundation_formulation().getName(),
        "elastic_foundation_formulation must be 'linear', 'nonlinear' or 'frpve', but "
        "it is '" + formulation + "'.");
    OPENSIM_THROW_IF_FRMOBJ(get_target_transfer_subdivision() < 1 ||
        get_target_transfer_subdivision() > 8, InvalidPropertyValue,
        getProperty_target_transfer_subdivision().getName(),
        "target_transfer_subdivision must be between 1 and 8.");
    const std::string& method = get_target_pressure_method();
    OPENSIM_THROW_IF_FRMOBJ(method != "force_transfer" && method != "ray_cast",
        InvalidPropertyValue, getProperty_target_pressure_method().getName(),
        "target_pressure_method must be 'force_transfer' or 'ray_cast', but "
        "it is '" + method + "'.");
    // 'frpve' is fitted and tested with the distance field only. The tools
    // check this before they run (checkModelContactSettings) and stop
    // cleanly; direct use of the class gets this exception.
    OPENSIM_THROW_IF_FRMOBJ(formulation == "frpve" &&
        get_contact_method() != "distance_field", Exception,
        frpveRayCastMessage(getName()));

    OPENSIM_THROW_IF_FRMOBJ(get_contact_method() != "ray_cast" &&
        get_contact_method() != "distance_field",
        InvalidPropertyValue, getProperty_contact_method().getName(),
        "contact_method must be 'ray_cast' or 'distance_field', but it is '" +
        get_contact_method() + "'.");

    OPENSIM_THROW_IF_FRMOBJ(!(get_field_voxel_size() > 0.0),
        InvalidPropertyValue, getProperty_field_voxel_size().getName(),
        "field_voxel_size must be greater than 0.");
    OPENSIM_THROW_IF_FRMOBJ(!(get_field_edge_taper_width() >= 0.0),
        InvalidPropertyValue, getProperty_field_edge_taper_width().getName(),
        "field_edge_taper_width must be 0 or greater.");

    OPENSIM_THROW_IF_FRMOBJ(!(get_max_strain() > 0.0 && get_max_strain() < 1.0),
        InvalidPropertyValue, getProperty_max_strain().getName(),
        "max_strain must be greater than 0 and less than 1.");

    // Numbers that are divided by (thickness, moduli, the strain scales of
    // the 'frpve' law): zero or negative values give NaN pressures
    if (formulation == "frpve") {
        OPENSIM_THROW_IF_FRMOBJ(
            !getProperty_frpve_stiffening_onset().empty() &&
            !(get_frpve_stiffening_onset() > 0.0),
            InvalidPropertyValue,
            getProperty_frpve_stiffening_onset().getName(),
            "frpve_stiffening_onset must be greater than 0.");
        OPENSIM_THROW_IF_FRMOBJ(
            !getProperty_frpve_stiffening_sharpness().empty() &&
            !(get_frpve_stiffening_sharpness() > 0.0),
            InvalidPropertyValue,
            getProperty_frpve_stiffening_sharpness().getName(),
            "frpve_stiffening_sharpness must be greater than 0.");
        OPENSIM_THROW_IF_FRMOBJ(!(get_frpve_reference_thickness() > 0.0),
            InvalidPropertyValue,
            getProperty_frpve_reference_thickness().getName(),
            "frpve_reference_thickness must be greater than 0.");
        auto positive = [&](const AbstractProperty& prop, double value) {
            OPENSIM_THROW_IF_FRMOBJ(!(value > 0.0), InvalidPropertyValue,
                prop.getName(), prop.getName() + " must be greater than 0 "
                "(it is " + std::to_string(value) + ").");
        };
        if (!getProperty_frpve_modulus().empty())
            positive(getProperty_frpve_modulus(), get_frpve_modulus());
        if (!getProperty_frpve_shear_modulus().empty())
            positive(getProperty_frpve_shear_modulus(),
                get_frpve_shear_modulus());
        if (!getProperty_frpve_casting_modulus().empty())
            positive(getProperty_frpve_casting_modulus(),
                get_frpve_casting_modulus());
        if (!getProperty_frpve_casting_shear_modulus().empty())
            positive(getProperty_frpve_casting_shear_modulus(),
                get_frpve_casting_shear_modulus());
        if (!getProperty_frpve_target_modulus().empty())
            positive(getProperty_frpve_target_modulus(),
                get_frpve_target_modulus());
        if (!getProperty_frpve_target_shear_modulus().empty())
            positive(getProperty_frpve_target_shear_modulus(),
                get_frpve_target_shear_modulus());
    }

    // The layers of the two meshes
    for (const char* socket : {"casting_mesh", "target_mesh"}) {
        if (!getSocket<Esrafilian2027ContactMesh>(socket).isConnected()) {
            continue;
        }
        const Esrafilian2027ContactMesh& mesh =
            getConnectee<Esrafilian2027ContactMesh>(socket);
        const std::string where = " (contact mesh '" + mesh.getName() + "')";
        if (mesh.get_use_variable_thickness()) {
            OPENSIM_THROW_IF_FRMOBJ(!(mesh.get_min_thickness() > 0.0 &&
                mesh.get_max_thickness() > 0.0 &&
                mesh.get_min_thickness() < mesh.get_max_thickness()),
                InvalidPropertyValue,
                mesh.getProperty_min_thickness().getName(),
                "min_thickness and max_thickness must be greater than 0, "
                "with min_thickness < max_thickness" + where + ".");
        }
        else {
            OPENSIM_THROW_IF_FRMOBJ(!(mesh.get_thickness() > 0.0),
                InvalidPropertyValue, mesh.getProperty_thickness().getName(),
                "thickness must be greater than 0" + where + ".");
        }
        if (formulation == "frpve") {
            OPENSIM_THROW_IF_FRMOBJ(
                (!mesh.getProperty_frpve_modulus().empty() &&
                    !(mesh.get_frpve_modulus() > 0.0)) ||
                (!mesh.getProperty_frpve_shear_modulus().empty() &&
                    !(mesh.get_frpve_shear_modulus() > 0.0)),
                InvalidPropertyValue,
                mesh.getProperty_frpve_modulus().getName(),
                "frpve_modulus and frpve_shear_modulus must be greater "
                "than 0" + where + ".");
        }
    }
}

namespace {

// Nonlinear elastic foundation (Bei and Fregly 2004) of one or two elastic
// layers in series, for the total overlap depth d of the layers:
//     d = h1 (1 - exp(-P/k1)) + h2 (1 - exp(-P/k2)),   k = (1-v)E/((1+v)(1-2v))
// Pass h2 = 0 for a single (lumped) layer.
//
// The relationship is only defined for strains (depth/thickness) below one, so
// the pressure is continued linearly (same slope) beyond the strain
// max_strain of a layer. The pressure and the energy are therefore finite,
// continuous and have a continuous derivative for any depth, and the energy is
// the integral of the pressure (dE/dd = A * P, with the energy per unit area
// returned here times the area A).
//
// The pressure is found with a Newton iteration started at the linear
// pressure. The depth is a concave increasing function of the pressure and
// the linear pressure is never larger than the solution, so the iteration
// converges monotonically (a bisection is the fallback).
//
// Returns the energy per unit area (J/m^2) and sets the pressure (Pa) and
// whether the strain cap was used.
double nonlinearElasticFoundation(double d, double h1, double k1, double h2,
        double k2, double max_strain, double& pressure, bool& capped) {

    const bool two_layers = h2 > 0.0;

    // depth, its slope w.r.t. the pressure and the energy per area
    auto depth = [&](double P) {
        double depth = h1 * (-std::expm1(-P / k1));
        if (two_layers) { depth += h2 * (-std::expm1(-P / k2)); }
        return depth;
    };
    auto slope = [&](double P) {
        double slope = h1 / k1 * std::exp(-P / k1);
        if (two_layers) { slope += h2 / k2 * std::exp(-P / k2); }
        return slope;
    };
    auto layer_energy = [](double P, double k, double h) {
        const double x = P / k;
        return k * h * (-std::expm1(-x) - x * std::exp(-x));
    };
    auto energy = [&](double P) {
        double energy = layer_energy(P, k1, h1);
        if (two_layers) { energy += layer_energy(P, k2, h2); }
        return energy;
    };

    // pressure at which the most strained layer reaches max_strain
    double P_cap = -k1 * std::log1p(-max_strain);
    if (two_layers) { P_cap = std::min(P_cap, -k2 * std::log1p(-max_strain)); }
    const double d_cap = depth(P_cap);

    capped = d > d_cap;
    if (capped) {
        const double excess = d - d_cap;
        const double stiffness = 1.0 / slope(P_cap);
        pressure = P_cap + stiffness * excess;
        return energy(P_cap) + P_cap * excess + 0.5 * stiffness * excess * excess;
    }

    double P;
    if (!two_layers) {
        P = -k1 * std::log1p(-d / h1);
    } else {
        const double tol = 1e-13 * (h1 + h2);
        P = d / (h1 / k1 + h2 / k2);
        for (int it = 0; it < 50 && std::abs(depth(P) - d) > tol; ++it) {
            P -= (depth(P) - d) / slope(P);
        }
        if (!(std::abs(depth(P) - d) <= 1e-9 * (h1 + h2))) {
            double lo = 0.0, hi = P_cap;
            for (int it = 0; it < 200; ++it) {
                P = 0.5 * (lo + hi);
                if (depth(P) < d) { lo = P; } else { hi = P; }
            }
        }
    }
    pressure = P;
    return energy(P);
}

} // namespace

void Esrafilian2027ArticularContactForce::
extendConnectToModel(Model& model)
{
    Super::extendConnectToModel(model);
    _beam_meniscus.reset();
}

void Esrafilian2027ArticularContactForce::
extendAddToSystem(MultibodySystem& system) const
{
    Super::extendAddToSystem(system);
    _pose_memo = std::make_shared<PoseMemo>();

    // Checked here and not when the properties are finalized: a component that
    // throws in finalizeFromProperties() cannot be added to a model with
    // Model::addModelComponent() (generic tests that fill the properties of all
    // components with random values rely on that)
    checkPropertyValues();

    // The distance field cache of this force: a copy of a force holds the
    // cache of the force it was copied from, and takes its own here
    {
        std::shared_ptr<DistanceFieldCache> cache = _distance_field_cache;
        bool is_owner;
        {
            std::lock_guard<std::mutex> lock(cache->mutex);
            if (cache->owner == nullptr) { cache->owner = this; }
            is_owner = (cache->owner == this);
        }
        if (!is_owner) {
            _distance_field_cache = std::make_shared<DistanceFieldCache>();
            _distance_field_cache->owner = this;
        }
    }

    int target_mesh_nTri =
        getSocket<Esrafilian2027ContactMesh>("target_mesh").
        getConnectee().getNumFaces();
    int casting_mesh_nTri = 
        getSocket<Esrafilian2027ContactMesh>("casting_mesh").
        getConnectee().getNumFaces();

    const int target_mesh_nRegions = getSocket<Esrafilian2027ContactMesh>("target_mesh").
        getConnectee().getNumRegions();
    const int casting_mesh_nRegions = getSocket<Esrafilian2027ContactMesh>("casting_mesh").
        getConnectee().getNumRegions();

    Vector target_mesh_def_vec(target_mesh_nTri);
    Vector casting_mesh_def_vec(casting_mesh_nTri);
    target_mesh_def_vec = -1;
    casting_mesh_def_vec = -1;

    Vector_<Vec3> target_mesh_def_vec3(target_mesh_nTri,Vec3(0.0));
    Vector_<Vec3> casting_mesh_def_vec3(casting_mesh_nTri,Vec3(0.0));
    

    std::vector<int> target_mesh_def_vector_int(target_mesh_nTri,-1);
    std::vector<int> casting_mesh_def_vector_int(casting_mesh_nTri,-1);

    //TODO: These need to be accessed at in Stage::Position in computeProximity()
    // for rechecking the same triangle that was in contact in the previous
    // state. Is there a better way to make them accessible without setting
    // the stage to LowestRuntime???

    this->_target_triangle_previous_contacting_triangleCV = 
        addCacheVariable(
        "target_triangle_previous_contacting_triangle",
        target_mesh_def_vector_int, Stage::LowestRuntime);

    this->_casting_triangle_previous_contacting_triangleCV =
        addCacheVariable(
        "casting_triangle_previous_contacting_triangle",
        casting_mesh_def_vector_int, Stage::LowestRuntime);

    //Triangles with ray intersections
    this->_target_num_active_trianglesCV = 
        addCacheVariable("target_num_active_triangles",
        0, Stage::Position);

    this->_casting_num_active_trianglesCV =
        addCacheVariable("casting_num_active_triangles",
        0, Stage::Position);

    //Subset of num_active_triangles with positive proximity
    this->_target_num_contacting_trianglesCV = 
        addCacheVariable("target_num_contacting_triangles",
        0, Stage::Position);

    this->_casting_num_contacting_trianglesCV = 
        addCacheVariable("casting_num_contacting_triangles",
        0, Stage::Position);
    
    //same, neighbor, and different are useful for debugging issues with
    //newly constructed contact meshes
    //Subset of n_contacting_tri that contact same triangle as previous step
    this->_target_num_contacting_triangles_sameCV =
        addCacheVariable("target_num_contacting_triangles_same",
        0, Stage::Position);

    this->_casting_num_contacting_triangles_sameCV =
        addCacheVariable("casting_num_contacting_triangles_same",
        0, Stage::Position);

    //Subset of n_contacting_tri that contact 
    //neighboring triangle to previous step
    this->_target_num_contacting_triangles_neighborCV =
        addCacheVariable("target_num_contacting_triangles_neighbor",
        0, Stage::Position);

    this->_casting_num_contacting_triangles_neighborCV = 
        addCacheVariable("casting_num_contacting_triangles_neighbor",
        0, Stage::Position);

    //Subset of n_contacting_tri that contact different triangle from previous 
    //step (not same or neighbor), this means expensive OBB check was used
    this->_target_num_contacting_triangles_differentCV =
        addCacheVariable("target_num_contacting_triangles_different",
        0, Stage::Position);

    this->_casting_num_contacting_triangles_differentCV = 
        addCacheVariable("casting_num_contacting_triangles_different",
        0, Stage::Position);


    this->_target_triangle_proximityCV =
        addCacheVariable("target_triangle_proximity",
        target_mesh_def_vec, Stage::Position);
    this->_casting_triangle_proximityCV =
        addCacheVariable("casting_triangle_proximity",
        casting_mesh_def_vec, Stage::Position);
    
    this->_target_triangle_pressureCV =
        addCacheVariable("target_triangle_pressure",
        target_mesh_def_vec, Stage::Position);
    this->_casting_triangle_pressureCV =
        addCacheVariable("casting_triangle_pressure",
        casting_mesh_def_vec, Stage::Position);
    this->_casting_surface_layerCV = addCacheVariable("casting_surface_layer",
        Esrafilian2027ContactMesh::SurfaceLayerResponse(), Stage::Position);
    this->_target_surface_layerCV = addCacheVariable("target_surface_layer",
        Esrafilian2027ContactMesh::SurfaceLayerResponse(), Stage::Position);

    this->_target_triangle_potential_energyCV = 
        addCacheVariable("target_triangle_potential_energy",
        target_mesh_def_vec, Stage::Position);
    this->_casting_triangle_potential_energyCV =
        addCacheVariable("casting_triangle_potential_energy",
        casting_mesh_def_vec, Stage::Position);

    this->_target_triangle_forceCV =
        addCacheVariable("target_triangle_force",
        target_mesh_def_vec3, Stage::Position);
    this->_casting_triangle_forceCV =
        addCacheVariable("casting_triangle_force",
        casting_mesh_def_vec3, Stage::Position);

    this->_resultant_in_groundCV =
        addCacheVariable("resultant_in_ground",
        Vector_<Vec3>(3, Vec3(0.0)), Stage::Position);


    //Lazy Evaluations (only computed getXX is called)
    this->_target_total_contact_areaCV = 
        addCacheVariable
        ("target_total_contact_area", 0.0, Stage::Position);
    this->_target_total_mean_proximityCV =
        addCacheVariable
        ("target_total_mean_proximity", 0.0, Stage::Position);
    this->_target_total_max_proximityCV = 
        addCacheVariable
        ("target_total_max_proximity", 0.0, Stage::Position);
    this->_target_total_center_of_proximityCV =
        addCacheVariable
        ("target_total_center_of_proximity", Vec3(0), Stage::Position);
    this->_target_total_mean_pressureCV =
        addCacheVariable
        ("target_total_mean_pressure", 0.0, Stage::Position);
    this->_target_total_max_pressureCV =
        addCacheVariable
        ("target_total_max_pressure", 0.0, Stage::Position);
    this->_target_total_center_of_pressureCV =
        addCacheVariable
        ("target_total_center_of_pressure", Vec3(0), Stage::Position);
    this->_target_total_contact_forceCV = 
        addCacheVariable
        ("target_total_contact_force", Vec3(0), Stage::Position);
    this->_target_total_contact_momentCV =
        addCacheVariable(
        "target_total_contact_moment", Vec3(0), Stage::Position);
    this->_casting_total_contact_areaCV =
        addCacheVariable(
        "casting_total_contact_area", 0.0, Stage::Position);
    this->_casting_total_mean_proximityCV =
        addCacheVariable(
        "casting_total_mean_proximity", 0.0, Stage::Position);
    this->_casting_total_max_proximityCV =
        addCacheVariable(
        "casting_total_max_proximity", 0.0, Stage::Position);
    this->_casting_total_center_of_proximityCV =
        addCacheVariable(
        "casting_total_center_of_proximity", Vec3(0), Stage::Position);
    this->_casting_total_mean_pressureCV =
        addCacheVariable(
        "casting_total_mean_pressure", 0.0, Stage::Position);
    this->_casting_total_max_pressureCV =
        addCacheVariable(
        "casting_total_max_pressure", 0.0, Stage::Position);
    this->_casting_total_center_of_pressureCV =
        addCacheVariable(
        "casting_total_center_of_pressure", Vec3(0), Stage::Position);
    this->_casting_total_contact_forceCV =
        addCacheVariable(
        "casting_total_contact_force", Vec3(0), Stage::Position);
    this->_casting_total_contact_momentCV =
        addCacheVariable(
        "casting_total_contact_moment", Vec3(0), Stage::Position);
    this->_target_regional_contact_areaCV =
        addCacheVariable(
        "target_regional_contact_area", Vector(target_mesh_nRegions,0.0), Stage::Position);
    this->_target_regional_mean_proximityCV =
        addCacheVariable(
        "target_regional_mean_proximity", Vector(target_mesh_nRegions,0.0), Stage::Position);
    this->_target_regional_max_proximityCV =
        addCacheVariable(
        "target_regional_max_proximity", Vector(target_mesh_nRegions,0.0), Stage::Position);
    this->_target_regional_center_of_proximityCV =
        addCacheVariable(
        "target_regional_center_of_proximity", Vector_<Vec3>(target_mesh_nRegions,Vec3(0)),
        Stage::Position);
    this->_target_regional_mean_pressureCV =
        addCacheVariable(
        "target_regional_mean_pressure", Vector(target_mesh_nRegions,0.0), Stage::Position);
    this->_target_regional_max_pressureCV =
        addCacheVariable(
        "target_regional_max_pressure",Vector(target_mesh_nRegions,0.0), Stage::Position);
    this->_target_regional_center_of_pressureCV =
        addCacheVariable(
        "target_regional_center_of_pressure", Vector_<Vec3>(target_mesh_nRegions,Vec3(0)),
        Stage::Position);
    this->_target_regional_contact_forceCV =
        addCacheVariable(
        "target_regional_contact_force", Vector_<Vec3>(target_mesh_nRegions,Vec3(0)),
        Stage::Position);
    this->_target_regional_contact_momentCV =
        addCacheVariable(
        "target_regional_contact_moment", Vector_<Vec3>(target_mesh_nRegions,Vec3(0)),
        Stage::Position);
    this->_casting_regional_contact_areaCV =
        addCacheVariable(
        "casting_regional_contact_area", Vector(casting_mesh_nRegions,0.0), Stage::Position);
    this->_casting_regional_mean_proximityCV =
        addCacheVariable(
        "casting_regional_mean_proximity", Vector(casting_mesh_nRegions,0.0), Stage::Position);
    this->_casting_regional_max_proximityCV =
        addCacheVariable(
        "casting_regional_max_proximity", Vector(casting_mesh_nRegions,0.0), Stage::Position);
    this->_casting_regional_center_of_proximityCV =
        addCacheVariable(
        "casting_regional_center_of_proximity", Vector_<Vec3>(casting_mesh_nRegions, Vec3(0)),
        Stage::Position);
    this->_casting_regional_mean_pressureCV =
        addCacheVariable(
        "casting_regional_mean_pressure", Vector(casting_mesh_nRegions,0.0), Stage::Position);
    this->_casting_regional_max_pressureCV =
        addCacheVariable(
        "casting_regional_max_pressure", Vector(casting_mesh_nRegions,0.0), Stage::Position);
    this->_casting_regional_center_of_pressureCV =
        addCacheVariable(
        "casting_regional_center_of_pressure", Vector_<Vec3>(casting_mesh_nRegions,Vec3(0)),
        Stage::Position);
    this->_casting_regional_contact_forceCV =
        addCacheVariable(
        "casting_regional_contact_force", Vector_<Vec3>(casting_mesh_nRegions,Vec3(0)),
        Stage::Position);
    this->_casting_regional_contact_momentCV =
        addCacheVariable(
        "casting_regional_contact_moment", Vector_<Vec3>(casting_mesh_nRegions,Vec3(0)),
        Stage::Position);

    //Modeling Options
    //----------------
    addModelingOption("flip_meshes", 1);
}

void Esrafilian2027ArticularContactForce::computeMeshProximity(
    const State& state, const Esrafilian2027ContactMesh& casting_mesh,
    const Esrafilian2027ContactMesh& target_mesh, const std::string& cache_mesh_name) const
{
    SimTK::Vector triangle_proximity;
    computeMeshProximity(state, casting_mesh, target_mesh,
        cache_mesh_name, triangle_proximity);
}

void Esrafilian2027ArticularContactForce::computeMeshProximity(
    const State& state, const Esrafilian2027ContactMesh& casting_mesh,
    const Esrafilian2027ContactMesh& target_mesh, const std::string& cache_mesh_name,
    SimTK::Vector& triangle_proximity) const
{
    // Get Mesh Properties
    // casting pass of a beam meniscus: the triangle centers move with the
    // deformation of the meniscus (see Esrafilian2027BeamMeniscus)
    Vector_<SimTK::Vec3> tri_cen = (cache_mesh_name == "casting") ?
        getCastingTriangleCenters(state) : casting_mesh.getTriangleCenters();
    Vector_<SimTK::UnitVec3> tri_nor = casting_mesh.getTriangleNormals();

    Transform MeshCtoMeshT = casting_mesh.getMeshFrame().
        findTransformBetween(state, target_mesh.getMeshFrame());

    //Initialize contact variables
    //----------------------------

    //Number of triangles with positive ray intersection tests
    int nActiveTri = 0;

    //Subset of nActiveTri with positive proximity
    int nContactingTri = 0;

    triangle_proximity.resize(casting_mesh.getNumFaces());
    triangle_proximity = 0;

    std::vector<int>& target_tri = (cache_mesh_name == "target") ?
        this->updCacheVariableValue(
            state, this->_target_triangle_previous_contacting_triangleCV) :
        this->updCacheVariableValue(
            state, this->_casting_triangle_previous_contacting_triangleCV);

    //Keep track of triangle collision type for debugging
    int nSameTri = 0;
    int nNeighborTri = 0;
    int nDiffTri = 0;

    //Collision Detection
    //-------------------
    const Esrafilian2027DistanceField* field =
        (get_contact_method() == "distance_field") ?
        &getDistanceField(target_mesh) : nullptr;

    const double min_prox = getMinProximityUsed();

    //Loop through all triangles in casting mesh
    for (int i = 0; i < casting_mesh.getNumFaces(); ++i) {
        bool contact_detected = false;
        double distance = 0.0;
        SimTK::Vec3 contact_point;
        SimTK::Vec3 origin = MeshCtoMeshT.shiftFrameStationToBase(tri_cen(i));

        // Distance field: depth of the triangle center below the target
        // surface, no ray
        if (field) {
            Esrafilian2027DistanceField::Query q;
            // the depth fades out at a free edge of the target (weight)
            if (field->evaluate(origin, q) && q.weight > 0.0 &&
                q.depth < get_max_proximity() &&
                q.depth * q.weight >= min_prox) {
                // (fades out before max_proximity: no jump of the force)
                const double depth = q.depth * q.weight *
                    depthLimitFade(q.depth, get_max_proximity());
                target_tri[i] = q.triangle;
                triangle_proximity(i) = depth;
                nActiveTri++;
                nDiffTri++;
                if (depth > 0.0) { nContactingTri++; }
            }
            else {
                target_tri[i] = -1;
            }
            continue;
        }

        SimTK::UnitVec3 direction(
            MeshCtoMeshT.xformFrameVecToBase(tri_nor(i)));

        //If triangle was in contact in previous timestep,
        //recheck same contact triangle and neighbors
        if (target_tri[i] >= 0) {
            //same triangle
            if (target_mesh._obb.rayIntersectTri(
                target_mesh.getPolygonalMesh(), origin, -direction,
                target_tri[i], contact_point, distance))
            {
                if (distance >= min_prox &&
                    distance <= get_max_proximity()) {

                    triangle_proximity(i) = distance;

                    nActiveTri++;
                    nSameTri++;

                    if (triangle_proximity(i) > 0.0) { nContactingTri++; }
                }
                continue;

            }

            //neighboring triangles
            const std::set<int>& neighborTris =
                target_mesh.getNeighborTris(target_tri[i]);

            for (int neighbor_tri : neighborTris) {
                if (target_mesh._obb.rayIntersectTri(
                    target_mesh.getPolygonalMesh(), origin, -direction,
                    neighbor_tri, contact_point, distance))
                {
                    if (distance >= min_prox &&
                        distance <= get_max_proximity()) {

                        triangle_proximity(i) = distance;

                        target_tri[i] = neighbor_tri;

                        nActiveTri++;
                        nNeighborTri++;
                        if (triangle_proximity(i) > 0.0) { nContactingTri++; }

                        contact_detected = true;
                        break;
                    }
                }
            }
            if (contact_detected) {
                continue;
            }
        }

        //No luck in rechecking same triangle and neighbors
        //Go through the expensive OBB hierarchy
        int contact_target_tri = -1;

        if (target_mesh.rayIntersectMesh(origin, -direction,
            min_prox, get_max_proximity(),
            contact_target_tri, contact_point, distance)) {

            target_tri[i] = contact_target_tri;
            triangle_proximity(i) = distance;

            nActiveTri++;
            nDiffTri++;
            if (triangle_proximity(i) > 0.0) { nContactingTri++; }
            continue;
        }

        //Else - triangle is not in contact
        target_tri[i] = -1;
    }

    //Store Contact Info
    if (cache_mesh_name == "casting"){
        this->setCacheVariableValue(state, 
            this->_casting_triangle_proximityCV, triangle_proximity);
        this->setCacheVariableValue(state, 
            this->_casting_triangle_previous_contacting_triangleCV, target_tri);
        this->setCacheVariableValue(state, 
            this->_casting_num_active_trianglesCV, nActiveTri);
        this->setCacheVariableValue(state, 
            this->_casting_num_contacting_trianglesCV, nContactingTri);
        this->setCacheVariableValue(state, 
            this->_casting_num_contacting_triangles_sameCV, nSameTri);
        this->setCacheVariableValue(state, 
            this->_casting_num_contacting_triangles_neighborCV, nNeighborTri);
        this->setCacheVariableValue(state, 
            this->_casting_num_contacting_triangles_differentCV, nDiffTri);
    }
    else {
        this->setCacheVariableValue(state, 
            this->_target_triangle_proximityCV, triangle_proximity);
        this->setCacheVariableValue(state, 
            this->_target_triangle_previous_contacting_triangleCV, target_tri);
        this->setCacheVariableValue(state, 
            this->_target_num_active_trianglesCV, nActiveTri);
        this->setCacheVariableValue(state, 
            this->_target_num_contacting_trianglesCV, nContactingTri);
        this->setCacheVariableValue(state, 
            this->_target_num_contacting_triangles_sameCV, nSameTri);
        this->setCacheVariableValue(state, 
            this->_target_num_contacting_triangles_neighborCV, nNeighborTri);
        this->setCacheVariableValue(state, 
            this->_target_num_contacting_triangles_differentCV, nDiffTri);
    }
}

void Esrafilian2027ArticularContactForce::computeMeshDynamics(
    const State& state, const Esrafilian2027ContactMesh& casting_mesh,
    const Esrafilian2027ContactMesh& target_mesh) const
{
    SimTK::Vector_<SimTK::Vec3> triangle_force;
    SimTK::Vector triangle_pressure;
    SimTK::Vector triangle_energy;

    computeMeshDynamics(
        state, casting_mesh, target_mesh,
        triangle_force, triangle_pressure, triangle_energy);
}

void Esrafilian2027ArticularContactForce::computeMeshDynamics(
    const State& state, const Esrafilian2027ContactMesh& casting_mesh,
    const Esrafilian2027ContactMesh& target_mesh,
    SimTK::Vector_<SimTK::Vec3>& triangle_force,
    SimTK::Vector& triangle_pressure,
    SimTK::Vector& triangle_energy) const
{
    std::string casting_path = getConnectee<Esrafilian2027ContactMesh>
        ("casting_mesh").getAbsolutePathString();

    bool flipped_meshes;
    if (casting_path == casting_mesh.getAbsolutePathString())
    {
        flipped_meshes = false;
    }
    else {
        flipped_meshes = true;
    }

    const Vector& triangle_proximity = (flipped_meshes) ?
        this->getCacheVariableValue(state, 
            this->_target_triangle_proximityCV) :
        this->getCacheVariableValue(state, 
            this->_casting_triangle_proximityCV);

    const std::vector<int>& target_tri = (flipped_meshes) ?
        this->getCacheVariableValue(state,
            this->_target_triangle_previous_contacting_triangleCV) :
        this->getCacheVariableValue(state,
            this->_casting_triangle_previous_contacting_triangleCV);

    const Vector& triangle_area = casting_mesh.getTriangleAreas();

    triangle_pressure.resize(casting_mesh.getNumFaces());
    triangle_pressure = 0;
    triangle_energy.resize(casting_mesh.getNumFaces());
    triangle_energy = 0;

    const bool use_field = get_contact_method() == "distance_field";
    const Esrafilian2027DistanceField* field =
        use_field ? &getDistanceField(target_mesh) : nullptr;
    const Transform MeshCtoMeshT = casting_mesh.getMeshFrame().
        findTransformBetween(state, target_mesh.getMeshFrame());
    // (the centers of the proximity pass: moved with the shape of a beam
    // meniscus for the casting mesh, not for the flipped one)
    const Vector_<Vec3> triangle_center = (!flipped_meshes) ?
        getCastingTriangleCenters(state) : casting_mesh.getTriangleCenters();

    // 'frpve' with the distance field: thickness of the target layer
    // interpolated between the grid nodes (see interpolatedThickness());
    // for the mesh that is the target of this pass (target_mesh), also when
    // the meshes are flipped
    std::vector<double> target_thickness;
    if (field && get_elastic_foundation_formulation() == "frpve") {
        target_thickness.assign(casting_mesh.getNumFaces(), -1.0);
        for (int i = 0; i < casting_mesh.getNumFaces(); ++i) {
            if (!(triangle_proximity(i) > 0) || target_tri[i] < 0) { continue; }
            Esrafilian2027DistanceField::Query q;
            if (field->evaluate(MeshCtoMeshT.shiftFrameStationToBase(
                    triangle_center(i)), q)) {
                target_thickness[i] = interpolatedThickness(target_mesh, q);
            }
        }
    }

    computeTrianglePressure(casting_mesh, target_mesh, triangle_proximity,
        target_tri, triangle_pressure, triangle_energy,
        target_thickness.empty() ? nullptr : &target_thickness);

    //Compute Triangle Forces
    //-----------------------
    const Vector_<UnitVec3>& triangle_normal = casting_mesh.getTriangleNormals();

    triangle_force.resize(casting_mesh.getNumFaces());
    triangle_force = Vec3(0.0);

    for (int i = 0; i < casting_mesh.getNumFaces(); ++i) {
        if (field) {
            // The force pushes the casting triangle out of the target along
            // the gradient of the signed distance.
            if (triangle_pressure(i) <= 0) { continue; }
            Esrafilian2027DistanceField::Query q;
            if (!field->evaluate(MeshCtoMeshT.shiftFrameStationToBase(
                    triangle_center(i)), q)) { continue; }
            triangle_force(i) = MeshCtoMeshT.xformBaseVecToFrame(q.outward) *
                (triangle_pressure(i) * triangle_area(i));
            continue;
        }
        for (int j = 0; j < 3; ++j) {
            triangle_force(i)(j) =
                triangle_pressure(i) * triangle_area(i) * -triangle_normal(i)(j);
        }
    }

    
    if (flipped_meshes) {
        this->setCacheVariableValue(state,
            this->_target_triangle_pressureCV, triangle_pressure);
        this->setCacheVariableValue(state,
            this->_target_triangle_potential_energyCV, triangle_energy);
        this->setCacheVariableValue(state, 
            this->_target_triangle_forceCV, triangle_force);
    }
    else {
        this->setCacheVariableValue(state,
            this->_casting_triangle_pressureCV, triangle_pressure);
        this->setCacheVariableValue(state,
            this->_casting_triangle_potential_energyCV, triangle_energy);
        this->setCacheVariableValue(state, 
            this->_casting_triangle_forceCV, triangle_force);
    }

    return;
}

void Esrafilian2027ArticularContactForce::computeTrianglePressure(
    const Esrafilian2027ContactMesh& casting_mesh,
    const Esrafilian2027ContactMesh& target_mesh,
    const SimTK::Vector& triangle_proximity,
    const std::vector<int>& target_tri,
    SimTK::Vector& triangle_pressure,
    SimTK::Vector& triangle_energy,
    const std::vector<double>* target_thickness) const
{
    const Vector& triangle_area = casting_mesh.getTriangleAreas();

    double hT, hC; //thickness
    double ET, EC; //elastic modulus
    double vT, vC; //poissons ratio

    //Compute Tri Pressure and Potential Energy
    //-----------------------------------------
    bool use_frpve = (get_elastic_foundation_formulation() == "frpve");

    if (use_frpve) {
        computeFrpvePressure(casting_mesh, target_mesh, triangle_proximity,
            target_tri, triangle_pressure, triangle_energy, nullptr, nullptr,
            target_thickness);
    }

    for (int i = 0; i < casting_mesh.getNumFaces() && !use_frpve; ++i) {

        if (triangle_proximity(i) <= 0) {
            triangle_pressure(i) = 0;
            triangle_energy(i) = 0;
            continue;
        }

        if (target_tri[i] < 0 || target_tri[i] >= target_mesh.getNumFaces()) {
            continue;
        }
        //Material Properties
        hT = target_mesh.getTriangleThickness(target_tri[i]);
        ET = target_mesh.getTriangleElasticModulus(target_tri[i]);
        vT = target_mesh.getTrianglePoissonsRatio(target_tri[i]);
        
        hC = casting_mesh.getTriangleThickness(i);
        EC = casting_mesh.getTriangleElasticModulus(i);
        vC = casting_mesh.getTrianglePoissonsRatio(i);

        const bool linear = get_elastic_foundation_formulation() == "linear";
        const double area = triangle_area(i);
        const double d = triangle_proximity(i);
        bool capped = false;

        //Compute pressure & energy using the lumped contact model
        if (get_use_lumped_contact_model()) {
            double E = (ET + EC) / 2;
            double v = (vT + vC) / 2;
            double h = (hT + hC);

            double K = (1 - v)*E / ((1 + v)*(1 - 2 * v));

            if (linear) {
                triangle_pressure(i) = K * d / h;
                triangle_energy(i) = 0.5 * area * K * SimTK::square(d) / h;
            }
            else {
                triangle_energy(i) = area * nonlinearElasticFoundation(
                    d, h, K, 0.0, 1.0, get_max_strain(),
                    triangle_pressure(i), capped);
            }
        }

        //Compute pressure & energy using variable property model
        else {
            if (linear) {
                double kT = ((1 - vT)*ET) / ((1 + vT)*(1 - 2 * vT)*hT);
                double kC = ((1 - vC)*EC) / ((1 + vC)*(1 - 2 * vC)*hC);

                triangle_pressure(i) = (kT*kC) / (kT + kC) * d;

                double depthT = kC / (kT + kC) * d;
                double depthC = kT / (kT + kC) * d;

                double energyC = 0.5 * area * kC * SimTK::square(depthC);
                double energyT = 0.5 * area * kT * SimTK::square(depthT);
                triangle_energy(i) = energyC + energyT;
            }
            else {
                // stiffness without the thickness (as in the lumped model)
                double KT = ((1 - vT)*ET) / ((1 + vT)*(1 - 2 * vT));
                double KC = ((1 - vC)*EC) / ((1 + vC)*(1 - 2 * vC));
                triangle_energy(i) = area * nonlinearElasticFoundation(
                    d, hC, KC, hT, KT, get_max_strain(),
                    triangle_pressure(i), capped);
            }
        }

        // A triangle deeper than max_proximity has no contact: its force
        // drops to zero abruptly, which can stop a simulation (the
        // integrator takes steps of 1e-13). Warn when a triangle gets close.
        if (!_max_proximity_warning_issued &&
            d > 0.8 * get_max_proximity()) {
            _max_proximity_warning_issued = true;
            log_warn("{}: the penetration of at least one triangle ({} m) "
                "reached 80% of max_proximity ({} m). A triangle deeper than "
                "max_proximity gets no contact: its force fades to zero "
                "abruptly, which can stop a simulation (the integrator takes "
                "extremely small steps). Increase max_proximity, e.g. to "
                "several times the layer thickness; this warning is shown "
                "once.", getName(), d, get_max_proximity());
        }

        if (capped && !_max_strain_warning_issued) {
            _max_strain_warning_issued = true;
            log_warn("{}: the overlap of at least one triangle pair is above "
                "max_strain ({}) of the layer thickness. The pressure is "
                "continued linearly beyond that strain. This usually means "
                "that the meshes are too deep in each other (check the "
                "pose); this warning is shown once.",
                getName(), get_max_strain());
        }
    }
}

void Esrafilian2027ArticularContactForce::computeCastingContactAtCenters(
    const SimTK::State& state,
    const SimTK::Vector_<SimTK::Vec3>& triangle_center,
    SimTK::Vector& triangle_proximity,
    SimTK::Vector& triangle_pressure,
    SimTK::Vector_<SimTK::Vec3>& triangle_force,
    const std::vector<SimTK::Vector_<SimTK::Vec3>>* d_center,
    std::vector<SimTK::Vector_<SimTK::Vec3>>* d_force) const
{
    const Esrafilian2027ContactMesh& casting_mesh =
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh");
    const Esrafilian2027ContactMesh& target_mesh =
        getConnectee<Esrafilian2027ContactMesh>("target_mesh");
    OPENSIM_THROW_IF_FRMOBJ(get_contact_method() != "distance_field",
        Exception, "computeCastingContactAtCenters() needs contact_method "
        "'distance_field'.");

    const int n = casting_mesh.getNumFaces();
    const Esrafilian2027DistanceField& field = getDistanceField(target_mesh);
    const Transform MeshCtoMeshT = casting_mesh.getMeshFrame().
        findTransformBetween(state, target_mesh.getMeshFrame());
    const Vector& triangle_area = casting_mesh.getTriangleAreas();
    const double min_prox = getMinProximityUsed();

    triangle_proximity.resize(n);
    triangle_proximity = 0;
    triangle_pressure.resize(n);
    triangle_pressure = 0;
    triangle_force.resize(n);
    triangle_force = Vec3(0.0);
    SimTK::Vector triangle_energy(n, 0.0);
    std::vector<int> target_tri(n, -1);
    std::vector<Vec3> outward(n, Vec3(0));
    std::vector<double> depth_factor(n, 0.0);
    // thickness of the target layer interpolated between the grid nodes
    // (see interpolatedThickness()); the solve takes it instead of that of
    // target_tri[i]
    std::vector<double> target_thickness(n, -1.0);

    for (int i = 0; i < n; ++i) {
        Esrafilian2027DistanceField::Query q;
        if (field.evaluate(
                MeshCtoMeshT.shiftFrameStationToBase(triangle_center(i)), q) &&
            q.weight > 0.0 && q.depth < get_max_proximity() &&
            q.depth * q.weight >= min_prox) {
            target_thickness[i] = interpolatedThickness(target_mesh, q);
            target_tri[i] = q.triangle;
            depth_factor[i] = q.weight *
                depthLimitFade(q.depth, get_max_proximity());
            triangle_proximity(i) = q.depth * depth_factor[i];
            outward[i] = MeshCtoMeshT.xformBaseVecToFrame(q.outward);
        }
    }

    const bool tangent = d_center && d_force &&
        get_elastic_foundation_formulation() == "frpve";
    if (d_force) d_force->clear();
    if (tangent) {
        // change of the overlap: the center moves against the contact normal
        const int nd = (int)d_center->size();
        std::vector<std::vector<double>> d_proximity(nd,
            std::vector<double>(n, 0.0)), d_pressure;
        for (int k = 0; k < nd; ++k) for (int i = 0; i < n; ++i) {
            if (target_tri[i] < 0) continue;
            d_proximity[k][i] = -depth_factor[i] *
                (~outward[i] * (*d_center)[k][i]);
        }
        computeFrpvePressure(casting_mesh, target_mesh, triangle_proximity,
            target_tri, triangle_pressure, triangle_energy, &d_proximity,
            &d_pressure, &target_thickness);
        d_force->assign(nd, SimTK::Vector_<Vec3>(n, Vec3(0.0)));
        for (int k = 0; k < nd; ++k) for (int i = 0; i < n; ++i) {
            if (triangle_pressure(i) <= 0) continue;
            (*d_force)[k][i] = outward[i] *
                (d_pressure[k][i] * triangle_area(i));
        }
    }
    else if (get_elastic_foundation_formulation() == "frpve") {
        computeFrpvePressure(casting_mesh, target_mesh, triangle_proximity,
            target_tri, triangle_pressure, triangle_energy, nullptr, nullptr,
            &target_thickness);
    }
    else {
        computeTrianglePressure(casting_mesh, target_mesh, triangle_proximity,
            target_tri, triangle_pressure, triangle_energy);
    }

    for (int i = 0; i < n; ++i) {
        if (triangle_pressure(i) <= 0) { continue; }
        triangle_force(i) = outward[i] *
            (triangle_pressure(i) * triangle_area(i));
    }
}

SimTK::Vector_<SimTK::Vec3>
Esrafilian2027ArticularContactForce::getCastingTriangleCenters(
    const SimTK::State& state) const
{
    const Esrafilian2027ContactMesh& casting_mesh =
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh");
    Vector_<Vec3> centers = casting_mesh.getTriangleCenters();
    if (_beam_meniscus) {
        _beam_meniscus->addTriangleDisplacements(state, *this, centers);
    }
    return centers;
}

std::string Esrafilian2027ArticularContactForce::frpveRayCastMessage(
    const std::string& contact_name)
{
    return "FRPVE contact is not supported with ray casting. Set "
        "<contact_method>distance_field</contact_method> on contact '" +
        contact_name + "' to use the FRPVE contact "
        "(<elastic_foundation_formulation>frpve"
        "</elastic_foundation_formulation>), or use 'linear' / 'nonlinear' "
        "with ray_cast.";
}

bool Esrafilian2027ArticularContactForce::checkModelContactSettings(
    const Model& model, const std::string& tool_name)
{
    bool ok = true;
    // The force set is read directly: a model with such a contact could not
    // finalize its properties when it was loaded (checkPropertyValues), so
    // its component list cannot be used.
    const ForceSet& forces = model.getForceSet();
    for (int i = 0; i < forces.getSize(); ++i) {
        const auto* c = dynamic_cast<
                const Esrafilian2027ArticularContactForce*>(&forces.get(i));
        if (c && c->get_elastic_foundation_formulation() == "frpve" &&
            c->get_contact_method() != "distance_field") {
            log_error("{}: {}", tool_name, frpveRayCastMessage(c->getName()));
            ok = false;
        }
    }
    if (!ok) {
        log_error("{}: not started because of the contact settings above.",
            tool_name);
        return false;
    }
    // The beam menisci: components of the model (also read directly)
    const AbstractProperty& components = model.getPropertyByName("components");
    for (int k = 0; k < components.size(); ++k) {
        const auto* m = dynamic_cast<const Esrafilian2027BeamMeniscus*>(
                &components.getValueAsObject(k));
        if (!m || !m->isBeam()) continue;
        for (int i = 0; i < m->getProperty_contact_forces().size(); ++i) {
            const std::string& listed = m->get_contact_forces(i);
            for (int f = 0; f < forces.getSize(); ++f) {
                const auto* c = dynamic_cast<
                    const Esrafilian2027ArticularContactForce*>(
                        &forces.get(f));
                if (!c) continue;
                if ((listed == c->getName() ||
                     listed == "/forceset/" + c->getName()) &&
                    c->get_contact_method() != "distance_field") {
                    log_error("{}: The beam meniscus model is not supported "
                        "with ray casting. Set <contact_method>distance_field"
                        "</contact_method> on contact '{}' to use "
                        "<meniscus_model>beam</meniscus_model> of '{}' (or "
                        "use meniscus_model 'rigid' with ray_cast).",
                        tool_name, c->getName(), m->getName());
                    ok = false;
                }
            }
        }
    }
    if (!ok) {
        log_error("{}: not started because of the contact settings above.",
            tool_name);
    }
    return ok;
}

double Esrafilian2027ArticularContactForce::getMinProximityUsed() const
{
    return get_min_proximity();
}

void Esrafilian2027ArticularContactForce::computeFrpvePressure(
    const Esrafilian2027ContactMesh& casting_mesh,
    const Esrafilian2027ContactMesh& target_mesh,
    const SimTK::Vector& triangle_proximity,
    const std::vector<int>& target_tri,
    SimTK::Vector& triangle_pressure,
    SimTK::Vector& triangle_energy,
    const std::vector<std::vector<double>>* d_proximity,
    std::vector<std::vector<double>>* d_pressure,
    const std::vector<double>* target_thickness) const
{
    const Vector& triangle_area = casting_mesh.getTriangleAreas();
    // Thickness of the target layer under casting triangle i: the one
    // interpolated from the distance field (target_thickness, > 0 where it
    // was computed), else that of the triangle target_tri[i] (as the ray
    // cast always does). The solve and the tangent use the same value; the
    // change of the interpolated thickness with the pose is not part of the
    // tangent (first order; the thickness is smooth in the pose).
    auto targetThickness = [&](int i) -> double {
        if (target_thickness && (*target_thickness)[i] > 0.0) {
            return (*target_thickness)[i];
        }
        return target_mesh.getTriangleThickness(target_tri[i]);
    };
    int nTri = casting_mesh.getNumFaces();
    if (d_proximity && d_pressure) {
        d_pressure->assign(d_proximity->size(),
            std::vector<double>(nTri, 0.0));
    }

    double KC = casting_mesh.getFrpveModulus();
    double GC = casting_mesh.getFrpveShearModulus();
    double KT = target_mesh.getFrpveModulus();
    double GT = target_mesh.getFrpveShearModulus();
    double mC = casting_mesh.getFrpveSpreadingExponent();
    double mT = target_mesh.getFrpveSpreadingExponent();
    double sC = casting_mesh.getFrpveStiffeningExponent();
    double sT = target_mesh.getFrpveStiffeningExponent();
    // onset and sharpness of the strain stiffening: the fitted values of the
    // pair of tissues, unless given on the contact
    double s_onset = 0.1, s_sharp = 1.0;
    const auto stiff_name = [&](const Esrafilian2027ContactMesh& m) {
        std::string t = m.getFrpveTissue();
        return (t == "meniscus" && _beam_meniscus && _beam_meniscus->isBeam()) ?
            std::string("meniscus_beam") : t;
    };
    Esrafilian2027ContactMesh::getFrpveContactStiffening(
        stiff_name(casting_mesh), stiff_name(target_mesh), s_onset, s_sharp);
    if (!getProperty_frpve_stiffening_onset().empty())
        s_onset = get_frpve_stiffening_onset();
    if (!getProperty_frpve_stiffening_sharpness().empty())
        s_sharp = get_frpve_stiffening_sharpness();
    const double t_exp = get_frpve_thickness_exponent();
    const double t_ref = get_frpve_reference_thickness();
    const double g_exp = get_frpve_spreading_thickness_exponent();
    auto thk3 = [&](double h) {
        return (g_exp == 3.0) ? h * h * h : t_ref * t_ref * t_ref * std::pow(h / t_ref, g_exp);
    };
    auto thk = [&](double h) {
        return (t_exp == 1.0) ? h : t_ref * std::pow(h / t_ref, t_exp);
    };
    // a meniscus that an Esrafilian2027BeamMeniscus deforms has its own
    // fitted values (the beam takes a part of the deformation)
    if (_beam_meniscus && _beam_meniscus->isBeam()) {
        double K, G;
        Esrafilian2027ContactMesh::getFrpveTissueValues("meniscus_beam", K, G);
        // (values written on the mesh itself are kept)
        if (casting_mesh.getFrpveTissue() == "meniscus") {
            if (casting_mesh.getProperty_frpve_stiffening_exponent().empty())
                sC = Esrafilian2027ContactMesh::
                    getFrpveTissueStiffeningExponent("meniscus_beam");
            if (casting_mesh.getProperty_frpve_modulus().empty()) KC = K;
            if (casting_mesh.getProperty_frpve_shear_modulus().empty()) GC = G;
            if (casting_mesh.getProperty_frpve_spreading_exponent().empty())
                mC = Esrafilian2027ContactMesh::getFrpveTissueExponent(
                    "meniscus_beam");
        }
        if (target_mesh.getFrpveTissue() == "meniscus") {
            if (target_mesh.getProperty_frpve_stiffening_exponent().empty())
                sT = Esrafilian2027ContactMesh::
                    getFrpveTissueStiffeningExponent("meniscus_beam");
            if (target_mesh.getProperty_frpve_modulus().empty()) KT = K;
            if (target_mesh.getProperty_frpve_shear_modulus().empty()) GT = G;
            if (target_mesh.getProperty_frpve_spreading_exponent().empty())
                mT = Esrafilian2027ContactMesh::getFrpveTissueExponent(
                    "meniscus_beam");
        }
    }
    //Values set on the contact itself replace those of both meshes
    if (!getProperty_frpve_modulus().empty()) {
        KC = KT = get_frpve_modulus();
    }
    if (!getProperty_frpve_shear_modulus().empty()) {
        GC = GT = get_frpve_shear_modulus();
    }
    //Values set for one side of this contact (the most specific ones win).
    //The sides are those of the contact: with flipped meshes (the outputs of
    //the target mesh) the mesh passed as casting_mesh is the target of the
    //contact, so the values of the casting side go to the second one.
    const bool flipped = (&getConnectee<Esrafilian2027ContactMesh>(
        "casting_mesh") != &casting_mesh);
    double& KP = flipped ? KT : KC; double& KQ = flipped ? KC : KT;
    double& GP = flipped ? GT : GC; double& GQ = flipped ? GC : GT;
    double& mP = flipped ? mT : mC; double& mQ = flipped ? mC : mT;
    double& sP = flipped ? sT : sC; double& sQ = flipped ? sC : sT;
    if (!getProperty_frpve_casting_modulus().empty())
        KP = get_frpve_casting_modulus();
    if (!getProperty_frpve_casting_shear_modulus().empty())
        GP = get_frpve_casting_shear_modulus();
    if (!getProperty_frpve_casting_spreading_exponent().empty())
        mP = get_frpve_casting_spreading_exponent();
    if (!getProperty_frpve_casting_stiffening_exponent().empty())
        sP = get_frpve_casting_stiffening_exponent();
    if (!getProperty_frpve_target_stiffening_exponent().empty())
        sQ = get_frpve_target_stiffening_exponent();
    if (!getProperty_frpve_target_modulus().empty())
        KQ = get_frpve_target_modulus();
    if (!getProperty_frpve_target_shear_modulus().empty())
        GQ = get_frpve_target_shear_modulus();
    if (!getProperty_frpve_target_spreading_exponent().empty())
        mQ = get_frpve_target_spreading_exponent();
    //Entry depth of the tissue of the casting side of the contact
    const double entry_depth = (flipped ? target_mesh : casting_mesh).
        getFrpveEntryDepth();

    //Triangles in contact
    std::vector<int> local(nTri, -1); //index in the list of active triangles
    std::vector<int> active;
    for (int i = 0; i < nTri; ++i) {
        if (triangle_proximity(i) > 0 && target_tri[i] >= 0 &&
            target_tri[i] < target_mesh.getNumFaces()) {
            local[i] = (int)active.size();
            active.push_back(i);
        }
    }
    int n = (int)active.size();
    if (n == 0) return;

    //Layer compliance and in-plane spreading coefficient per triangle
    std::vector<double> compliance(n), spread(n), rhs(n), p(n), entry(n, 0.0);
    for (int a = 0; a < n; ++a) {
        int i = active[a];
        double hC = casting_mesh.getTriangleThickness(i);
        double hT = targetThickness(i);
        compliance[a] = thk(hC) / KC + thk(hT) / KT;
        //Strain stiffening of the layers: h / K / (1 + (e / onset)^q)^(s / q)
        //(onset = frpve_stiffening_onset, q = frpve_stiffening_sharpness)
        //with the same strain e as the spreading below (known before the
        //solve, so the system stays linear in the pressure). s = 0: the line
        //above.
        if (sC != 0.0 || sT != 0.0) {
            double e_s = std::max(triangle_proximity(i), 0.0) / (hC + hT);
            double base_s = 1.0 + std::pow(e_s / s_onset, s_sharp);
            compliance[a] = thk(hC) / KC / ((sC != 0.0) ? std::pow(base_s, sC / s_sharp) : 1.0)
                + thk(hT) / KT / ((sT != 0.0) ? std::pow(base_s, sT / s_sharp) : 1.0);
        }
        //Smooth entry into the contact. The law has p = 0 outside of the
        //overlap; without this a triangle that just starts to overlap would
        //take a share of the pressure of its neighbors at once (a jump in the
        //force that stops variable-step integrators). Over the first
        //entry_depth of overlap (the fitted constant of the casting tissue,
        //getFrpveTissueEntryDepth()) the triangle is made stiffer to
        //sideways inflow, so its pressure starts at zero and grows
        //continuously.
        if (entry_depth > 0 && triangle_proximity(i) < entry_depth) {
            double w = entry_depth / triangle_proximity(i) - 1.0;
            entry[a] = w * w;
        }
        //Load-dependent spreading: each layer's term times (1 + e / 0.1)^m,
        //e = overlap / summed thickness (known before the solve, so the
        //system stays linear in the pressure)
        if (mC != 0.0 || mT != 0.0) {
            double e = std::max(triangle_proximity(i), 0.0) / (hC + hT);
            double base = 1.0 + e / kFrpveSpreadingOnset;
            double fC = (mC != 0.0) ? std::pow(base, mC) : 1.0;
            double fT = (mT != 0.0) ? std::pow(base, mT) : 1.0;
            spread[a] = (thk3(hC) / GC * fC + thk3(hT) / GT * fT) / 3.0;
        }
        else {
            //(the same expression as before the exponent existed, so that
            //the results with m = 0 stay identical to the last bit)
            spread[a] = (thk3(hC) / GC + thk3(hT) / GT) / 3.0;
        }
        rhs[a] = triangle_area(i) * triangle_proximity(i);
        p[a] = std::max(triangle_proximity(i), 0.0) / compliance[a]; //local solution
    }

    //Warm start: the pressures of the last solve of this mesh. The solution
    //of the contact problem is unique, so the start only changes the number
    //of iterations (the triangles that pressed last time start in the set).
    //Not for a contact on a beam meniscus: the start leaves differences of
    //the size of the tolerance that depend on the solves before, and the
    //shape solve of the beam needs the force as a smooth function of the
    //shape (with the warm start the settle simulation stalled).
    static const bool warm_start_env = !(getenv("FRPVE_WARM_START") &&
        std::string(getenv("FRPVE_WARM_START")) == "0");
    static const bool warm_beam_env = getenv("FRPVE_WARM_BEAM") != nullptr;
    const bool warm_start = warm_start_env && get_frpve_warm_start() &&
        (warm_beam_env || !(_beam_meniscus && _beam_meniscus->isBeam()));
    static const double pcg_tol = getenv("FRPVE_TOLERANCE") ?
        std::atof(getenv("FRPVE_TOLERANCE")) : 1e-10;
    std::vector<double> last;
    if (warm_start) {
        std::lock_guard<std::mutex> lock(_frpve_warm_start.mutex);
        auto it = _frpve_warm_start.last.find(&casting_mesh);
        if (it != _frpve_warm_start.last.end() && (int)it->second.size() == nTri) {
            last = it->second;
        }
    }
    if (!last.empty()) {
        for (int a = 0; a < n; ++a) {
            if (last[active[a]] > 0) p[a] = last[active[a]];
        }
    }

    //Active set iterations: solve, then release triangles with p < 0
    std::vector<double> diag(n), offdiag(3 * n), r(n), z(n), d(n), q(n);
    std::vector<int> nbr(3 * n);
    //start from the triangles that overlap
    std::vector<char> in_set(n, 1);
    for (int a = 0; a < n; ++a) in_set[a] = (rhs[a] > 0) ? 1 : 0;
    if (!last.empty()) {
        for (int a = 0; a < n; ++a) {
            in_set[a] = (rhs[a] > 0 && last[active[a]] > 0) ? 1 : 0;
        }
    }

    bool active_set_converged = false;
    for (int iter = 0; iter < 200; ++iter) {
        //Assemble (symmetric, positive definite)
        for (int a = 0; a < n; ++a) {
            int i = active[a];
            diag[a] = triangle_area(i) * compliance[a];
            double edge_sum = 0.0;
            const std::array<int, 3>& edge_tri =
                casting_mesh.getTriangleEdgeNeighbors(i);
            const std::array<double, 3>& edge_coupling =
                casting_mesh.getTriangleEdgeCoupling(i);

            for (int e = 0; e < 3; ++e) {
                nbr[3 * a + e] = -1;
                offdiag[3 * a + e] = 0.0;
                if (edge_tri[e] < 0) continue; //mesh border: no flow

                int b = local[edge_tri[e]];
                if (b >= 0) {
                    //the same coupling whether the neighbor presses or not
                    //(p = 0 there if not), so the equations do not change
                    //when a triangle enters or leaves the contact
                    double t = edge_coupling[e] * 2.0 * spread[a] * spread[b]
                        / (spread[a] + spread[b]);
                    diag[a] += t;
                    edge_sum += t;
                    if (in_set[b]) {
                        nbr[3 * a + e] = b;
                        offdiag[3 * a + e] = -t;
                    }
                }
                else { //neighbor not in contact: p = 0 there
                    diag[a] += edge_coupling[e] * spread[a];
                    edge_sum += edge_coupling[e] * spread[a];
                }
            }
            diag[a] += entry[a] * edge_sum;
        }

        //Preconditioned conjugate gradient on the triangles in the set
        double rz = 0, rhs_norm = 0;
        for (int a = 0; a < n; ++a) {
            if (!in_set[a]) { p[a] = 0; r[a] = 0; d[a] = 0; continue; }
            //Start of the first solve without a warm-start value: one Jacobi
            //sweep. The local solution overlap / compliance leaves a huge
            //residual at a triangle that barely overlaps (its entry term
            //makes the diagonal very large) and the solve can end unconverged.
            if (iter == 0 && !(!last.empty() && last[active[a]] > 0)) {
                p[a] = (diag[a] > 0) ? rhs[a] / diag[a] : 0.0;
            }
            if (p[a] < 0) p[a] = 0;
        }
        for (int a = 0; a < n; ++a) {
            if (!in_set[a]) continue;
            double Ap = diag[a] * p[a];
            for (int e = 0; e < 3; ++e) {
                if (nbr[3 * a + e] >= 0) {
                    Ap += offdiag[3 * a + e] * p[nbr[3 * a + e]];
                }
            }
            r[a] = rhs[a] - Ap;
            z[a] = (diag[a] > 0) ? r[a] / diag[a] : 0.0;
            d[a] = z[a];
            rz += r[a] * z[a];
            rhs_norm += rhs[a] * rhs[a];
        }

        //Relative residual 1e-10: the force must be smooth in the pose to
        //machine-like precision, otherwise the finite differences of the
        //implicit integrators and of COMAK see solver noise.
        double tol2 = pcg_tol * pcg_tol * rhs_norm;
        for (int it = 0; it < 4 * n + 20; ++it) {
            double rr = 0;
            for (int a = 0; a < n; ++a) rr += r[a] * r[a];
            if (rr <= tol2) break;

            double dq = 0;
            for (int a = 0; a < n; ++a) {
                if (!in_set[a]) { q[a] = 0; continue; }
                double v = diag[a] * d[a];
                for (int e = 0; e < 3; ++e) {
                    if (nbr[3 * a + e] >= 0) {
                        v += offdiag[3 * a + e] * d[nbr[3 * a + e]];
                    }
                }
                q[a] = v;
                dq += d[a] * v;
            }
            if (!(dq > 0)) break; //(no search direction left)
            double alpha = rz / dq;
            double rz_new = 0;
            for (int a = 0; a < n; ++a) {
                if (!in_set[a]) continue;
                p[a] += alpha * d[a];
                r[a] -= alpha * q[a];
                z[a] = (diag[a] > 0) ? r[a] / diag[a] : 0.0;
                rz_new += r[a] * z[a];
            }
            double beta = (rz > 0) ? rz_new / rz : 0.0;
            rz = rz_new;
            for (int a = 0; a < n; ++a) {
                if (in_set[a]) d[a] = z[a] + beta * d[a];
            }
        }

        //Primal-dual active set step: release the triangles in tension and,
        //at the same time, take in the triangles outside of the set that
        //would be pressed (residual of their equation > 0 with p = 0).
        //For this kind of matrix the iteration ends at the unique solution
        //of the contact problem (p >= 0, no tension, no overlap left).
        bool changed = false;
        const double res_tol = pcg_tol * std::sqrt(rhs_norm);
        std::vector<char> next_set(in_set);
        for (int a = 0; a < n; ++a) {
            if (in_set[a]) {
                if (p[a] < 0) { next_set[a] = 0; changed = true; }
                continue;
            }
            int i = active[a];
            const std::array<int, 3>& edge_tri =
                casting_mesh.getTriangleEdgeNeighbors(i);
            const std::array<double, 3>& edge_coupling =
                casting_mesh.getTriangleEdgeCoupling(i);
            double res = rhs[a];
            for (int e = 0; e < 3; ++e) {
                if (edge_tri[e] < 0) continue;
                int b = local[edge_tri[e]];
                if (b >= 0 && in_set[b] && p[b] > 0) {
                    res += edge_coupling[e] * 2.0 * spread[a] * spread[b]
                        / (spread[a] + spread[b]) * p[b];
                }
            }
            if (res > res_tol) { next_set[a] = 1; changed = true; }
        }
        for (int a = 0; a < n; ++a) {
            if (in_set[a] && !next_set[a]) p[a] = 0;
        }
        in_set.swap(next_set);
        if (!changed) { active_set_converged = true; break; }
    }
    if (!active_set_converged && !_frpve_convergence_warning_issued) {
        _frpve_convergence_warning_issued = true;
        log_warn("{}: the active set of the 'frpve' pressure solve did not "
            "settle in 200 iterations ({} triangles overlap); the pressures "
            "of this evaluation may be off. This warning is shown once.",
            getName(), n);
    }

    //Tangent: change of the pressures with the overlap, to first order, for
    //every given field w of changes of the overlap. The pressures solve
    //M(overlap) p = area * overlap on the triangles that press, so
    //    M dp = area * w - (dM/d overlap . w) p.
    //M depends on the overlap through the entry gate and the load-dependent
    //spreading; that part is taken as a central difference of the product
    //M p (no solve). One solve with the matrix of the last iteration per
    //field.
    if (d_proximity && d_pressure) {
        // product M(overlap + s w) p on the triangles of the set
        auto product = [&](const std::vector<double>& w, double s,
                std::vector<double>& out) {
            std::vector<double> sp(n), en(n, 0.0), cp(n);
            for (int a = 0; a < n; ++a) {
                int i = active[a];
                double prox = triangle_proximity(i) + s * w[i];
                double hC = casting_mesh.getTriangleThickness(i);
                double hT = targetThickness(i);
                if (entry_depth > 0 && prox < entry_depth && prox > 0) {
                    double g = entry_depth / prox - 1.0;
                    en[a] = g * g;
                }
                double e = std::max(prox, 0.0) / (hC + hT);
                double base = 1.0 + e / kFrpveSpreadingOnset;
                double fC = (mC != 0.0) ? std::pow(base, mC) : 1.0;
                double fT = (mT != 0.0) ? std::pow(base, mT) : 1.0;
                sp[a] = (thk3(hC) / GC * fC + thk3(hT) / GT * fT) / 3.0;
                double base_k = 1.0 + std::pow(e / s_onset, s_sharp);
                cp[a] = thk(hC) / KC / ((sC != 0.0) ? std::pow(base_k, sC / s_sharp) : 1.0)
                    + thk(hT) / KT / ((sT != 0.0) ? std::pow(base_k, sT / s_sharp) : 1.0);
            }
            for (int a = 0; a < n; ++a) {
                out[a] = 0;
                if (!in_set[a]) continue;
                int i = active[a];
                const std::array<int, 3>& edge_tri =
                    casting_mesh.getTriangleEdgeNeighbors(i);
                const std::array<double, 3>& edge_coupling =
                    casting_mesh.getTriangleEdgeCoupling(i);
                double dg = triangle_area(i) * cp[a], edge_sum = 0;
                double off = 0;
                for (int e = 0; e < 3; ++e) {
                    if (edge_tri[e] < 0) continue;
                    int b = local[edge_tri[e]];
                    if (b >= 0) {
                        double t = edge_coupling[e] * 2.0 * sp[a] * sp[b]
                            / (sp[a] + sp[b]);
                        edge_sum += t;
                        if (in_set[b]) off -= t * p[b];
                    }
                    else {
                        edge_sum += edge_coupling[e] * sp[a];
                    }
                }
                dg += edge_sum + en[a] * edge_sum;
                out[a] = dg * p[a] + off;
            }
        };
        std::vector<double> plus(n), minus(n), y(n), b_t(n);
        for (size_t k = 0; k < d_proximity->size(); ++k) {
            const std::vector<double>& w = (*d_proximity)[k];
            double w_max = 0;
            for (int a = 0; a < n; ++a) {
                w_max = std::max(w_max, std::abs(w[active[a]]));
            }
            if (!(w_max > 0)) continue;
            const double s = 1e-9 / w_max;
            product(w, s, plus);
            product(w, -s, minus);
            double b_norm = 0;
            for (int a = 0; a < n; ++a) {
                b_t[a] = 0;
                if (!in_set[a]) continue;
                b_t[a] = triangle_area(active[a]) * w[active[a]]
                    - (plus[a] - minus[a]) / (2 * s);
                b_norm += b_t[a] * b_t[a];
            }
            //conjugate gradient with the matrix of the last iteration
            double rz = 0;
            for (int a = 0; a < n; ++a) {
                y[a] = 0; r[a] = b_t[a];
                z[a] = (in_set[a] && diag[a] > 0) ? r[a] / diag[a] : 0.0;
                d[a] = z[a];
                rz += r[a] * z[a];
            }
            const double tol2 = 1e-18 * b_norm;
            for (int it = 0; it < 4 * n + 20; ++it) {
                double rr = 0;
                for (int a = 0; a < n; ++a) rr += r[a] * r[a];
                if (rr <= tol2) break;
                double dq = 0;
                for (int a = 0; a < n; ++a) {
                    if (!in_set[a]) { q[a] = 0; continue; }
                    double v = diag[a] * d[a];
                    for (int e = 0; e < 3; ++e) {
                        if (nbr[3 * a + e] >= 0) {
                            v += offdiag[3 * a + e] * d[nbr[3 * a + e]];
                        }
                    }
                    q[a] = v;
                    dq += d[a] * v;
                }
                if (!(dq > 0)) break; //(no search direction left)
                double alpha = rz / dq;
                double rz_new = 0;
                for (int a = 0; a < n; ++a) {
                    if (!in_set[a]) continue;
                    y[a] += alpha * d[a];
                    r[a] -= alpha * q[a];
                    z[a] = (diag[a] > 0) ? r[a] / diag[a] : 0.0;
                    rz_new += r[a] * z[a];
                }
                double beta = (rz > 0) ? rz_new / rz : 0.0;
                rz = rz_new;
                for (int a = 0; a < n; ++a) {
                    if (in_set[a]) d[a] = z[a] + beta * d[a];
                }
            }
            for (int a = 0; a < n; ++a) {
                if (in_set[a] && p[a] > 0 && std::isfinite(y[a]) &&
                    std::isfinite(p[a])) {
                    (*d_pressure)[k][active[a]] = y[a];
                }
            }
        }
    }

    for (int a = 0; a < n; ++a) {
        if (!std::isfinite(p[a])) {
            //(NaN or Inf: no pressure, and not kept for the warm start)
            p[a] = 0.0;
            if (!_frpve_nonfinite_warning_issued) {
                _frpve_nonfinite_warning_issued = true;
                log_warn("{}: the 'frpve' pressure solve gave a non-finite "
                    "pressure (check the thickness and the moduli of the "
                    "meshes); it is set to 0. This warning is shown once.",
                    getName());
            }
        }
        int i = active[a];
        triangle_pressure(i) = (p[a] > 0) ? p[a] : 0.0;
        triangle_energy(i) = 0.5 * triangle_area(i) * triangle_pressure(i)
            * std::max(triangle_proximity(i), 0.0);
    }
    if (warm_start) {
        std::lock_guard<std::mutex> lock(_frpve_warm_start.mutex);
        std::vector<double>& keep = _frpve_warm_start.last[&casting_mesh];
        keep.assign(nTri, 0.0);
        for (int a = 0; a < n; ++a) keep[active[a]] = std::max(p[a], 0.0);
    }
}

void Esrafilian2027ArticularContactForce::computeForce(const State& state,
    Vector_<SpatialVec>& bodyForces,
    Vector& generalizedForces) const
{
    const Esrafilian2027ContactMesh& casting_mesh =
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh");

    const Esrafilian2027ContactMesh& target_mesh =
        getConnectee<Esrafilian2027ContactMesh>("target_mesh");

    const PhysicalFrame& target_frame = target_mesh.getMeshFrame();
    const PhysicalFrame& casting_frame = casting_mesh.getMeshFrame();

    Vec3 total_force_ground(0);
    Vec3 moment_casting_ground(0);
    Vec3 moment_target_ground(0);

    // The contact depends on the positions only (all its cache variables are
    // of the position stage). When the forces are asked again for a state
    // with the same positions (another muscle force or other speeds, as in
    // the perturbations of COMAK or in the stages of an integrator), the
    // triangle pressures and forces and their resultant are still valid and
    // are used again: the result is bit for bit the same.
    if (this->isCacheVariableValid(state, this->_resultant_in_groundCV) &&
        this->isCacheVariableValid(state, this->_casting_triangle_proximityCV) &&
        this->isCacheVariableValid(state, this->_casting_triangle_pressureCV) &&
        this->isCacheVariableValid(state,
            this->_casting_triangle_potential_energyCV) &&
        this->isCacheVariableValid(state, this->_casting_triangle_forceCV)) {
        const Vector_<Vec3>& resultant = this->getCacheVariableValue(
            state, this->_resultant_in_groundCV);
        total_force_ground = resultant[0];
        moment_casting_ground = resultant[1];
        moment_target_ground = resultant[2];
    }
    else {
        // The two mesh frames are exactly where they were when the contact
        // was last computed (only other bodies moved): the stored contact
        // is used again (see PoseMemo).
        // (not with a beam meniscus: the shape of its surface also depends
        // on its other contacts, so the same two frames can give another
        // contact)
        const bool use_memo = _pose_memo && !_beam_meniscus &&
            get_contact_method() == "distance_field";
        const Transform casting_in_ground =
            casting_frame.getTransformInGround(state);
        const Transform target_in_ground =
            target_frame.getTransformInGround(state);
        bool restored = false;
        if (use_memo) {
            std::lock_guard<std::mutex> lock(_pose_memo->mutex);
            const PoseMemo& memo = *_pose_memo;
            if (memo.valid &&
                PoseMemo::same(memo.casting_in_ground, casting_in_ground) &&
                PoseMemo::same(memo.target_in_ground, target_in_ground)) {
                this->setCacheVariableValue(state,
                    this->_casting_triangle_proximityCV, memo.proximity);
                this->setCacheVariableValue(state,
                    this->_casting_triangle_previous_contacting_triangleCV,
                    memo.target_triangle);
                this->setCacheVariableValue(state,
                    this->_casting_num_active_trianglesCV, memo.n_active);
                this->setCacheVariableValue(state,
                    this->_casting_num_contacting_trianglesCV,
                    memo.n_contacting);
                this->setCacheVariableValue(state,
                    this->_casting_num_contacting_triangles_sameCV,
                    memo.n_same);
                this->setCacheVariableValue(state,
                    this->_casting_num_contacting_triangles_neighborCV,
                    memo.n_neighbor);
                this->setCacheVariableValue(state,
                    this->_casting_num_contacting_triangles_differentCV,
                    memo.n_different);
                this->setCacheVariableValue(state,
                    this->_casting_triangle_pressureCV, memo.pressure);
                this->setCacheVariableValue(state,
                    this->_casting_triangle_potential_energyCV, memo.energy);
                this->setCacheVariableValue(state,
                    this->_casting_triangle_forceCV, memo.force);
                this->setCacheVariableValue(state,
                    this->_resultant_in_groundCV, memo.resultant);
                total_force_ground = memo.resultant[0];
                moment_casting_ground = memo.resultant[1];
                moment_target_ground = memo.resultant[2];
                restored = true;
            }
        }
        if (!restored) {
        //Proximity
        if (!this->isCacheVariableValid(state,
            this->_casting_triangle_proximityCV)) {
            SimTK::Vector casting_triangle_proximity;
            computeMeshProximity(state, casting_mesh, target_mesh,
                "casting", casting_triangle_proximity);
        }

        SimTK::Vector casting_triangle_pressure;
        SimTK::Vector casting_triangle_energy;
        SimTK::Vector_<Vec3> casting_triangle_force;

        //Pressure
        computeMeshDynamics(state, casting_mesh, target_mesh,
            casting_triangle_force, casting_triangle_pressure,
            casting_triangle_energy);

        //Force
        // (moved with the shape of a beam meniscus, if there is one)
        const Vector_<Vec3> triangle_center =
            getCastingTriangleCenters(state);

        Transform T_casting_to_ground =
            casting_frame.getTransformInGround(state);

        // Triangles without contact carry no force. The forces of all
        // contacting triangles are summed into one force and one couple on
        // each body (equivalent to applying them one by one), which avoids
        // two calls per triangle for the whole mesh.
        const Vec3 origin_casting = T_casting_to_ground.p();
        const Vec3 origin_target =
            target_frame.getTransformInGround(state).p();

        for (int i = 0; i < casting_mesh.getNumFaces(); ++i) {
            if (casting_triangle_pressure(i) <= 0) { continue; }

            const Vec3 force_ground = T_casting_to_ground.xformFrameVecToBase(
                casting_triangle_force(i));
            const Vec3 point_ground =
                T_casting_to_ground.shiftFrameStationToBase(
                    triangle_center(i));

            total_force_ground += force_ground;
            moment_casting_ground +=
                (point_ground - origin_casting) % force_ground;
            moment_target_ground +=
                (point_ground - origin_target) % (-force_ground);
        }

        Vector_<Vec3> resultant(3);
        resultant[0] = total_force_ground;
        resultant[1] = moment_casting_ground;
        resultant[2] = moment_target_ground;
        this->setCacheVariableValue(state, this->_resultant_in_groundCV,
            resultant);

        if (use_memo) {
            std::lock_guard<std::mutex> lock(_pose_memo->mutex);
            PoseMemo& memo = *_pose_memo;
            memo.casting_in_ground = casting_in_ground;
            memo.target_in_ground = target_in_ground;
            memo.proximity = this->getCacheVariableValue(state,
                this->_casting_triangle_proximityCV);
            memo.target_triangle = this->getCacheVariableValue(state,
                this->_casting_triangle_previous_contacting_triangleCV);
            memo.n_active = this->getCacheVariableValue(state,
                this->_casting_num_active_trianglesCV);
            memo.n_contacting = this->getCacheVariableValue(state,
                this->_casting_num_contacting_trianglesCV);
            memo.n_same = this->getCacheVariableValue(state,
                this->_casting_num_contacting_triangles_sameCV);
            memo.n_neighbor = this->getCacheVariableValue(state,
                this->_casting_num_contacting_triangles_neighborCV);
            memo.n_different = this->getCacheVariableValue(state,
                this->_casting_num_contacting_triangles_differentCV);
            memo.pressure = casting_triangle_pressure;
            memo.energy = casting_triangle_energy;
            memo.force = casting_triangle_force;
            memo.resultant = resultant;
            memo.valid = true;
        }
        } // not restored
    }

    applyForceToPoint(state, casting_frame, Vec3(0), total_force_ground,
        bodyForces);
    applyTorque(state, casting_frame, moment_casting_ground, bodyForces);

    applyForceToPoint(state, target_frame, Vec3(0), -total_force_ground,
        bodyForces);
    applyTorque(state, target_frame, moment_target_ground, bodyForces);

    //Compute Proximity and Pressure for Target mesh (optional for analysis)
    if (getModelingOption(state, "flip_meshes")) {
        //target proximity
        if (!this->isCacheVariableValid(state,
            this->_target_triangle_proximityCV)) {
            SimTK::Vector target_triangle_proximity;
            computeMeshProximity(state, target_mesh, casting_mesh,
                "target", target_triangle_proximity);
        }

        //target pressure (kept while the positions are the same, as above)
        if (!(this->isCacheVariableValid(state,
                this->_target_triangle_pressureCV) &&
            this->isCacheVariableValid(state,
                this->_target_triangle_potential_energyCV) &&
            this->isCacheVariableValid(state,
                this->_target_triangle_forceCV))) {
            if (get_target_pressure_method() == "force_transfer") {
                transferCastingToTarget(state);
            }
            else {
                SimTK::Vector target_triangle_pressure;
                SimTK::Vector_<SimTK::Vec3> target_triangle_force;
                SimTK::Vector target_triangle_energy;

                computeMeshDynamics(state, target_mesh, casting_mesh,
                    target_triangle_force, target_triangle_pressure,
                    target_triangle_energy);
            }
        }

        /*setCacheVariableValue(state,
            "target.triangle.proximity", target_triangle_proximity);

        setCacheVariableValue(state,
            "target.triangle.pressure", target_triangle_pressure);

        setCacheVariableValue(state,
            "target.triangle.potential_energy", target_triangle_energy);*/
    }
}

//Compute Contact Stats
void Esrafilian2027ArticularContactForce::realizeContactMetricCaches(
    const SimTK::State& state) const
{
    const Esrafilian2027ContactMesh& casting_mesh =
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh");

    const Esrafilian2027ContactMesh& target_mesh =
        getConnectee<Esrafilian2027ContactMesh>("target_mesh");

    const SimTK::Vector& casting_triangle_proximity = 
        this->getCacheVariableValue(
            state, this->_casting_triangle_proximityCV);

    const SimTK::Vector& casting_triangle_pressure = 
        this->getCacheVariableValue(
            state, this->_casting_triangle_pressureCV);

    std::vector<int> casting_faces;
    for (int i = 0; i < casting_mesh.getNumFaces(); ++i) {
        casting_faces.push_back(i);
    }

    auto stats = computeContactStats(casting_mesh, casting_triangle_proximity,
        casting_triangle_pressure,casting_faces);
    
    this->setCacheVariableValue(state, 
        this->_casting_total_contact_areaCV, stats.contact_area);
    this->setCacheVariableValue(state, 
        this->_casting_total_mean_proximityCV, stats.mean_proximity);
    this->setCacheVariableValue(state, 
        this->_casting_total_max_proximityCV, stats.max_proximity);
    this->setCacheVariableValue(state, 
        this->_casting_total_center_of_proximityCV, stats.center_of_proximity);
    this->setCacheVariableValue(state, 
        this->_casting_total_mean_pressureCV, stats.mean_pressure);
    this->setCacheVariableValue(state, 
        this->_casting_total_max_pressureCV, stats.max_pressure);
    this->setCacheVariableValue(state, 
        this->_casting_total_center_of_pressureCV, stats.center_of_pressure);
    this->setCacheVariableValue(state, 
        this->_casting_total_contact_forceCV, stats.contact_force);
    this->setCacheVariableValue(state, 
        this->_casting_total_contact_momentCV, stats.contact_moment);
 

    //Target mesh computations (not used in applied contact force calculation)
    SimTK::Vector target_triangle_proximity;
    SimTK::Vector target_triangle_pressure;

    if (getModelingOption(state, "flip_meshes")) {
        
        target_triangle_proximity = 
            this->getCacheVariableValue(state, 
                this->_target_triangle_proximityCV);

        target_triangle_pressure = 
            this->getCacheVariableValue(state, 
                this->_target_triangle_pressureCV);

        //target contact stats
        std::vector<int> Tcasting_faces;
        for (int i = 0; i < target_mesh.getNumFaces(); ++i) {
            Tcasting_faces.push_back(i);
        }

        auto Tstats = computeContactStats(target_mesh, target_triangle_proximity,
            target_triangle_pressure,Tcasting_faces);
    
        this->setCacheVariableValue(state,
            this->_target_total_contact_areaCV, Tstats.contact_area);
        this->setCacheVariableValue(state,
            this->_target_total_mean_proximityCV, Tstats.mean_proximity);
        this->setCacheVariableValue(state,
            this->_target_total_max_proximityCV, Tstats.max_proximity);
        this->setCacheVariableValue(state,
            this->_target_total_center_of_proximityCV, Tstats.center_of_proximity);
        this->setCacheVariableValue(state,
            this->_target_total_mean_pressureCV, Tstats.mean_pressure);
        this->setCacheVariableValue(state,
            this->_target_total_max_pressureCV, Tstats.max_pressure);
        this->setCacheVariableValue(state,
            this->_target_total_center_of_pressureCV, Tstats.center_of_pressure);
        this->setCacheVariableValue(state,
            this->_target_total_contact_forceCV, Tstats.contact_force);
        this->setCacheVariableValue(state,
            this->_target_total_contact_momentCV, Tstats.contact_moment);
    }

    //regional casting stats
    const std::vector<std::vector<int>>& casting_region_tri_ind = 
        casting_mesh.getRegionalTriangleIndices();

    const int nCastingRegions = casting_mesh.getNumRegions();

    SimTK::Vector reg_contact_area(nCastingRegions, 0.0);
    SimTK::Vector reg_mean_proximity(nCastingRegions, 0.0);
    SimTK::Vector reg_max_proximity(nCastingRegions, 0.0);
    SimTK::Vector_<SimTK::Vec3> reg_COPrx(nCastingRegions, SimTK::Vec3(0));
    SimTK::Vector reg_mean_pressure(nCastingRegions, 0.0);
    SimTK::Vector reg_max_pressure(nCastingRegions, 0.0);
    SimTK::Vector_<SimTK::Vec3> reg_COP(nCastingRegions, SimTK::Vec3(0));
    SimTK::Vector_<SimTK::Vec3> reg_contact_force(nCastingRegions, SimTK::Vec3(0));
    SimTK::Vector_<SimTK::Vec3> reg_contact_moment(nCastingRegions, SimTK::Vec3(0));

    for (int i = 0; i < nCastingRegions; ++i) {
        auto stats = computeContactStats(casting_mesh, 
            casting_triangle_proximity, casting_triangle_pressure,
            casting_region_tri_ind[i]);

        reg_contact_area(i) = stats.contact_area;
        reg_mean_proximity(i) = stats.mean_proximity;
        reg_max_proximity(i) = stats.max_proximity;
        reg_COPrx(i) = stats.center_of_proximity;
        reg_mean_pressure(i) = stats.mean_pressure;
        reg_max_pressure(i) = stats.max_pressure;
        reg_COP(i) = stats.center_of_pressure;
        reg_contact_force(i) = stats.contact_force;
        reg_contact_moment(i) = stats.contact_moment;
    }
    this->setCacheVariableValue(state,
        this->_casting_regional_contact_areaCV, reg_contact_area);
    this->setCacheVariableValue(state,
        this->_casting_regional_mean_proximityCV, reg_mean_proximity);
    this->setCacheVariableValue(state,
        this->_casting_regional_max_proximityCV, reg_max_proximity);
    this->setCacheVariableValue(state,
        this->_casting_regional_center_of_proximityCV, reg_COPrx);
    this->setCacheVariableValue(state,
        this->_casting_regional_mean_pressureCV, reg_mean_pressure);
    this->setCacheVariableValue(state,
        this->_casting_regional_max_pressureCV, reg_max_pressure);
    this->setCacheVariableValue(state,
        this->_casting_regional_center_of_pressureCV, reg_COP);
    this->setCacheVariableValue(state,
        this->_casting_regional_contact_forceCV, reg_contact_force);
    this->setCacheVariableValue(state,
        this->_casting_regional_contact_momentCV, reg_contact_moment);

    //target
    if (getModelingOption(state, "flip_meshes")) {
        
        const std::vector<std::vector<int>>& target_region_tri_ind =
            target_mesh.getRegionalTriangleIndices();

        const int nTargetRegions = target_mesh.getNumRegions();
        reg_contact_area.resize(nTargetRegions);
        reg_mean_proximity.resize(nTargetRegions);
        reg_max_proximity.resize(nTargetRegions);
        reg_COPrx.resize(nTargetRegions);
        reg_mean_pressure.resize(nTargetRegions);
        reg_max_pressure.resize(nTargetRegions);
        reg_COP.resize(nTargetRegions);
        reg_contact_force.resize(nTargetRegions);
        reg_contact_moment.resize(nTargetRegions);

        for (int i = 0; i < nTargetRegions; ++i) {
            auto stats = computeContactStats(target_mesh, 
                target_triangle_proximity, target_triangle_pressure, target_region_tri_ind[i]);

            reg_contact_area(i) = stats.contact_area;
            reg_mean_proximity(i) = stats.mean_proximity;
            reg_max_proximity(i) = stats.max_proximity;
            reg_COPrx(i) = stats.center_of_proximity;
            reg_mean_pressure(i) = stats.mean_pressure;
            reg_max_pressure(i) = stats.max_pressure;
            reg_COP(i) = stats.center_of_pressure;
            reg_contact_force(i) = stats.contact_force;
            reg_contact_moment(i) = stats.contact_moment;
        }

        this->setCacheVariableValue(state,
            this->_target_regional_contact_areaCV, reg_contact_area);
        this->setCacheVariableValue(state,
            this->_target_regional_mean_proximityCV, reg_mean_proximity);
        this->setCacheVariableValue(state,
            this->_target_regional_max_proximityCV, reg_max_proximity);
        this->setCacheVariableValue(state,
            this->_target_regional_center_of_proximityCV, reg_COPrx);
        this->setCacheVariableValue(state,
            this->_target_regional_mean_pressureCV, reg_mean_pressure);
        this->setCacheVariableValue(state,
            this->_target_regional_max_pressureCV, reg_max_pressure);
        this->setCacheVariableValue(state,
            this->_target_regional_center_of_pressureCV, reg_COP);
        this->setCacheVariableValue(state,
            this->_target_regional_contact_forceCV, reg_contact_force);
        this->setCacheVariableValue(state,
            this->_target_regional_contact_momentCV, reg_contact_moment);
    }
}

double Esrafilian2027ArticularContactForce::
computePotentialEnergy(const SimTK::State& state) const
{
    if (!this->isCacheVariableValid(state, this->_casting_triangle_potential_energyCV)) {
        const Esrafilian2027ContactMesh& casting_mesh =
            getConnectee<Esrafilian2027ContactMesh>("casting_mesh");

        const Esrafilian2027ContactMesh& target_mesh =
            getConnectee<Esrafilian2027ContactMesh>("target_mesh");

        computeMeshDynamics(state,target_mesh, casting_mesh);
    }
    const SimTK::Vector& triangle_energy = this->getCacheVariableValue(
        state, this->_casting_triangle_potential_energyCV);
    return triangle_energy.sum();
}

Vec3 Esrafilian2027ArticularContactForce::
computeContactForceVector(double pressure, double area, Vec3 normal) const
{
    Vec3 force = normal * pressure * area;
    return force;
}

Vec3 Esrafilian2027ArticularContactForce::
computeContactMomentVector(double pressure, double area, Vec3 normal,
    Vec3 center) const
{
    Vec3 force = normal * pressure * area;
    Vec3 moment = SimTK::cross(center,force);
    return moment;
}

namespace {
// Force transfer to the target mesh: a ray along the casting normal finds the
// target triangle within this distance (either direction); a casting point
// whose ray misses uses the triangle of its contact, else the nearest target
// triangle center within the fallback radius.
const double TARGET_RAY_RANGE = 0.006;          // [m] (in front of or behind the point)
const double TARGET_FALLBACK_RADIUS = 0.0015;   // [m]
}

void Esrafilian2027ArticularContactForce::transferCastingToTarget(
    const SimTK::State& state) const
{
    const Esrafilian2027ContactMesh& casting_mesh =
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh");
    const Esrafilian2027ContactMesh& target_mesh =
        getConnectee<Esrafilian2027ContactMesh>("target_mesh");

    const Vector& pressure = getCacheVariableValue(
        state, _casting_triangle_pressureCV);
    const Vector& energy = getCacheVariableValue(
        state, _casting_triangle_potential_energyCV);
    const Vector_<Vec3>& force = getCacheVariableValue(
        state, _casting_triangle_forceCV);
    const std::vector<int>& contact_tri = getCacheVariableValue(
        state, _casting_triangle_previous_contacting_triangleCV);
    const Vector& area_c = casting_mesh.getTriangleAreas();
    const Vector& area_t = target_mesh.getTriangleAreas();
    const Vector_<UnitVec3>& normal_c = casting_mesh.getTriangleNormals();
    const Matrix_<Vec3>& vertex = casting_mesh.getFaceVertexLocations();
    const Vector_<Vec3>& rest_center = casting_mesh.getTriangleCenters();
    const Vector_<Vec3> center = getCastingTriangleCenters(state);
    const int n_target = target_mesh.getNumFaces();
    const Transform MeshCtoMeshT = casting_mesh.getMeshFrame().
        findTransformBetween(state, target_mesh.getMeshFrame());

    const int n = get_target_transfer_subdivision();
    const double share = 1.0 / (n * n);

    Vector transferred_force(n_target, 0.0), target_energy(n_target, 0.0);
    Vector_<Vec3> target_force(n_target, Vec3(0.0));
    double total_force = 0.0, lost_force = 0.0;
    for (int c = 0; c < casting_mesh.getNumFaces(); ++c) {
        if (!(pressure[c] > 0.0)) { continue; }
        const double f = pressure[c] * area_c[c];
        total_force += f;
        // equal and opposite force, in the frame of the target mesh
        const Vec3 f_target = -MeshCtoMeshT.xformFrameVecToBase(force[c]);
        // (a deformed casting mesh, e.g. a beam meniscus, moves its center)
        const Vec3 shift = center[c] - rest_center[c];
        const UnitVec3 ray_direction(
            MeshCtoMeshT.xformFrameVecToBase(normal_c[c]));

        // n x n sub-triangles (n (n + 1) / 2 pointing like the triangle and
        // n (n - 1) / 2 the other way), each with 1 / n^2 of the force
        for (int i = 0; i < n; ++i) {
            for (int j = 0; i + j < n; ++j) {
                for (int down = 0; down < 2; ++down) {
                    if (down && i + j >= n - 1) { continue; }
                    const double o = down ? 2.0 / 3.0 : 1.0 / 3.0;
                    const double u = (i + o) / n, v = (j + o) / n;
                    const Vec3 point = MeshCtoMeshT.shiftFrameStationToBase(
                        (1.0 - u - v) * vertex(c, 0) + u * vertex(c, 1) +
                        v * vertex(c, 2) + shift);

                    // nearest hit of the ray, in front of or behind the point
                    int t = -1, t_behind = -1; Vec3 hit_point; Real distance;
                    double d_front = TARGET_RAY_RANGE, d_behind = TARGET_RAY_RANGE;
                    if (target_mesh.rayIntersectMesh(point, -ray_direction, 0.0,
                            TARGET_RAY_RANGE, t, hit_point, distance)) {
                        d_front = distance;
                    } else { t = -1; }
                    if (target_mesh.rayIntersectMesh(point, ray_direction, 0.0,
                            TARGET_RAY_RANGE, t_behind, hit_point, distance)) {
                        d_behind = distance;
                        if (t < 0 || d_behind < d_front) { t = t_behind; }
                    }
                    if (t < 0) {
                        t = (contact_tri[c] >= 0 && contact_tri[c] < n_target) ?
                            contact_tri[c] : target_mesh.findNearestTriangle(
                                point, TARGET_FALLBACK_RADIUS);
                    }
                    if (t < 0) { lost_force += share * f; continue; }
                    transferred_force[t] += share * f;
                    target_energy[t] += share * energy[c];
                    target_force[t] += share * f_target;
                }
            }
        }
    }

    if (!_transfer_loss_warning_issued && lost_force > 0.01 * total_force) {
        _transfer_loss_warning_issued = true;
        log_warn("{}: {} N of the {} N of the casting mesh could not be "
            "transferred to the target mesh (no ray hit within {} m, no "
            "contact triangle and no target triangle center within {} m of "
            "the casting point), so the target pressure is too low; this "
            "warning is shown once.", getName(), lost_force, total_force,
            TARGET_RAY_RANGE, TARGET_FALLBACK_RADIUS);
    }

    Vector target_pressure(n_target, 0.0);
    for (int t = 0; t < n_target; ++t) {
        if (area_t[t] > 0.0) { target_pressure[t] = transferred_force[t] / area_t[t]; }
    }
    setCacheVariableValue(state, _target_triangle_pressureCV, target_pressure);
    setCacheVariableValue(state, _target_triangle_potential_energyCV,
        target_energy);
    setCacheVariableValue(state, _target_triangle_forceCV, target_force);
}

const Esrafilian2027ContactMesh::SurfaceLayerResponse&
Esrafilian2027ArticularContactForce::calcSurfaceLayer(
    const SimTK::State& state, bool casting) const
{
    // the three outputs of one mesh come from one evaluation
    auto& cache = casting ? _casting_surface_layerCV : _target_surface_layerCV;
    if (isCacheVariableValid(state, cache)) {
        return getCacheVariableValue(state, cache);
    }

    const Esrafilian2027ContactMesh& casting_mesh =
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh");
    const Esrafilian2027ContactMesh& target_mesh =
        getConnectee<Esrafilian2027ContactMesh>("target_mesh");
    if (get_elastic_foundation_formulation() != "frpve") {
        // calibrated for the 'frpve' contact only: zero, not evaluated
        const int n = (int)(casting ? casting_mesh : target_mesh).
            getTriangleAreas().size();
        Esrafilian2027ContactMesh::SurfaceLayerResponse none;
        none.max_principal_stress.resize(n); none.max_principal_stress = 0.0;
        none.fibril_strain.resize(n);        none.fibril_strain = 0.0;
        none.max_shear_strain.resize(n);     none.max_shear_strain = 0.0;
        setCacheVariableValue(state, cache, none);
        return getCacheVariableValue(state, cache);
    }
    setCacheVariableValue(state, cache, casting ?
        casting_mesh.calcSurfaceLayerResponse(target_mesh.getFrpveTissue(),
            getCastingTrianglePressure(state),
            getCastingTriangleProximity(state)) :
        target_mesh.calcSurfaceLayerResponse(casting_mesh.getFrpveTissue(),
            getTargetTrianglePressure(state),
            getTargetTriangleProximity(state)));
    return getCacheVariableValue(state, cache);
}

Esrafilian2027ArticularContactForce::ContactStats
Esrafilian2027ArticularContactForce::computeContactStats(
    const Esrafilian2027ContactMesh& mesh,
    const SimTK::Vector& total_triangle_proximity,
    const SimTK::Vector& total_triangle_pressure,
    const std::vector<int>& triIndices) const
{
    // One pass over the triangles with scalar sums (no copies of the
    // triangle data): the triangles without pressure and without overlap, the
    // large majority, add nothing. Gaps (negative proximity, 'frpve') do not
    // count for the proximity; a center without weight is -1.
    const SimTK::Vector& area = mesh.getTriangleAreas();
    const SimTK::Vector_<UnitVec3>& normal = mesh.getTriangleNormals();
    const SimTK::Vector_<Vec3>& center = mesh.getTriangleCenters();

    int n_contacting = 0;
    double pressure_sum = 0.0, proximity_sum = 0.0, max_pressure = 0.0,
        max_proximity = 0.0, contact_area = 0.0, w_prx = 0.0, w_prs = 0.0;
    Vec3 prx_moment(0.0), prs_moment(0.0);      // sums of weight * center
    ContactStats stats;
    stats.contact_force = 0.0;
    stats.contact_moment = 0.0;

    for (const int i : triIndices) {
        const double p = total_triangle_pressure(i);
        const double prox = total_triangle_proximity(i);
        if (p == 0.0 && !(prox > 0.0)) { continue; }

        if (p > 0.0) { n_contacting++; contact_area += area(i); }
        pressure_sum += p;
        max_pressure = std::max(max_pressure, std::abs(p));
        const double prx = std::max(prox, 0.0);
        proximity_sum += prx;
        max_proximity = std::max(max_proximity, prox);

        const Vec3& c = center(i);
        const double wx = prx * area(i), wp = p * area(i);
        w_prx += wx; prx_moment += wx * c;
        w_prs += wp; prs_moment += wp * c;

        stats.contact_force += computeContactForceVector(p, area(i), -normal(i));
        stats.contact_moment += computeContactMomentVector(
            p, area(i), -normal(i), c);
    }

    stats.contact_area = contact_area;
    stats.mean_pressure = n_contacting ? pressure_sum / n_contacting : 0.0;
    stats.mean_proximity = n_contacting ? proximity_sum / n_contacting : 0.0;
    stats.max_pressure = max_pressure;
    stats.max_proximity = std::max(max_proximity, 0.0);
    stats.center_of_proximity = (w_prx > 0) ? prx_moment / w_prx : Vec3(-1.0);
    //(its own weight: overlap without pressure has no center of pressure)
    stats.center_of_pressure = (w_prs > 0) ? prs_moment / w_prs : Vec3(-1.0);
    return stats;
}

namespace {

// Labels of the total and regional columns of one mesh, in the order written
// by getRecordValues(). Regional columns are named with the anatomical region
// names of the mesh (e.g. regional.contact_force_medial_anterior_x).
void appendMeshLabels(OpenSim::Array<std::string>& labels,
        const std::string& prefix, const std::vector<std::string>& regions) {

    labels.append(prefix + ".total.contact_area");
    labels.append(prefix + ".total.mean_proximity");
    labels.append(prefix + ".total.max_proximity");
    labels.append(prefix + ".total.center_of_proximity_x");
    labels.append(prefix + ".total.center_of_proximity_y");
    labels.append(prefix + ".total.center_of_proximity_z");
    labels.append(prefix + ".total.mean_pressure");
    labels.append(prefix + ".total.max_pressure");
    labels.append(prefix + ".total.center_of_pressure_x");
    labels.append(prefix + ".total.center_of_pressure_y");
    labels.append(prefix + ".total.center_of_pressure_z");
    labels.append(prefix + ".total.contact_force_x");
    labels.append(prefix + ".total.contact_force_y");
    labels.append(prefix + ".total.contact_force_z");
    labels.append(prefix + ".total.contact_moment_x");
    labels.append(prefix + ".total.contact_moment_y");
    labels.append(prefix + ".total.contact_moment_z");

    struct Metric { const char* name; bool vec3; };
    const Metric metrics[] = {
        {"contact_area", false}, {"mean_proximity", false},
        {"max_proximity", false}, {"center_of_proximity", true},
        {"mean_pressure", false}, {"max_pressure", false},
        {"center_of_pressure", true}, {"contact_force", true},
        {"contact_moment", true}};
    const char* axes[] = {"x", "y", "z"};

    for (const Metric& metric : metrics) {
        for (const std::string& region : regions) {
            const std::string label = prefix + ".regional." + metric.name +
                "_" + region;
            if (metric.vec3) {
                for (const char* axis : axes) {
                    labels.append(label + "_" + axis);
                }
            }
            else {
                labels.append(label);
            }
        }
    }
}

} // namespace

OpenSim::Array<std::string> Esrafilian2027ArticularContactForce::
getRecordLabels() const {
    // Can only return casting_mesh computations because target_mesh is
    // not used in computation of force, so if the flip_meshes ModelingOption
    // is not set, target_mesh values will not be valid

    const Esrafilian2027ContactMesh& casting_mesh =
        getSocket<Esrafilian2027ContactMesh>("casting_mesh").getConnectee();

    const Esrafilian2027ContactMesh& target_mesh =
        getSocket<Esrafilian2027ContactMesh>("target_mesh").getConnectee();

    OpenSim::Array<std::string> labels("");

    appendMeshLabels(labels, getName() + "." + casting_mesh.getName(),
        casting_mesh.getRegionalNames());
    appendMeshLabels(labels, getName() + "." + target_mesh.getName(),
        target_mesh.getRegionalNames());

    return labels;
}


OpenSim::Array<double> Esrafilian2027ArticularContactForce::
getRecordValues(const SimTK::State& state) const {
    
    if (!this->isCacheVariableValid(state, _casting_total_contact_areaCV)) {
        realizeContactMetricCaches(state);
    }

    //Total
    const double& casting_contact_area = this->getCacheVariableValue(state,
        this->_casting_total_contact_areaCV);

    const double& casting_mean_proximity = this->getCacheVariableValue(state, 
        this->_casting_total_mean_proximityCV);

    const double& casting_max_proximity = this->getCacheVariableValue(state, 
        this->_casting_total_max_proximityCV);

    const SimTK::Vec3& casting_center_of_proximity = 
        this->getCacheVariableValue(state, 
            this->_casting_total_center_of_proximityCV);

    const double& casting_mean_pressure = this->getCacheVariableValue(state, 
        this->_casting_total_mean_pressureCV);

    const double& casting_max_pressure = this->getCacheVariableValue(state, 
        this->_casting_total_max_pressureCV);

    const SimTK::Vec3& casting_center_of_pressure = 
        this->getCacheVariableValue(state, 
            this->_casting_total_center_of_pressureCV);

    const SimTK::Vec3& casting_contact_force = this->getCacheVariableValue(
        state, this->_casting_total_contact_forceCV);

    const SimTK::Vec3& casting_contact_moment =  this->getCacheVariableValue(
        state, this->_casting_total_contact_momentCV);

    // Regional
    const SimTK::Vector& casting_regional_contact_area = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_contact_areaCV);

    const SimTK::Vector& casting_regional_mean_proximity = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_mean_proximityCV);

    const SimTK::Vector& casting_regional_max_proximity = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_max_proximityCV);

    const SimTK::Vector_<SimTK::Vec3>& casting_regional_center_of_proximity = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_center_of_proximityCV);
    
    const SimTK::Vector& casting_regional_mean_pressure = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_mean_pressureCV);

    const SimTK::Vector& casting_regional_max_pressure = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_max_pressureCV);

    const SimTK::Vector_<SimTK::Vec3>& casting_regional_center_of_pressure = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_center_of_pressureCV);

    const SimTK::Vector_<SimTK::Vec3>& casting_regional_contact_force = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_contact_forceCV);

    const SimTK::Vector_<SimTK::Vec3>& casting_regional_contact_moment = 
        this->getCacheVariableValue(state, 
            this->_casting_regional_contact_momentCV);

    OpenSim::Array<double> values;

    // Regional values are written in the same order as the labels, region by
    // region within each metric
    auto appendScalars = [&values](const SimTK::Vector& v) {
        for (int r = 0; r < v.size(); ++r) { values.append(v[r]); }
    };
    auto appendVec3 = [&values](const SimTK::Vector_<SimTK::Vec3>& v) {
        for (int r = 0; r < v.size(); ++r) {
            for (int k = 0; k < 3; ++k) { values.append(v[r][k]); }
        }
    };
    
    values.append(casting_contact_area);
    values.append(casting_mean_proximity);
    values.append(casting_max_proximity); 
    values.append(casting_center_of_proximity(0));
    values.append(casting_center_of_proximity(1));
    values.append(casting_center_of_proximity(2));
    values.append(casting_mean_pressure);
    values.append(casting_max_pressure);    
    values.append(casting_center_of_pressure(0));
    values.append(casting_center_of_pressure(1));
    values.append(casting_center_of_pressure(2));
    values.append(casting_contact_force(0));
    values.append(casting_contact_force(1));
    values.append(casting_contact_force(2));
    values.append(casting_contact_moment(0));
    values.append(casting_contact_moment(1));
    values.append(casting_contact_moment(2));

    appendScalars(casting_regional_contact_area);
    appendScalars(casting_regional_mean_proximity);
    appendScalars(casting_regional_max_proximity);
    appendVec3(casting_regional_center_of_proximity);
    appendScalars(casting_regional_mean_pressure);
    appendScalars(casting_regional_max_pressure);
    appendVec3(casting_regional_center_of_pressure);
    appendVec3(casting_regional_contact_force);
    appendVec3(casting_regional_contact_moment);

    
    if (getModelingOption(state, "flip_meshes")) {
        //Total
        const double& target_contact_area = this->getCacheVariableValue(
            state, this->_target_total_contact_areaCV);

        const double& target_mean_proximity = this->getCacheVariableValue(
            state, this->_target_total_mean_proximityCV);

        const double& target_max_proximity = this->getCacheVariableValue(
            state, this->_target_total_max_proximityCV);

        const SimTK::Vec3& target_center_of_proximity = 
            this->getCacheVariableValue(state,
               this->_target_total_center_of_proximityCV);

        const double& target_mean_pressure = this->getCacheVariableValue(
            state, this->_target_total_mean_pressureCV);

        const double& target_max_pressure = this->getCacheVariableValue(
            state, this->_target_total_max_pressureCV);

        const SimTK::Vec3& target_center_of_pressure = 
            this->getCacheVariableValue(
                state, this->_target_total_center_of_pressureCV);

        const SimTK::Vec3& target_contact_force = 
            this->getCacheVariableValue(state,
                this->_target_total_contact_forceCV);

        const SimTK::Vec3& target_contact_moment = 
            this->getCacheVariableValue(state, 
                this->_target_total_contact_momentCV);
        // Regional
        const SimTK::Vector& target_regional_contact_area = 
            this->getCacheVariableValue(state,
                this->_target_regional_contact_areaCV);

        const SimTK::Vector& target_regional_mean_proximity = 
            this->getCacheVariableValue(state,
                this->_target_regional_mean_proximityCV);

        const SimTK::Vector& target_regional_max_proximity = 
            this->getCacheVariableValue(state, 
                this->_target_regional_max_proximityCV);

        const SimTK::Vector_<SimTK::Vec3>& target_regional_center_of_proximity = 
            this->getCacheVariableValue(state, 
                this->_target_regional_center_of_proximityCV);
    
        const SimTK::Vector& target_regional_mean_pressure = 
            this->getCacheVariableValue(state, 
                this->_target_regional_mean_pressureCV);

        const SimTK::Vector& target_regional_max_pressure = 
            this->getCacheVariableValue(state, 
                this->_target_regional_max_pressureCV);

        const SimTK::Vector_<SimTK::Vec3>& target_regional_center_of_pressure = 
            this->getCacheVariableValue(state, 
                this->_target_regional_center_of_pressureCV);

        const SimTK::Vector_<SimTK::Vec3>& target_regional_contact_force = 
            this->getCacheVariableValue(state, 
                this->_target_regional_contact_forceCV);

        const SimTK::Vector_<SimTK::Vec3>& target_regional_contact_moment = 
            this->getCacheVariableValue(state, 
                this->_target_regional_contact_momentCV);
    
        values.append(target_contact_area);
        values.append(target_mean_proximity);
        values.append(target_max_proximity); 
        values.append(target_center_of_proximity(0));
        values.append(target_center_of_proximity(1));
        values.append(target_center_of_proximity(2));
        values.append(target_mean_pressure);
        values.append(target_max_pressure);
        values.append(target_center_of_pressure(0));
        values.append(target_center_of_pressure(1));
        values.append(target_center_of_pressure(2));
        values.append(target_contact_force(0));
        values.append(target_contact_force(1));
        values.append(target_contact_force(2));
        values.append(target_contact_moment(0));
        values.append(target_contact_moment(1));
        values.append(target_contact_moment(2));

        appendScalars(target_regional_contact_area);
        appendScalars(target_regional_mean_proximity);
        appendScalars(target_regional_max_proximity);
        appendVec3(target_regional_center_of_proximity);
        appendScalars(target_regional_mean_pressure);
        appendScalars(target_regional_max_pressure);
        appendVec3(target_regional_center_of_pressure);
        appendVec3(target_regional_contact_force);
        appendVec3(target_regional_contact_moment);
    }
    else {
    // No Target data computed
        // 17 total columns plus 17 per region (5 scalar + 4 Vec3 metrics)
        int nTargetLabels = 17 + 17 *
            getSocket<Esrafilian2027ContactMesh>("target_mesh").getConnectee().
            getNumRegions();

        for (int i = 0; i < nTargetLabels; i++) {
            values.append(-1);
        }
    }

    return values;
}