/* -------------------------------------------------------------------------- *
 *                      Esrafilian2027ContactMesh.cpp                              *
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

#include "Esrafilian2027ContactMesh.h"
#include <sstream>
#include <OpenSim/Common/PropertyStr.h>

#include "OpenSim/Common/Object.h"
#include "OpenSim/Simulation/Model/Model.h"
#include "OpenSim/Simulation/SimbodyEngine/Body.h"

#include <OpenSim/Common/ScaleSet.h>
#include <OpenSim/Simulation/Model/PhysicalOffsetFrame.h>
// #include "simmath/internal/common.h"
// #include "simmath/LinearAlgebra.h"
// #include "simmath/internal/ContactGeometry.h"
// #include "simmath/internal/OrientedBoundingBox.h"
// #include "simmath/internal/OBBTree.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <cmath>
#include <math.h>
#include <set>
#include <unordered_map>
#include <vector>

using namespace OpenSim;

namespace {
// Constants of the surface layer surrogate (lengths in mm, pressures in MPa)
const double FIBRIL_STRESS_SCALE = 4.0 * 12.16;     // 4 primary fibrils of the weight 12.16 each
const double MIN_THICKNESS = 1e-3;                  // [mm]
const double MIN_OVERLAP_RATIO = 1e-3;              // floor of the overlap depth / thickness
const double PRESSURE_FLOOR = 1e-6;                 // [MPa] floor of the pressure in p^m
const double LAPLACIAN_FLOOR = 1e-6;                // [MPa] added to h^2 lap before the power
const double EDGE_OFFSET = 0.5;                     // [mm] added to the distance to the edge
const double HESSIAN_REGULARISATION = 1e-9;
const int MIN_HESSIAN_NEIGHBOURS = 9;               // fewer: no curvature (H = 0)
const int MIN_LOADED_AND_FREE = 3;                  // loaded and unloaded triangles needed for an edge
}

using std::set;

//=============================================================================
// CONSTRUCTOR
//=============================================================================

Esrafilian2027ContactMesh::Esrafilian2027ContactMesh()
        : ContactGeometry(), _decorative_mesh(nullptr) {
    setNull();
    constructProperties();
    _mesh_is_cached = false;
    _init_mesh_from_file = true;
}

Esrafilian2027ContactMesh::Esrafilian2027ContactMesh(
        const std::string& name, const std::string& mesh_file)
        : ContactGeometry(), _decorative_mesh(nullptr) {
    setNull();
    constructProperties();
    _mesh_is_cached = false;
    _init_mesh_from_file = true;

    setName(name);
    set_mesh_file(mesh_file);
}

Esrafilian2027ContactMesh::Esrafilian2027ContactMesh(const std::string& name,
        const std::string& mesh_file, const PhysicalFrame& parent_frame)
        : ContactGeometry(parent_frame), _decorative_mesh(nullptr) {
    setNull();
    constructProperties();
    _mesh_is_cached = false;
    _init_mesh_from_file = true;

    setName(name);
    set_mesh_file(mesh_file);
    updSocket<PhysicalFrame>("scale_frame").connect(parent_frame);
}

Esrafilian2027ContactMesh::Esrafilian2027ContactMesh(const std::string& name,
        const std::string& mesh_file, const PhysicalFrame& frame,
        const SimTK::Vec3& location, const SimTK::Vec3& orientation)
        : ContactGeometry(location, orientation, frame) {
    Esrafilian2027ContactMesh(name, mesh_file, frame);
}

Esrafilian2027ContactMesh::Esrafilian2027ContactMesh(const std::string& name,
        const std::string& mesh_file, const PhysicalFrame& frame,
        const SimTK::Vec3& location, const SimTK::Vec3& orientation,
        bool use_variable_thickness, const std::string& mesh_back_file,
        double min_thickness, double max_thickness)
        : ContactGeometry(location, orientation, frame) {
    Esrafilian2027ContactMesh(name, mesh_file, frame, location, orientation);
    set_use_variable_thickness(use_variable_thickness);
    set_mesh_back_file(mesh_back_file);
    set_min_thickness(min_thickness);
    set_max_thickness(max_thickness);
}

Esrafilian2027ContactMesh::Esrafilian2027ContactMesh(const std::string& name,
        SimTK::Vector_<SimTK::Vec3> vertices,
        std::vector<std::vector<int>> triangles) {
    setNull();
    constructProperties();

    setName(name);
    _mesh_is_cached = true;
    _init_mesh_from_file = false;

    _faces = triangles;

    _num_faces = static_cast<int>(triangles.size());

    _vertex_locations = vertices;
    _num_vertices = vertices.size();

    initializeMesh();
}

void Esrafilian2027ContactMesh::setNull() {
    setAuthors("Colin Smith");
    setReferences(
            "Smith, C. R., Won Choi, K., Negrut, D., & Thelen, D. G. (2018)."
            "Efficient computation of cartilage contact pressures within "
            "dynamic "
            "simulations of movement. Computer Methods in Biomechanics and "
            "Biomedical Engineering: Imaging & Visualization, 6(5), 491-498.");

    // Set defaults
    _ray_intersect_distance = -1;
    _ray_intersect_point = -1;
    _ray_intersect_tri = -1;
}

void Esrafilian2027ContactMesh::constructProperties() {
    constructProperty_mesh_file("");
    constructProperty_elastic_modulus(1000000.0);
    constructProperty_poissons_ratio(0.45);
    constructProperty_thickness(0.005);
    constructProperty_use_variable_thickness(false);
    constructProperty_mesh_back_file("");
    constructProperty_min_thickness(0.001);
    constructProperty_max_thickness(0.01);
    constructProperty_thickness_smoothing_iterations(1);
    constructProperty_scale_factors(SimTK::Vec3(1.0));
    constructProperty_frpve_modulus();
    constructProperty_frpve_shear_modulus();
    constructProperty_frpve_spreading_exponent();
    constructProperty_frpve_stiffening_exponent();
    constructProperty_frpve_tissue();
    constructProperty_fibril_axes_file();
}

void Esrafilian2027ContactMesh::extendScale(
        const SimTK::State& s, const ScaleSet& scaleSet) {
    Super::extendScale(s, scaleSet);
    SimTK::Vec3 scale_factors = getScaleFactors(
            scaleSet, getConnectee<PhysicalFrame>("scale_frame"));

    set_scale_factors(scale_factors);
    _mesh_is_cached = false;
}

bool Esrafilian2027ContactMesh::getFrpveTissueValues(
    const std::string& tissue, double& K, double& G)
{
    // FRPVE_TISSUE_TABLE (Pa). Update here after each refit (together with
    // getFrpveTissueExponent() and getFrpveTissueStiffeningExponent(): K, G,
    // m and s of one tissue belong together).
    // 2026-12-17: tibia, femur and patella refitted to the FE knees of the
    // Uhlrich subjects (FEBio, cartilage on cartilage) with the table method
    // (FRPVE-COMAK repository: fit_contact/fit_tables2.py, cost = pressure
    // + pressure gradient + 99th percentile peak, every frame weighted alike)
    // on 42 cases (walking, squats), checked on the 85 cases of 9 subjects in
    // the cartilage-only compartment tests. ONE set of femoral cartilage
    // values serves the tibiofemoral and the patellofemoral contact (the
    // old frpve_target_* overrides of the pf_contact are not needed any
    // more). The strain stiffening exponent s is part of the table now.
    // 'meniscus' is the rigid meniscus; 'meniscus_beam' is used by the
    // contact instead of 'meniscus' when an Esrafilian2027BeamMeniscus
    // deforms the mesh (hoop modulus 30 MPa, shear modulus 300 MPa of the
    // beams).
    // 2026-12-24 (second refit): the beam meniscus ('meniscus_beam') and the
    // rigid meniscus ('meniscus') refitted on the final cartilage values
    // (training set: 152 compartment states of 43 cases; K, G, m, s and the
    // onset and sharpness of the meniscus pairs; objective = pressure maps
    // under and on the meniscus + force split + 0.1 x node distance). The
    // beam is soft along the arc (30 MPa: fibres slack when the C closes) and
    // stiff in shear (300 MPa). The rigid 'meniscus' values stay the previous
    // ones: the refitted rigid set (K 38.0, G 109, m 2.97, s 1.23, onset 0.27,
    // sharpness 0.65; at limits of its ranges) made the fixed step integrator
    // of the COMAK sweep fail (smith2019 walking, t = 0.394 s) and was not
    // adopted.
    // 2026-12-18: 'meniscus_beam' refitted with the new cartilage values
    // frozen: K, G, m (spreading exponent) fitted in the tibiofemoral
    // compartment tests (tibial cartilage + beam meniscus + femur, total force
    // of the compartment from the FE models, no patella), cost = pressure maps
    // of the cartilage and meniscus surfaces + contact area + 0.1 x rms
    // distance of the meniscus nodes to the FE nodes. The beam properties stay
    // at their defaults (stiffness scales 1): beams fitted to the FE meniscus
    // displacement, or soft in bending, did not improve the contact pressure.
    // The rigid 'meniscus' values below are NOT refitted (no compartment test
    // for a rigid meniscus yet).
    // 2026-12-24: tibia, femur and patella refitted on all 9 subjects and all
    // loaded states of the FE knees (2310 states, every subject the same
    // weight) against the pressure of the surface layer element faces, one
    // cost per contact pair (peak, loaded area, pressure map), the top 1 % of
    // the FE pressure of a state left out (FRPVE-COMAK repository:
    // fit_contact/gpu/fit2.py, candidate t1P_fixK,
    // results/cartilage_contact_values_final_v2.json).
    // One strain stiffening exponent s for the three cartilages; onset and
    // sharpness of the stiffening are fitted per contact pair
    // (getFrpveContactStiffening()). Reduced parameter set: K of the patella
    // (kept), m of the tibia (kept) and the sharpness q of the patellofemoral
    // stiffening (0.5) were fixed, the data do not determine them.
    // AFTER A REFIT, WHEN THESE VALUES CHANGE: also write the new values into
    // the example models (the *_SDF*.osim models of
    // Bindings/Java/Matlab/examples/JAM/models; tools/update_models.py of the
    // FRPVE-COMAK repository does it) and into CHANGELOG_JAM.md. This table is
    // the reference: the models ship with the same numbers; a value in a
    // model or in a tool setup file replaces the one of this table for that
    // run only.
    if (tissue == "tibia")         { K = 13.213e6; G = 1770.5e6; }
    else if (tissue == "femur")    { K = 11.576e6; G = 5649.2e6; }
    else if (tissue == "patella")  { K = 14.25e6; G = 32041e6; }
    else if (tissue == "meniscus") { K = 18.2e6;  G = 312.5e6; }
    else if (tissue == "meniscus_beam") { K = 39.94e6; G = 387.26e6; }
    else { return false; }
    return true;
}

std::string Esrafilian2027ContactMesh::getFrpveTissue() const
{
    if (!getProperty_frpve_tissue().empty()) {
        return get_frpve_tissue() == "custom" ? "" : get_frpve_tissue();
    }
    std::string n = getName();
    for (auto& ch : n) { ch = (char)std::tolower(ch); }
    if (n.find("bone") != std::string::npos) return "";
    for (const char* t : {"meniscus", "tibia", "femur", "patella"}) {
        if (n.find(t) != std::string::npos) return t;
    }
    return "";
}

double Esrafilian2027ContactMesh::getFrpveTissueExponent(
    const std::string& tissue)
{
    // FRPVE_TISSUE_TABLE, spreading exponent m (see getFrpveTissueValues();
    // update both together after a refit).
    if (tissue == "tibia")         return 2.9814;
    if (tissue == "femur")         return 0.84054;
    if (tissue == "patella")       return 3.2572;
    if (tissue == "meniscus")      return 0.36;
    if (tissue == "meniscus_beam") return 0.62;
    return 0.0;
}

double Esrafilian2027ContactMesh::getFrpveSpreadingExponent() const
{
    if (!getProperty_frpve_spreading_exponent().empty()) {
        return get_frpve_spreading_exponent();
    }
    return getFrpveTissueExponent(getFrpveTissue());
}

double Esrafilian2027ContactMesh::getFrpveStiffeningExponent() const
{
    if (!getProperty_frpve_stiffening_exponent().empty()) {
        return get_frpve_stiffening_exponent();
    }
    return getFrpveTissueStiffeningExponent(getFrpveTissue());
}

double Esrafilian2027ContactMesh::getFrpveTissueStiffeningExponent(
    const std::string& tissue)
{
    // FRPVE_TISSUE_TABLE, strain stiffening exponent s (see
    // getFrpveTissueValues(); update all three tables together after a
    // refit).
    if (tissue == "tibia")         return 1.4952;
    if (tissue == "femur")         return 1.4952;
    if (tissue == "patella")       return 1.4952;
    if (tissue == "meniscus")      return 0.0;
    if (tissue == "meniscus_beam") return 1.40;
    return 0.0;
}

void Esrafilian2027ContactMesh::getFrpveContactStiffening(
    const std::string& tissue_a, const std::string& tissue_b,
    double& onset, double& sharpness)
{
    // FRPVE_TISSUE_TABLE, onset e0 and sharpness q of the strain stiffening
    // per contact pair (fitted together with K, G, m, s of the two tissues; the meniscus pairs: rigid meniscus "meniscus", deformable beam meniscus "meniscus_beam" (the contact passes that name when a beam deforms the mesh):
    // see getFrpveTissueValues(); update them together after a refit). Any
    // other pair (a meniscus, a bone, an unknown tissue): 0.1 and 1, the
    // form (1 + e / 0.1)^s.
    const auto isPair = [&](const char* a, const char* b) {
        return (tissue_a == a && tissue_b == b) ||
               (tissue_a == b && tissue_b == a);
    };
    if (isPair("tibia", "femur"))        { onset = 0.14098; sharpness = 0.62844; }
    else if (isPair("patella", "femur")) { onset = 0.041587; sharpness = 0.5; }
    else if (tissue_a == "meniscus_beam" || tissue_b == "meniscus_beam") { onset = 0.16; sharpness = 0.86; }
    else                                 { onset = 0.1; sharpness = 1.0; }
}

double Esrafilian2027ContactMesh::getFrpveEntryDepth() const
{
    return getFrpveTissueEntryDepth(getFrpveTissue());
}

double Esrafilian2027ContactMesh::getFrpveTissueEntryDepth(
    const std::string& tissue)
{
    // FRPVE_TISSUE_TABLE, entry depth of the contact with this casting tissue
    // [m] (see getFrpveTissueValues(); refit it together with K, G, m, s: the
    // pressure of the thin edge of the contact depends on it).
    if (tissue == "tibia") return 2.5e-4;
    return 2.0e-5;
}

bool Esrafilian2027ContactMesh::getFluidPressureCoefficients(
    const std::string& tissue, const std::string& partner_tissue, bool medial,
    double& a, double& b)
{
    // u = a * p + b * <p> per contact (see the header). 2026-12-22: fitted to
    // 71 FE cases (9 subjects, walking and squats, t >= 0.2 s, surface layer,
    // every facet, no pressure threshold), one common radius of 2 mm; the
    // medial and the lateral tibia share one set. Leave-one-subject-out R2:
    // tibia 0.98 (medial) and 0.97 (lateral), patella 0.95, femur 0.93.
    // The femur needs the meniscus contact (MF) besides the cartilage (TF).
    // 2026-12-22, second pass: the TIBIA / FEMUR (cartilage on cartilage) and
    // the PATELLA / FEMUR coefficients are refitted on the pressure of this
    // contact law itself (force-matched to the FE force, 71 cases, FE contact
    // pressure above 20 MPa left out, same radius 2 mm), because that is what
    // the function receives; the first fit used the FE contact pressure, which
    // is spikier, and gave too much weight to the neighbour average.
    // Leave-one-subject-out R2 on the pressure of this contact law: tibia
    // 0.893 -> 0.899, patella 0.645 -> 0.678. The meniscus and femur sets
    // stay as fitted on the FE pressure (the contact law has no deformable
    // meniscus pressure or femur pressure to refit them on).
    // 2026-12-23: the femur with the tibia and the patella as partner is
    // refitted on the femoral pressure of the final force transfer (R2 0.84,
    // 0.84, 0.64 for the medial tibia, the lateral tibia and the patella as
    // partner): the femoral condyle of the compartment has the set of its
    // tibial compartment (medial, lateral); the patella set has a negative b.
    // 2026-12-24: the cartilage on cartilage sets (tibia / femur, patella /
    // femur, femur / tibia medial and lateral, femur / patella) refitted with
    // <p> over 3 mm (FLUID_PRESSURE_RADIUS) on the pressure of this contact
    // law with the cartilage contact values of 2026-12-24 (71 FE cases,
    // 9 subjects; FRPVE-COMAK results/surrogate_constants_final.json),
    // a and b >= 0. Leave-one-subject-out, mean R2 of the subjects and
    // prediction / FE of the highest 1 %: tibia 0.83 and 0.94 (medial), 0.91
    // and 0.90 (lateral); patella 0.70 and 0.91; femur 0.93 and 0.88 (medial
    // tibia as partner), 0.92 and 0.88 (lateral tibia), 0.88 and 0.98
    // (patella). The two sets with a meniscus as partner are NOT refitted:
    // they were fitted with <p> over 2 mm and are applied with 3 mm now.
    if (tissue == "tibia") {
        if (partner_tissue == "femur") {
            a = 0.5524296225970625; b = 0.5263196508770784; return true;
        }
        if (partner_tissue == "meniscus") { a = 0.504; b = 0.619; return true; }
    }
    else if (tissue == "femur") {
        if (partner_tissue == "tibia") {
            if (medial) { a = 0.8212997701744272; b = 0.33122188405957315; }
            else        { a = 0.5417130017733456; b = 0.6043683687119105; }
            return true;
        }
        if (partner_tissue == "meniscus") { a = 0.155; b = 0.824; return true; }
        if (partner_tissue == "patella")  {
            a = 0.45417098085887025; b = 0.48948151981347937; return true;
        }
    }
    else if (tissue == "patella") {
        if (partner_tissue == "femur") {
            a = 0.7368526568090931; b = 0.6769516863092598; return true;
        }
    }
    return false;
}

namespace {
// Solves (A + HESSIAN_REGULARISATION I) q = rhs for the symmetric 6 x 6 matrix
// A (lower triangle used) and the right hand side in A[.][6], by a Cholesky
// factorisation; false when the matrix is not positive definite.
bool solveNormalEquations(const double (&A)[6][7], double (&q)[6]) {
    double L[6][6] = {}, z[6];
    for (int r = 0; r < 6; ++r) {
        for (int s = 0; s <= r; ++s) {
            double sum = A[r][s] + (r == s ? HESSIAN_REGULARISATION : 0.0);
            for (int m = 0; m < s; ++m) { sum -= L[r][m] * L[s][m]; }
            if (r == s) {
                if (!(sum > 0.0)) { return false; }
                L[r][r] = std::sqrt(sum);
            } else { L[r][s] = sum / L[s][s]; }
        }
    }
    for (int r = 0; r < 6; ++r) {
        double sum = A[r][6];
        for (int m = 0; m < r; ++m) { sum -= L[r][m] * z[m]; }
        z[r] = sum / L[r][r];
    }
    for (int r = 5; r >= 0; --r) {
        double sum = z[r];
        for (int m = r + 1; m < 6; ++m) { sum -= L[m][r] * q[m]; }
        q[r] = sum / L[r][r];
    }
    return true;
}

// Uniform grid of the triangle centers: cells of the size of the largest radius
// of a neighbour search, so that a triangle only looks at the 27 cells around
// its center.
const double GRID_CELL = Esrafilian2027ContactMesh::HESSIAN_RADIUS;
long long gridCell(double x) { return (long long)std::floor(x / GRID_CELL); }
long long gridKey(long long x, long long y, long long z) {
    const long long o = 1LL << 20;
    return ((x + o) << 42) | ((y + o) << 21) | (z + o);
}
}

// visit(j, squared distance) for the triangles whose centers are within
// radius (at most HESSIAN_RADIUS, the size of a grid cell) of the point
template <class Visitor>
void Esrafilian2027ContactMesh::forEachNear(const SimTK::Vec3& point,
    double radius, Visitor&& visit) const
{
    const double r = std::min(radius, HESSIAN_RADIUS);
    const long long cx = gridCell(point[0]), cy = gridCell(point[1]),
        cz = gridCell(point[2]);
    for (long long dx = -1; dx <= 1; ++dx)
    for (long long dy = -1; dy <= 1; ++dy)
    for (long long dz = -1; dz <= 1; ++dz) {
        auto it = _surface_grid.find(gridKey(cx + dx, cy + dy, cz + dz));
        if (it == _surface_grid.end()) { continue; }
        for (int j : it->second) {
            const double d2 = (_tri_center(j) - point).normSqr();
            if (d2 <= r * r) { visit(j, d2); }
        }
    }
}

int Esrafilian2027ContactMesh::findNearestTriangle(const SimTK::Vec3& point,
    double max_distance) const
{
    int best = -1;
    double best_d2 = SimTK::square(std::min(max_distance, HESSIAN_RADIUS));
    forEachNear(point, max_distance, [&](int j, double d2) {
        if (d2 <= best_d2) { best_d2 = d2; best = j; }
    });
    return best;
}

SimTK::Vector Esrafilian2027ContactMesh::calcFluidPressure(
    const std::string& partner_tissue, const SimTK::Vector& pressure) const
{
    const int n = pressure.size();
    SimTK::Vector u(n, 0.0);
    double a[2], b[2];      // lateral, medial
    for (int s = 0; s < 2; ++s) {
        if (!getFluidPressureCoefficients(getFrpveTissue(), partner_tissue,
                s == 1, a[s], b[s]) || n != (int)_tri_medial.size()) {
            return u;
        }
    }
    SimTK::Vector mean(n, 0.0);
    addDiskAverage(1.0, pressure, mean);
    for (int i = 0; i < n; ++i) {
        const int s = _tri_medial[i];
        u[i] = a[s] * pressure[i] + b[s] * mean[i];
    }
    return u;
}

void Esrafilian2027ContactMesh::buildSurfaceGrid()
{
    _surface_grid.clear();
    for (int i = 0; i < _mesh.getNumFaces(); ++i) {
        const SimTK::Vec3& c = _tri_center(i);
        _surface_grid[gridKey(gridCell(c[0]), gridCell(c[1]),
            gridCell(c[2]))].push_back(i);
    }
}

void Esrafilian2027ContactMesh::buildDiskAverage(double radius)
{
    const int n = _mesh.getNumFaces();

    // The triangles within the radius of each triangle j (itself included).
    // The relation is symmetric, so the same lists give the triangles i that
    // j contributes to; the weight of j in the mean of i is area_j / (area of
    // the disk of i), stored with the list of j (see addDiskAverage).
    _disk_start.assign(n + 1, 0);
    _disk_tri.clear();
    std::vector<double> disk_area(n, 0.0);
    for (int i = 0; i < n; ++i) {
        const SimTK::Vec3& c = _tri_center(i);
        double& area = disk_area[i];
        forEachNear(c, radius, [&](int j, double) {
            _disk_tri.push_back(j);
            area += _tri_area[j];
        });
        _disk_start[i + 1] = (int)_disk_tri.size();
    }

    _disk_weight.resize(_disk_tri.size());
    for (int j = 0; j < n; ++j) {
        for (int k = _disk_start[j]; k < _disk_start[j + 1]; ++k) {
            const int i = _disk_tri[k];
            _disk_weight[k] = (disk_area[i] > 0) ?
                _tri_area[j] / disk_area[i] : 1.0;
        }
    }
}

void Esrafilian2027ContactMesh::addDiskAverage(double b,
    const SimTK::Vector& p, SimTK::Vector& u) const
{
    // scatter from the triangles with pressure only (the contact is a small
    // part of the mesh)
    const int n = (int)_disk_start.size() - 1;
    for (int j = 0; j < n; ++j) {
        if (p[j] == 0.0) { continue; }
        const double bp = b * p[j];
        for (int k = _disk_start[j]; k < _disk_start[j + 1]; ++k) {
            u[_disk_tri[k]] += bp * _disk_weight[k];
        }
    }
}

bool Esrafilian2027ContactMesh::getSurfaceLayerConstants(
    const std::string& tissue, const std::string& partner_tissue, bool medial,
    SurfaceLayerConstants& k)
{
    // Constants of the surface layer surrogate (FRPVE-COMAK repository,
    // results/surrogate_constants_final.json, 2026-12-24), fitted to the FE
    // surface layer of 9 subjects (71 cases) on the pressure of this contact
    // law with the cartilage contact values of 2026-12-24: pressure smoothed
    // over 3 mm (FLUID_PRESSURE_RADIUS), Hessian window 4.5 mm
    // (HESSIAN_RADIUS). Order of the constants: see the struct. The tibia and
    // the patella need the femoral cartilage as partner. The shear strain of
    // the pdc form is (c p^m d^n + c2 (h^2 lap)^rr) (r/h)^s.
    // Leave-one-subject-out accuracy, mean R2 of the subjects and prediction
    // / FE of the highest 1 %:
    //                 max principal stress  fibril strain  max shear strain
    //   tibia medial      0.75   0.91        0.75   0.95     0.62   0.84
    //   tibia lateral     0.62   0.74        0.65   0.83     0.65   0.86
    //   patella           0.56   0.61        0.50   0.67     0.34   0.46
    //   femur             0.63   0.67        0.64   0.77     0.62   0.76
    // The peaks of the lateral tibia, the patella and the femur are
    // underpredicted.
    static const SurfaceLayerConstants tibia_med = {
        0.22, 94.3,
        {0.018969902431391846, 0.0044511943003915765, 1.1864344198357752,
            0.42190573089407596},
        {0.01437541152696993, 0.005715556855082406, 1.9999999999999998,
            0.5027973064828049},
        true,
        {0.12955592926253073, 0.37208941515013955, 0.10833790155908966,
            0.010315091324606285, 0.9655354643474079, -0.17413299032927176}};
    static const SurfaceLayerConstants tibia_lat = {
        0.22, 94.3,
        {0.013651613134528692, 3.743103704829796e-18, -0.28668686702058277,
            0.6442548304089157},
        {0.01312051439260208, 0.00014843933077311107, 0.10691469364357593,
            0.6354504202503812},
        true,
        {0.23448091610213503, 0.3613068065454939, 0.29252775009922516,
            7.944126346065169e-05, 1.9999948729818506, -0.32478261197269526}};
    // The patella has a negative gamma, as e1 of the lateral tibia and of the
    // femur (empirical, not physical: it fits clearly better), and the
    // lowest accuracy (stiff tissue).
    static const SurfaceLayerConstants patella = {
        3.65, 2350.0,
        {0.0047056306682293795, 5.0472725393524556e-17, -0.4277077071408247,
            0.48298882368591894},
        {0.002607450176798645, 6.704766526940292e-05, -0.677310050281681,
            0.693193135424587},
        true,
        {0.026150712486093557, 0.4900056053285397, -0.04622884479872004,
            2.7894493982062294e-15, 0.1660313120884283, 0.014090922840184001}};
    // femur: fitted on the femoral pressure that target_pressure_method
    // 'force_transfer' produces in this code (ray along the casting normal, 4
    // sub-triangles, no smoothing), one set for the tibia and the patella
    // partner.
    static const SurfaceLayerConstants femur = {
        1.46, 189.2,
        {0.010837452818037599, 0.0006162911915909597, -0.17391670472102794,
            0.4936789098127093},
        {0.007964836503135337, 0.001457688316478699, 1.111919856836612,
            0.5574085414229624},
        true,
        {0.08126470590934393, 0.3520808374693209, 0.01014245853649382,
            0.009032954758727913, 0.5313670948910026, -0.12283511872537398}};

    if (tissue == "tibia" && partner_tissue == "femur") {
        k = medial ? tibia_med : tibia_lat; return true;
    }
    if (tissue == "patella" && partner_tissue == "femur") {
        k = patella; return true;
    }
    if (tissue == "femur" &&
        (partner_tissue == "tibia" || partner_tissue == "patella")) {
        k = femur; return true;
    }
    return false;
}

void Esrafilian2027ContactMesh::computeFibrilAxes()
{
    /* Medial or lateral compartment of each triangle (tibia constants) and the
    collagen fibril axis of each triangle. The axis is read from the file of
    the property fibril_axes_file, or follows the rule of the BioSims finite
    element models for the surface layer (depth fraction < 0.12): the unit
    in-plane part of (reference point - triangle center). The mesh is in the
    knee frame (x anterior, y proximal, z lateral, as in computeRegions):
      tibia    reference point (mean x of the compartment, y, 0): the fibrils
               of both compartments run towards the mid-line (z = 0);
      patella  fixed direction y (proximal);
      femur    reference point = origin of the frame (joint center).
    The sign of the axis does not matter (the fibrils are symmetric).
    Replace this function for another source of the axis. */
    const int n = _mesh.getNumFaces();
    _tri_fibril_axis.resize(n);
    if (!getProperty_fibril_axes_file().empty()) {
        std::ifstream file(get_fibril_axes_file());
        OPENSIM_THROW_IF_FRMOBJ(!file.is_open(), Exception,
            "Could not open fibril_axes_file '" + get_fibril_axes_file() + "'.");
        for (int i = 0; i < n; ++i) {
            SimTK::Vec3 v;
            OPENSIM_THROW_IF_FRMOBJ(!(file >> v[0] >> v[1] >> v[2]), Exception,
                "fibril_axes_file '" + get_fibril_axes_file() +
                "' has fewer lines than the mesh has triangles.");
            OPENSIM_THROW_IF_FRMOBJ(!(v.norm() > 0.0), Exception,
                "fibril_axes_file '" + get_fibril_axes_file() +
                "': the axis of triangle " + std::to_string(i) +
                " is zero or not a number.");
            _tri_fibril_axis(i) = v / v.norm();
        }
        return;
    }
    const std::string tissue = getFrpveTissue();
    double mean_x[2] = {0.0, 0.0};          // lateral, medial
    int count[2] = {0, 0};
    for (int i = 0; i < n; ++i) {
        mean_x[_tri_medial[i]] += _tri_center(i)[0];
        count[_tri_medial[i]]++;
    }
    for (int s = 0; s < 2; ++s) { if (count[s]) { mean_x[s] /= count[s]; } }

    for (int i = 0; i < n; ++i) {
        const SimTK::Vec3& c = _tri_center(i);
        SimTK::Vec3 dir(0.0);
        if (tissue == "tibia") {
            dir = SimTK::Vec3(mean_x[_tri_medial[i]] - c[0], 0.0, -c[2]);
        } else if (tissue == "patella") {
            dir = SimTK::Vec3(0.0, 1.0, 0.0);
        } else if (tissue == "femur") {
            dir = -c;
        }
        const SimTK::Vec3 nor = _tri_normal(i);
        dir -= SimTK::dot(dir, nor) * nor;
        if (dir.norm() < 1e-9) {        // no direction: any tangent vector
            dir = SimTK::cross(nor, SimTK::Vec3(0.0, 0.0, 1.0));
            if (dir.norm() < 1e-3) {
                dir = SimTK::cross(nor, SimTK::Vec3(0.0, 1.0, 0.0));
            }
        }
        _tri_fibril_axis(i) = dir / dir.norm();
    }
}

void Esrafilian2027ContactMesh::assignCompartments()
{
    // Medial or lateral compartment of each triangle (the tibia has one set of
    // constants per compartment): by the name of the mesh (_med, _lat), else by
    // the medial / lateral regions
    const int n = _mesh.getNumFaces();
    _tri_medial.assign(n, 0);
    std::string name = getName();
    for (auto& ch : name) { ch = (char)std::tolower(ch); }
    const bool named_medial = name.find("_med") != std::string::npos;
    const bool named_lateral = name.find("_lat") != std::string::npos;
    for (int r = 0; r < (int)_regional_names.size(); ++r) {
        if (_regional_names[r].rfind("medial", 0) != 0) { continue; }
        for (int i : _regional_tri_ind[r]) { _tri_medial[i] = 1; }
    }
    if (named_medial != named_lateral) {
        _tri_medial.assign(n, named_medial ? 1 : 0);
    }
}

Esrafilian2027ContactMesh::SurfaceLayerResponse
Esrafilian2027ContactMesh::calcSurfaceLayerResponse(
    const std::string& partner_tissue, const SimTK::Vector& pressure,
    const SimTK::Vector& proximity) const
{
    const int n = _mesh.getNumFaces();
    SurfaceLayerResponse out;
    out.max_principal_stress.resize(n); out.max_principal_stress = 0.0;
    out.fibril_strain.resize(n);        out.fibril_strain = 0.0;
    out.max_shear_strain.resize(n);     out.max_shear_strain = 0.0;

    const std::string tissue = getFrpveTissue();
    SurfaceLayerConstants medial, lateral;
    if (!getSurfaceLayerConstants(tissue, partner_tissue, true, medial) ||
        !getSurfaceLayerConstants(tissue, partner_tissue, false, lateral) ||
        pressure.size() != n || proximity.size() != n) {
        return out;
    }

    // pressure of the contact and its mean over the disk [MPa]
    SimTK::Vector p(n), ps(n, 0.0);
    for (int i = 0; i < n; ++i) { p[i] = 1e-6 * pressure[i]; }
    addDiskAverage(1.0, p, ps);

    // The triangles that are not loaded and touch a loaded one: the nearest
    // triangle without contact of a loaded triangle is one of them
    int num_loaded = 0;
    for (int i = 0; i < n; ++i) { num_loaded += p[i] > SURFACE_LAYER_LOADED; }
    std::vector<int> rim;
    if (num_loaded > MIN_LOADED_AND_FREE && n - num_loaded > MIN_LOADED_AND_FREE) {
        std::vector<char> in_rim(n, 0);
        for (int i = 0; i < n; ++i) {
            if (!(p[i] > SURFACE_LAYER_LOADED)) { continue; }
            for (int nb : _tri_neighbors[i]) {
                if (!(p[nb] > SURFACE_LAYER_LOADED) && !in_rim[nb]) {
                    in_rim[nb] = 1; rim.push_back(nb);
                }
            }
        }
    }

    const double R = 1e3 * HESSIAN_RADIUS;      // [mm]
    const double inv_2sigma2 = 1.0 / (2.0 * (0.5 * R) * (0.5 * R));
    std::vector<int> near_tris;
    for (int i = 0; i < n; ++i) {
        if (!(ps[i] > SURFACE_LAYER_LOADED)) { continue; }
        const SurfaceLayerConstants& K = _tri_medial[i] ? medial : lateral;
        const SimTK::Vec3& c = _tri_center(i);
        const double h = std::max(1e3 * _tri_thickness[i], MIN_THICKNESS);      // [mm]

        // distance to the nearest triangle without contact [mm]
        double edge = 0.0;
        if (p[i] > SURFACE_LAYER_LOADED && !rim.empty()) {
            double d2 = SimTK::Infinity;
            for (int j : rim) {
                d2 = std::min(d2, (_tri_center(j) - c).normSqr());
            }
            edge = 1e3 * std::sqrt(d2);
        }

        // tangent frame: t1 = n x z (or n x y), t2 = n x t1
        const SimTK::Vec3 nor = _tri_normal(i);
        SimTK::Vec3 t1 = SimTK::cross(nor, SimTK::Vec3(0.0, 0.0, 1.0));
        if (t1.norm() < 1e-3) { t1 = SimTK::cross(nor, SimTK::Vec3(0.0, 1.0, 0.0)); }
        t1 /= t1.norm();
        const SimTK::Vec3 t2 = SimTK::cross(nor, t1);

        // Hessian of the pressure: quadratic fit z = c0 + c1 x + c2 y +
        // cxx x^2 + cxy x y + cyy y^2 over the triangles within R, weights
        // exp(-(x^2 + y^2) / (2 (R/2)^2)), coordinates in mm
        near_tris.clear();
        forEachNear(c, HESSIAN_RADIUS,
            [&](int j, double) { near_tris.push_back(j); });
        double hxx = 0.0, hxy = 0.0, hyy = 0.0;
        if ((int)near_tris.size() >= MIN_HESSIAN_NEIGHBOURS) {
            double A[6][7] = {};    // normal matrix | right hand side
            for (int j : near_tris) {
                const SimTK::Vec3 d = 1e3 * (_tri_center(j) - c);
                const double x = SimTK::dot(d, t1), y = SimTK::dot(d, t2);
                const double w = std::exp(-(x * x + y * y) * inv_2sigma2);
                const double a[6] = {1.0, x, y, x * x, x * y, y * y};
                for (int r = 0; r < 6; ++r) {
                    for (int s = 0; s <= r; ++s) { A[r][s] += w * a[r] * a[s]; }
                    A[r][6] += w * a[r] * p[j];
                }
            }
            double q[6];
            if (solveNormalEquations(A, q)) {
                hxx = 2.0 * q[3]; hxy = q[4]; hyy = 2.0 * q[5];
            }
        }

        // strain of the tensor model, fibril strain = v.E.v (tension only)
        const SimTK::Vec3& v = _tri_fibril_axis(i);
        const double v1 = SimTK::dot(v, t1), v2 = SimTK::dot(v, t2),
            vn = SimTK::dot(v, nor);
        auto fibrilStrain = [&](const double (&q)[4]) {
            const double drive = q[0] * std::pow(std::max(ps[i], PRESSURE_FLOOR), q[3]);
            const double e11 = drive - q[1] * h * h * hxx;
            const double e22 = drive - q[1] * h * h * hyy;
            const double e12 = -q[1] * h * h * hxy;
            const double enn = -q[2] * (e11 + e22);
            return std::max(e11 * v1 * v1 + e22 * v2 * v2 +
                2.0 * e12 * v1 * v2 + enn * vn * vn, 0.0);
        };
        const double eps1 = fibrilStrain(K.e1);
        // outputs: stress in Pa, strains in percent (inside the surrogate:
        // MPa and fractions)
        out.max_principal_stress[i] = 1e6 * FIBRIL_STRESS_SCALE *
            (K.fibril_a * eps1 + K.fibril_b * eps1 * eps1);
        out.fibril_strain[i] = 100.0 * fibrilStrain(K.fib);

        // max shear strain
        const double* s = K.shear;
        const double edge_h = (edge + EDGE_OFFSET) / h;
        double shear;
        if (K.shear_pdc) {
            const double d = std::max(proximity[i] / (1e-3 * h), MIN_OVERLAP_RATIO);
            const double lap = std::max(-(hxx + hyy), 0.0);
            shear = (s[0] * std::pow(ps[i], s[1]) * std::pow(d, s[2]) +
                s[3] * std::pow(h * h * lap + LAPLACIAN_FLOOR, s[4])) *
                std::pow(edge_h, s[5]);
        } else {
            shear = s[0] * std::pow(ps[i], s[1]) * std::pow(edge_h, s[2]);
        }
        out.max_shear_strain[i] = 100.0 * std::max(shear, 0.0);
    }
    return out;
}

double Esrafilian2027ContactMesh::getFrpveModulus() const
{
    if (!getProperty_frpve_modulus().empty()) { return get_frpve_modulus(); }
    double K, G;
    if (getFrpveTissueValues(getFrpveTissue(), K, G)) { return K; }
    return 150.0e6;
}

double Esrafilian2027ContactMesh::getFrpveShearModulus() const
{
    if (!getProperty_frpve_shear_modulus().empty()) {
        return get_frpve_shear_modulus();
    }
    double K, G;
    if (getFrpveTissueValues(getFrpveTissue(), K, G)) { return G; }
    return 20.0e6;
}

void Esrafilian2027ContactMesh::extendFinalizeFromProperties() {
    Super::extendFinalizeFromProperties();
    {
        double K, G;
        OPENSIM_THROW_IF_FRMOBJ(!getProperty_frpve_tissue().empty() &&
            get_frpve_tissue() != "custom" &&
            !getFrpveTissueValues(get_frpve_tissue(), K, G),
            InvalidPropertyValue, getProperty_frpve_tissue().getName(),
            "frpve_tissue must be 'tibia', 'femur', 'patella', 'meniscus' or "
            "'custom', but it is '" + get_frpve_tissue() + "'.");
    }

    if (!_mesh_is_cached) { initializeMesh(); }

    // Create Decorative Mesh
    if (!isObjectUpToDateWithProperties()) {
        // (also when a property of the triangle thickness or material was
        // changed after the mesh was loaded)
        if (get_mesh_file() != _cached_mesh_file ||
            meshDataKey() != _cached_mesh_data_key) { initializeMesh(); }
        //_decorative_mesh.reset(
        //  new SimTK::DecorativeMeshFile(_full_mesh_file_path.c_str()));
        _decorative_mesh.reset(new SimTK::DecorativeMesh(getPolygonalMesh()));
        _decorative_mesh->setScaleFactors(get_scale_factors());
    }
}

void Esrafilian2027ContactMesh::extendAddToSystem(
        SimTK::MultibodySystem& system) const {
    Super::extendAddToSystem(system);

    // Checked here and not in extendFinalizeFromProperties(): a component that
    // throws there cannot be added to a model with Model::addModelComponent()
    // The elastic foundation stiffness (1-v)E/((1+v)(1-2v)) and the pressure
    // depth relationship are not defined for these values
    OPENSIM_THROW_IF_FRMOBJ(!(get_elastic_modulus() > 0.0),
        InvalidPropertyValue, getProperty_elastic_modulus().getName(),
        "elastic_modulus must be greater than 0.");
    OPENSIM_THROW_IF_FRMOBJ(!(get_poissons_ratio() >= 0.0 &&
        get_poissons_ratio() < 0.5), InvalidPropertyValue,
        getProperty_poissons_ratio().getName(),
        "poissons_ratio must be at least 0 and less than 0.5.");
    OPENSIM_THROW_IF_FRMOBJ(!(get_thickness() > 0.0), InvalidPropertyValue,
        getProperty_thickness().getName(), "thickness must be greater than 0.");
}

void Esrafilian2027ContactMesh::extendConnectToModel(Model& model) {
    Super::extendConnectToModel(model);

    // Add in a local frame for the mesh reprsenting the resulting translation
    //  and orientation from this component's parent frame

    PhysicalOffsetFrame* mesh_frame =
            new PhysicalOffsetFrame(getFrame(), SimTK::Transform());

    mesh_frame->setName("mesh_frame");
    mesh_frame->set_translation(get_location());
    mesh_frame->set_orientation(get_orientation());

    adoptSubcomponent(mesh_frame);
    setNextSubcomponentInSystem(*mesh_frame);
}

std::string Esrafilian2027ContactMesh::findMeshFile(const std::string& file) {
    /*This is a modified version of the code found in Geometry.cpp
    Mesh::extendFinalizeFromProperties to find geometry files in
    the same directory as the modelDir, modelDir/Geometry, or
    the installDir: OPENSIM_HOME/Geometry

    It plays some games to figure out the modelDir, because the
    Esrafilian2027ContactMesh can't call getModel() at this stage
    */

    // File is a .vtp, .stl, or .obj; attempt to find it.
    const Component* rootModel = nullptr;
    if (!hasOwner()) {
        log_warn(
                "Esrafilian2027ContactMesh {} not connected to a model.", getName());

        return file; // Orphan Mesh not part of a model
    }
    const Component* owner = &getOwner();
    while (owner != nullptr) {
        if (dynamic_cast<const Model*>(owner) != nullptr) {
            rootModel = owner;
            break;
        }
        if (owner->hasOwner())
            owner = &(owner->getOwner()); // traverse up Component tree
        else
            break; // can't traverse up.
    }

    if (rootModel == nullptr) {
        log_warn("Esrafilian2027ContactMesh {} not connected to a model", getName());

        return file; // Orphan Mesh not descendant of a model
    }

    // Current interface to Visualizer calls generateDecorations on every
    // frame. On first time through, load file and create DecorativeMeshFile
    // and cache it so we don't load files from disk during live rendering.
    // const std::string& file = get_mesh_file();
    if (file.empty() || file.compare(PropertyStr::getDefaultStr()) == 0) {
        log_error("No mesh_file property defined in Esrafilian2027ContactMesh: "
                  "{}",
                getName());
        OPENSIM_THROW_FRMOBJ(InvalidPropertyValue,
                getProperty_mesh_file().getName(),
                "The mesh file could not be used (see the error above).");
        // return;  // Return immediately if no file has been specified.
    }

    bool isAbsolutePath;
    std::string directory, fileName, extension;
    SimTK::Pathname::deconstructPathname(
            file, isAbsolutePath, directory, fileName, extension);
    const std::string lowerExtension = SimTK::String::toLower(extension);
    if (lowerExtension != ".vtp" && lowerExtension != ".obj" &&
            lowerExtension != ".stl") {
        log_error("Esrafilian2027ContactMesh file type error: '{}'; "
                  "only .vtp, .stl, and .obj files currently supported.",
                file);
        OPENSIM_THROW_FRMOBJ(InvalidPropertyValue,
                getProperty_mesh_file().getName(),
                "The mesh file could not be used (see the error above).");
        // return;
    }

    SimTK::Array_<std::string> attempts;
    const Model& model = dynamic_cast<const Model&>(*rootModel);
    bool foundIt = ModelVisualizer::findGeometryFile(
            model, file, isAbsolutePath, attempts);

    if (!foundIt) {

        log_error("Couldn't find file '{}'.", file);

        log_error("The following locations were tried:");
        for (unsigned i = 0; i < attempts.size(); ++i) log_error(attempts[i]);

        if (!isAbsolutePath &&
                !SimTK::Pathname::environmentVariableExists("OPENSIM_HOME"))
            log_debug("Set environment variable OPENSIM_HOME to search "
                      "$OPENSIM_HOME/Geometry.");
        OPENSIM_THROW_FRMOBJ(InvalidPropertyValue,
                getProperty_mesh_file().getName(),
                "The mesh file could not be used (see the error above).");
        // return;
    }

    try {
        std::ifstream objFile;
        objFile.open(attempts.back().c_str());
        // objFile closes when destructed
        // if the file can be opened but had bad contents e.g. binary vtp
        // it will be handled downstream
    } catch (const std::exception& e) {
        log_warn("Visualizer couldn't open {} because: {}", attempts.back(),
                e.what());
        OPENSIM_THROW_FRMOBJ(InvalidPropertyValue,
                getProperty_mesh_file().getName(),
                "The mesh file could not be used (see the error above).");
        // return;
    }

    return attempts.back();
}

namespace {

enum class MeshBone { Other, Tibia, Femur, Patella, Meniscus };

std::string lowerCopy(std::string s) {
    for (auto& c : s) { c = (char)std::tolower((unsigned char)c); }
    return s;
}

// Bone a mesh belongs to, from a name, frame path or file name.
MeshBone boneFromText(const std::string& text) {
    const std::string t = lowerCopy(text);
    auto has = [&](const char* s) { return t.find(s) != std::string::npos; };
    if (has("menisc")) { return MeshBone::Meniscus; }
    if (has("patell")) { return MeshBone::Patella; }
    if (has("femur") || has("femor")) { return MeshBone::Femur; }
    if (has("tibi")) { return MeshBone::Tibia; }
    return MeshBone::Other;
}

// True if the text has a stand alone left side token ("_l", "-L", "left").
bool hasLeftToken(const std::string& text) {
    std::string token;
    auto isLeft = [](const std::string& s) { return s == "l" || s == "left"; };
    for (char c : lowerCopy(text)) {
        if (std::isalnum((unsigned char)c)) {
            token += c;
        } else {
            if (isLeft(token)) { return true; }
            token.clear();
        }
    }
    return isLeft(token);
}

} // namespace

void Esrafilian2027ContactMesh::computeRegions() {
    /* Divide the triangles into regions used by the regional contact outputs.
    The bone is taken from the mesh name, the frame it is attached to, or the
    mesh file name (in that order), and the mesh is assumed to be expressed in
    the knee frame (x anterior, y proximal, z lateral for a right knee, origin
    at the knee joint center):

    Tibia:    medial/lateral (z), then each compartment in an inner (towards
              the midline) and outer half of its own z range, then in thirds of
              its own x range (anterior, central, posterior): 12 regions.
              Followed by 10 more regions that overlap the first 12, a
              central/anterior/posterior/internal/external division of each
              compartment (see below), so a triangle belongs to two regions.
              The 5 regions of each compartment: an ellipse around the center
              of the compartment (40% of its x and z extent) is "central" and
              the rest is divided by the diagonals of the compartment extent
              into anterior, posterior, internal (towards the midline) and
              external.
    Femur:    medial/lateral (z), then the angle in the sagittal plane about
              the origin, from +y towards posterior: 0-135 posterior,
              135-225 central, 225-360 anterior, then every angle (swept in 5 degree
              bins) is split in an inner (towards the midline) and outer half
              of the z range found at that angle: 12 regions.
    Patella:  medial/lateral (z), then each compartment in thirds of its own
              y range (proximal, central, distal).
    Meniscus: angle in the transverse plane about the center of the meniscus
              (circle fit, close to the center of the related tibial
              compartment), 120 degree slices: central (+-60 degrees about
              the direction away from the midline), anterior and posterior.
    Other:    half spaces of the x, y, z axes.
    */
    const int nTri = _mesh.getNumFaces();
    const double rad2deg = 180.0 / SimTK::Pi;

    std::string frame_path;
    try {
        frame_path = getSocket<PhysicalFrame>("frame").getConnecteePath();
    } catch (const std::exception&) {
        frame_path.clear();
    }
    std::string file_name = _full_mesh_file_path;
    file_name = file_name.substr(file_name.find_last_of("/\\") + 1);

    MeshBone bone = boneFromText(getName());
    if (bone == MeshBone::Other) { bone = boneFromText(frame_path); }
    if (bone == MeshBone::Other) { bone = boneFromText(file_name); }

    // Sign of z on the lateral side (a left knee is the mirror image)
    const bool left = hasLeftToken(getName()) || hasLeftToken(frame_path);
    const double lateral_sign = left ? -1.0 : 1.0;

    auto setRegions = [&](const std::vector<std::string>& names) {
        _regional_names = names;
        _regional_tri_ind.assign(names.size(), std::vector<int>());
        _regional_n_tri.assign(names.size(), 0);
    };
    auto assign = [&](int tri, int region) {
        _regional_tri_ind[region].push_back(tri);
        _regional_n_tri[region]++;
    };

    // Medial/lateral, then (optionally) the inner/outer half of the
    // compartment in z, then thirds of the compartment range along one axis
    auto splitInThirds = [&](int axis, const std::string& high,
                                 const std::string& mid,
                                 const std::string& low, bool halves) {
        const int nPart = halves ? 6 : 3;
        std::vector<std::string> names;
        for (const char* side : {"medial_", "lateral_"}) {
            for (const char* half : (halves ?
                    std::vector<const char*>{"inner_", "outer_"} :
                    std::vector<const char*>{""})) {
                for (const std::string& t : {high, mid, low}) {
                    names.push_back(std::string(side) + half + t);
                }
            }
        }
        setRegions(names);
        double zlo[2] = {SimTK::Infinity, SimTK::Infinity};
        double zhi[2] = {-SimTK::Infinity, -SimTK::Infinity};
        double lo[2] = {SimTK::Infinity, SimTK::Infinity};
        double hi[2] = {-SimTK::Infinity, -SimTK::Infinity};
        std::vector<int> side(nTri);
        for (int i = 0; i < nTri; ++i) {
            side[i] = (_tri_center(i)(2) * lateral_sign > 0.0) ? 1 : 0;
            lo[side[i]] = std::min(lo[side[i]], _tri_center(i)(axis));
            hi[side[i]] = std::max(hi[side[i]], _tri_center(i)(axis));
            const double z = _tri_center(i)(2) * lateral_sign;
            zlo[side[i]] = std::min(zlo[side[i]], z);
            zhi[side[i]] = std::max(zhi[side[i]], z);
        }
        for (int i = 0; i < nTri; ++i) {
            const int c = side[i];
            int third = 1;
            if (hi[c] > lo[c]) {
                third = (int)(3.0 * (_tri_center(i)(axis) - lo[c]) /
                              (hi[c] - lo[c]));
                third = std::min(std::max(third, 0), 2);
            }
            int half = 0;
            if (halves) {
                const double z = _tri_center(i)(2) * lateral_sign;
                const bool towardsMidline = (c == 1) ?
                    (z < 0.5 * (zlo[c] + zhi[c])) :
                    (z > 0.5 * (zlo[c] + zhi[c]));
                half = towardsMidline ? 0 : 1;
            }
            assign(i, c * nPart + half * 3 + (2 - third));
        }
    };

    if (bone == MeshBone::Tibia) {
        splitInThirds(0, "anterior", "central", "posterior", true);

        // Additional overlapping regions: central disc and four sectors
        const char* sector_names[5] = {"central_disc", "anterior_sector",
                "posterior_sector", "internal_sector", "external_sector"};
        const int first = (int)_regional_names.size();
        for (const char* side : {"medial", "lateral"}) {
            for (const char* sector : sector_names) {
                _regional_names.push_back(std::string(side) + "_" + sector);
            }
        }
        _regional_tri_ind.resize(first + 10);
        _regional_n_tri.resize(first + 10, 0);
        double xlo[2] = {SimTK::Infinity, SimTK::Infinity};
        double xhi[2] = {-SimTK::Infinity, -SimTK::Infinity};
        double zlo[2] = {SimTK::Infinity, SimTK::Infinity};
        double zhi[2] = {-SimTK::Infinity, -SimTK::Infinity};
        std::vector<int> side(nTri);
        for (int i = 0; i < nTri; ++i) {
            const double x = _tri_center(i)(0);
            const double z = _tri_center(i)(2) * lateral_sign;
            side[i] = (z > 0.0) ? 1 : 0;
            xlo[side[i]] = std::min(xlo[side[i]], x);
            xhi[side[i]] = std::max(xhi[side[i]], x);
            zlo[side[i]] = std::min(zlo[side[i]], z);
            zhi[side[i]] = std::max(zhi[side[i]], z);
        }
        for (int i = 0; i < nTri; ++i) {
            const int c = side[i];
            const double hx = 0.5 * (xhi[c] - xlo[c]);
            const double hz = 0.5 * (zhi[c] - zlo[c]);
            if (hx <= 0.0 || hz <= 0.0) { continue; }
            const double u = (_tri_center(i)(0) - 0.5 * (xlo[c] + xhi[c])) / hx;
            double v = (_tri_center(i)(2) * lateral_sign -
                        0.5 * (zlo[c] + zhi[c])) / hz;
            // positive towards the midline
            const double towards = (c == 1) ? -v : v;
            int sector;
            if (std::sqrt(u * u + v * v) < 0.4) {
                sector = 0;
            } else if (std::abs(u) >= std::abs(towards)) {
                sector = (u > 0.0) ? 1 : 2;
            } else {
                sector = (towards > 0.0) ? 3 : 4;
            }
            assign(i, first + c * 5 + sector);
        }

    } else if (bone == MeshBone::Patella) {
        splitInThirds(1, "proximal", "central", "distal", false);

    } else if (bone == MeshBone::Femur) {
        setRegions({"medial_inner_anterior", "medial_inner_central",
                "medial_inner_posterior", "medial_outer_anterior",
                "medial_outer_central", "medial_outer_posterior",
                "lateral_inner_anterior", "lateral_inner_central",
                "lateral_inner_posterior", "lateral_outer_anterior",
                "lateral_outer_central", "lateral_outer_posterior"});
        // Inner/outer halves: sweep the angle in 5 degree bins and, in every
        // bin of each compartment, split the z range of that bin in half
        const int nBins = 72;
        std::vector<int> bin(nTri);
        std::vector<double> zlo(2 * nBins, SimTK::Infinity);
        std::vector<double> zhi(2 * nBins, -SimTK::Infinity);
        for (int i = 0; i < nTri; ++i) {
            const double z = _tri_center(i)(2) * lateral_sign;
            // angle from +y (proximal) towards -x (posterior)
            double theta =
                    std::atan2(-_tri_center(i)(0), _tri_center(i)(1)) * rad2deg;
            if (theta < 0.0) { theta += 360.0; }
            const int b = std::min((int)(theta / (360.0 / nBins)), nBins - 1);
            bin[i] = ((z > 0.0) ? nBins : 0) + b;
            zlo[bin[i]] = std::min(zlo[bin[i]], z);
            zhi[bin[i]] = std::max(zhi[bin[i]], z);
        }
        for (int i = 0; i < nTri; ++i) {
            const int k = bin[i];
            const int c = k / nBins;
            const double theta_bin = (k % nBins + 0.5) * (360.0 / nBins);
            const int part = (theta_bin < 135.0) ? 2 : ((theta_bin < 225.0) ? 1 : 0);
            const double z = _tri_center(i)(2) * lateral_sign;
            const double zmid = 0.5 * (zlo[k] + zhi[k]);
            const bool towardsMidline = (c == 1) ? (z < zmid) : (z > zmid);
            assign(i, c * 6 + (towardsMidline ? 0 : 3) + part);
        }

    } else if (bone == MeshBone::Meniscus) {
        setRegions({"anterior", "central", "posterior"});

        // Circle fit (Kasa) of the triangle centers in the x-z plane
        double mx = 0.0, mz = 0.0;
        for (int i = 0; i < nTri; ++i) {
            mx += _tri_center(i)(0);
            mz += _tri_center(i)(2);
        }
        mx /= std::max(nTri, 1);
        mz /= std::max(nTri, 1);
        double suu = 0, svv = 0, suv = 0, suuu = 0, svvv = 0, suvv = 0,
               suuv = 0;
        for (int i = 0; i < nTri; ++i) {
            const double u = _tri_center(i)(0) - mx;
            const double v = _tri_center(i)(2) - mz;
            suu += u * u;
            svv += v * v;
            suv += u * v;
            suuu += u * u * u;
            svvv += v * v * v;
            suvv += u * v * v;
            suuv += u * u * v;
        }
        double cx = mx, cz = mz;
        const double det = suu * svv - suv * suv;
        if (std::abs(det) > 1e-30) {
            const double uc =
                    0.5 * ((suuu + suvv) * svv - (svvv + suuv) * suv) / det;
            const double vc =
                    0.5 * ((svvv + suuv) * suu - (suuu + suvv) * suv) / det;
            cx = mx + uc;
            cz = mz + vc;
        }

        // Outward is the side of z=0 on which the meniscus center is located
        const double outward = (cz >= 0.0) ? 1.0 : -1.0;
        for (int i = 0; i < nTri; ++i) {
            const double anterior = _tri_center(i)(0) - cx;
            const double lateral = outward * (_tri_center(i)(2) - cz);
            const double psi = std::atan2(anterior, lateral) * rad2deg;
            assign(i, (psi > 60.0) ? 0 : ((psi < -60.0) ? 2 : 1));
        }

    } else {
        setRegions({"x_negative", "x_positive", "y_negative", "y_positive",
                "z_negative", "z_positive"});
        for (int i = 0; i < nTri; ++i) {
            for (int j = 0; j < 3; ++j) {
                assign(i, j * 2 + ((_tri_center(i)(j) < 0.0) ? 0 : 1));
            }
        }
    }
}

namespace {
// Second welding pass for a mesh read from an .stl file. The reader of Simbody
// welds with a tolerance comparison as the order of a std::map, which is not a
// strict order, so it can miss a vertex that is already stored and add it
// twice (the edges at that vertex then count as border edges). The copies of
// one vertex in an .stl file are identical numbers, so an exact key is enough.
// A mesh without duplicates is left as it is (same vertex numbering).
void weldDuplicateStlVertices(const std::string& file,
        SimTK::PolygonalMesh& mesh) {
    std::string extension = std::filesystem::path(file).extension().string();
    std::transform(extension.begin(), extension.end(), extension.begin(),
            [](unsigned char c) { return (char)std::tolower(c); });
    if (extension != ".stl" && extension != ".stla") { return; }

    std::map<std::array<double, 3>, int> index_of_location;
    std::vector<int> new_index(mesh.getNumVertices());
    SimTK::PolygonalMesh welded;
    for (int i = 0; i < mesh.getNumVertices(); ++i) {
        const SimTK::Vec3& v = mesh.getVertexPosition(i);
        auto found = index_of_location.emplace(
                std::array<double, 3>{v[0], v[1], v[2]}, -1);
        if (found.second) { found.first->second = welded.addVertex(v); }
        new_index[i] = found.first->second;
    }
    const int nDuplicates = mesh.getNumVertices() - welded.getNumVertices();
    if (nDuplicates == 0) { return; }

    for (int f = 0; f < mesh.getNumFaces(); ++f) {
        SimTK::Array_<int> face;
        for (int k = 0; k < mesh.getNumVerticesForFace(f); ++k) {
            face.push_back(new_index[mesh.getFaceVertex(f, k)]);
        }
        welded.addFace(face);
    }
    mesh = welded;
    log_info("Esrafilian2027ContactMesh: {} duplicate vertices welded in "
             "'{}'.", nDuplicates, file);
}
} // namespace

struct Esrafilian2027ContactMesh::MeshFileData {
    SimTK::PolygonalMesh mesh;      // as read from the file (not scaled)
    std::mutex mutex;
    // the tree of the mesh for each set of scale factors it was built for
    std::map<std::string, std::shared_ptr<OBBTreeNode>> obb;
};

std::shared_ptr<Esrafilian2027ContactMesh::MeshFileData>
Esrafilian2027ContactMesh::getMeshFileData(const std::string& file) {
    static std::mutex registry_mutex;
    static std::map<std::string, std::weak_ptr<MeshFileData>> registry;

    // The key is the content of the file (its size and a hash of its bytes),
    // so a copy of the file in another folder is the same mesh and a file
    // that was changed is read again. The content key of a file that was
    // seen before (same path, time and size) is not computed again.
    static std::map<std::string, std::string> content_key_of_file;
    std::string file_key;
    try {
        const std::filesystem::path path = std::filesystem::absolute(file);
        std::ostringstream text;
        text << path.string() << '|'
             << std::filesystem::last_write_time(path).time_since_epoch().count()
             << '|' << std::filesystem::file_size(path);
        file_key = text.str();
    }
    catch (const std::exception&) {
        return nullptr;     // (loadFile reports what is wrong with the file)
    }

    std::lock_guard<std::mutex> lock(registry_mutex);
    std::string key = content_key_of_file[file_key];
    if (key.empty()) {
        std::ifstream in(file, std::ios::binary);
        if (!in) { content_key_of_file.erase(file_key); return nullptr; }
        std::uint64_t hash = 1469598103934665603ULL;
        unsigned long long size = 0;
        std::vector<char> buffer(1 << 16);
        while (in) {
            in.read(buffer.data(), (std::streamsize)buffer.size());
            const std::streamsize n = in.gcount();
            for (std::streamsize i = 0; i < n; ++i) {
                hash = (hash ^ (unsigned char)buffer[(size_t)i]) *
                        1099511628211ULL;
            }
            size += (unsigned long long)n;
        }
        // (the extension decides how the file is read)
        key = std::to_string(size) + "|" + std::to_string(hash) + "|" +
                std::filesystem::path(file).extension().string();
        content_key_of_file[file_key] = key;
    }
    std::shared_ptr<MeshFileData> data = registry[key].lock();
    if (!data) {
        data = std::make_shared<MeshFileData>();
        data->mesh.loadFile(file);
        weldDuplicateStlVertices(file, data->mesh);
        for (auto it = registry.begin(); it != registry.end();) {
            if (it->second.expired()) { it = registry.erase(it); }
            else { ++it; }
        }
        registry[key] = data;
    }
    // The files used last stay loaded when no mesh uses them any more, so a
    // model that is loaded after another one was deleted finds them.
    static std::deque<std::shared_ptr<MeshFileData>> recent;
    recent.erase(std::remove(recent.begin(), recent.end(), data), recent.end());
    recent.push_back(data);
    if (recent.size() > 16) { recent.pop_front(); }
    return data;
}

void Esrafilian2027ContactMesh::loadSharedMesh(std::shared_ptr<MeshFileData>& data,
        const std::string& file, SimTK::PolygonalMesh& mesh) {
    // (a new handle: a copy of this component shares the old mesh data)
    mesh = SimTK::PolygonalMesh();
    data = getMeshFileData(file);
    if (data) { mesh.copyAssign(data->mesh); }
    else {
        mesh.loadFile(file);
        weldDuplicateStlVertices(file, mesh);
    }
}

void Esrafilian2027ContactMesh::createSharedObbTree(
        const std::shared_ptr<MeshFileData>& data, OBBTreeNode& node,
        const SimTK::PolygonalMesh& mesh) {
    SimTK::Array_<int> allFaces(mesh.getNumFaces());
    for (int i = 0; i < mesh.getNumFaces(); ++i) { allFaces[i] = i; }
    if (!data) {
        createObbTree(node, mesh, allFaces);
        return;
    }
    std::ostringstream key;
    key.precision(17);
    key << get_scale_factors();
    std::lock_guard<std::mutex> lock(data->mutex);
    std::shared_ptr<OBBTreeNode>& tree = data->obb[key.str()];
    if (!tree) {
        tree = std::make_shared<OBBTreeNode>();
        createObbTree(*tree, mesh, allFaces);
    }
    node = *tree;
}

std::string Esrafilian2027ContactMesh::meshDataKey() const {
    std::ostringstream key;
    key.precision(17);
    key << get_use_variable_thickness() << '|' << get_thickness() << '|'
        << get_elastic_modulus() << '|' << get_poissons_ratio() << '|'
        << get_thickness_smoothing_iterations() << '|'
        << get_scale_factors() << '|';
    // (the fibril axes are part of the mesh data, see computeFibrilAxes)
    key << (getProperty_fibril_axes_file().empty() ?
        std::string() : get_fibril_axes_file()) << '|' << getFrpveTissue() << '|';
    if (get_use_variable_thickness()) {
        key << get_mesh_back_file() << '|' << get_min_thickness() << '|'
            << get_max_thickness();
    }
    return key.str();
}

void Esrafilian2027ContactMesh::initializeMesh() {
    _mesh_is_cached = true;
    _cached_mesh_file = get_mesh_file();
    _cached_mesh_data_key = meshDataKey();
    // (new handles: a copy of this component shares the old mesh data)
    _mesh = SimTK::PolygonalMesh();
    _mesh_back = SimTK::PolygonalMesh();
    _mesh_file_data.reset();
    _mesh_back_file_data.reset();

    _obb = OBBTreeNode();
    _back_obb = OBBTreeNode();

    // Load Mesh from file
    if (_init_mesh_from_file) {
        _full_mesh_file_path = findMeshFile(get_mesh_file());
        loadSharedMesh(_mesh_file_data, _full_mesh_file_path, _mesh);

        //_vertex_locations set below
        _num_vertices = _mesh.getNumVertices();
        _num_faces = _mesh.getNumFaces();

        // (a mesh that is loaded again must not keep the old faces)
        _faces.clear();
        for (int f = 0; f < _num_faces; ++f) {
            std::vector<int> face_vertex(3);
            for (int j = 0; j < 3; ++j) {
                face_vertex[j] = _mesh.getFaceVertex(f, j);
            }
            _faces.push_back(face_vertex);
        }

    } else {
        // initialize from tris and vertices passed into constructor
        for (int v = 0; v < _num_vertices; ++v) {
            _mesh.addVertex(_vertex_locations[v]);
        }

        for (int t = 0; t < _num_faces; ++t) {
            SimTK::Array_<int> face(_faces[t]);
            _mesh.addFace(face);
        }
    }
    // Scale Mesh
    SimTK::Real xscale = get_scale_factors()(0);
    SimTK::Real yscale = get_scale_factors()(1);
    SimTK::Real zscale = get_scale_factors()(2);

    SimTK::Rotation scale_rot;
    scale_rot.set(0, 0, xscale);
    scale_rot.set(1, 1, yscale);
    scale_rot.set(2, 2, zscale);
    SimTK::Transform scale_transform(scale_rot, SimTK::Vec3(0.0));
    _mesh.transformMesh(scale_transform);

    // Allocate space
    _tri_center.resize(_mesh.getNumFaces());
    _tri_normal.resize(_mesh.getNumFaces());
    _tri_area.resize(_mesh.getNumFaces());
    _tri_thickness.resize(_mesh.getNumFaces());
    _tri_elastic_modulus.resize(_mesh.getNumFaces());
    _tri_poissons_ratio.resize(_mesh.getNumFaces());

    _vertex_locations.resize(_mesh.getNumVertices());
    _face_vertex_locations.resize(_mesh.getNumFaces(), 3);

    // Compute Mesh Properties
    //========================

    for (int i = 0; i < _mesh.getNumFaces(); ++i) {

        // Get Triangle Vertice Positions
        int v1_i = _mesh.getFaceVertex(i, 0);
        int v2_i = _mesh.getFaceVertex(i, 1);
        int v3_i = _mesh.getFaceVertex(i, 2);

        SimTK::Vec3 v1 = _mesh.getVertexPosition(v1_i);
        SimTK::Vec3 v2 = _mesh.getVertexPosition(v2_i);
        SimTK::Vec3 v3 = _mesh.getVertexPosition(v3_i);

        // Degenerate triangles give zero area and undefined normals
        // (adopted from upstream opensim-jam-org/opensim-core 1f90450c6).
        OPENSIM_THROW_IF_FRMOBJ(v1 == v2 || v2 == v3 || v3 == v1, Exception,
            "Triangle (0-index) " + std::to_string(i) +
            " has overlapping vertices.");

        // Compute Triangle Center
        _tri_center(i) = (v1 + v2 + v3) / 3.0;

        // Compute Triangle Normal
        SimTK::Vec3 e1 = v3 - v1;
        SimTK::Vec3 e2 = v2 - v1;

        SimTK::Vec3 cross = SimTK::cross(e1, e2);

        double mag = cross.norm();

        for (int j = 0; j < 3; ++j) {
            _tri_normal(i).set(j, -cross[j] / mag);
        }

        // Compute Triangle Area
        // Compute length of each side of the triangle
        double s1 = 0;
        double s2 = 0;
        double s3 = 0;

        for (int j = 0; j < 3; j++) {
            s1 += (v2[j] - v1[j]) * (v2[j] - v1[j]);
            s2 += (v3[j] - v2[j]) * (v3[j] - v2[j]);
            s3 += (v1[j] - v3[j]) * (v1[j] - v3[j]);
        }

        s1 = sqrt(s1);
        s2 = sqrt(s2);
        s3 = sqrt(s3);

        // Now employ Heron's formula
        double s = (s1 + s2 + s3) / 2.0;
        _tri_area[i] = sqrt(s * (s - s1) * (s - s2) * (s - s3));
    }

    // Regional triangle indices (needs the triangle centers)
    computeRegions();

    // Vertex Locations
    for (int i = 0; i < _mesh.getNumVertices(); ++i) {
        _vertex_locations(i) = _mesh.getVertexPosition(i);
    }

    // Face Vertex Locations
    for (int i = 0; i < _mesh.getNumFaces(); ++i) {
        for (int j = 0; j < 3; ++j) {
            int v_ind = _mesh.getFaceVertex(i, j);
            _face_vertex_locations(i, j) = _mesh.getVertexPosition(v_ind);
        }
    }

    // Vertex Connectivity
    std::vector<std::vector<int>> ver_tri_ind(_mesh.getNumVertices());
    std::vector<int> ver_nTri(_mesh.getNumVertices());

    for (int i = 0; i < _mesh.getNumFaces(); ++i) {
        for (int j = 0; j < 3; ++j) {
            int ver = _mesh.getFaceVertex(i, j);
            ver_tri_ind[ver].push_back(i);
            ver_nTri[ver]++;
        }
    }

    // Triangle Neighbors
    _tri_neighbors.resize(_mesh.getNumFaces());

    for (int i = 0; i < _mesh.getNumFaces(); ++i) {
        for (int j = 0; j < 3; ++j) {

            int ver = _mesh.getFaceVertex(i, j);

            for (int k = 0; k < ver_nTri[ver]; ++k) {
                int tri = ver_tri_ind[ver][k];

                // triange can't be neighbor with itself
                if (tri == i) { continue; }
                _tri_neighbors[i].insert(tri);
            }
        }
    }

    //Triangle Edge Neighbors (used by the 'frpve' contact formulation)
    _tri_edge_neighbors.assign(_mesh.getNumFaces(), { -1, -1, -1 });
    _tri_edge_coupling.assign(_mesh.getNumFaces(), { 0.0, 0.0, 0.0 });

    for (int i = 0; i < _mesh.getNumFaces(); ++i) {
        for (int j = 0; j < 3; ++j) {
            int va = _mesh.getFaceVertex(i, j);
            int vb = _mesh.getFaceVertex(i, (j + 1) % 3);

            for (int k = 0; k < ver_nTri[va]; ++k) {
                int tri = ver_tri_ind[va][k];
                if (tri == i) continue;

                bool shares_vb = false;
                for (int m = 0; m < 3; ++m) {
                    if (_mesh.getFaceVertex(tri, m) == vb) shares_vb = true;
                }
                if (!shares_vb) continue;

                double edge_length = (_mesh.getVertexPosition(va) -
                    _mesh.getVertexPosition(vb)).norm();
                double center_distance =
                    (_tri_center(i) - _tri_center(tri)).norm();

                _tri_edge_neighbors[i][j] = tri;
                _tri_edge_coupling[i][j] = (center_distance > 0) ?
                    edge_length / center_distance : 0.0;
                break;
            }
        }
    }

    // Disk averages of the surface fluid pressure, tissue response of the
    // surface layer
    buildSurfaceGrid();
    buildDiskAverage(FLUID_PRESSURE_RADIUS);
    assignCompartments();
    computeFibrilAxes();

    // Construct the OBB Tree
    createSharedObbTree(_mesh_file_data, _obb, _mesh);

    // Triangle Material Properties
    if (get_use_variable_thickness()) {
        computeVariableThickness();
    } else {
        _tri_thickness = get_thickness();
    }

    _tri_elastic_modulus = get_elastic_modulus();
    _tri_poissons_ratio = get_poissons_ratio();
}

void Esrafilian2027ContactMesh::computeVariableThickness() {

    // Get Mesh Properties
    double min_thickness = get_min_thickness();
    double max_thickness = get_max_thickness();

    // Load mesh_back_file
    std::string file = findMeshFile(get_mesh_back_file());
    loadSharedMesh(_mesh_back_file_data, file, _mesh_back);

    // Scale _mesh_back
    SimTK::Real xscale = get_scale_factors()(0);
    SimTK::Real yscale = get_scale_factors()(1);
    SimTK::Real zscale = get_scale_factors()(2);

    SimTK::Rotation scale_rot;
    scale_rot.set(0, 0, xscale);
    scale_rot.set(1, 1, yscale);
    scale_rot.set(2, 2, zscale);
    SimTK::Transform scale_transform(scale_rot, SimTK::Vec3(0.0));
    _mesh_back.transformMesh(scale_transform);

    // Create OBB tree for back mesh
    createSharedObbTree(_mesh_back_file_data, _back_obb, _mesh_back);

    // Loop through all triangles in cartilage mesh
    for (int i = 0; i < _mesh.getNumFaces(); ++i) {

        // Use mesh_back OBB tree to find cartilage thickness
        //--------------------------------------------------

        int tri;
        SimTK::Vec3 intersection_point;
        double depth = 0.0;

        if (_back_obb.rayIntersectOBB(_mesh_back, _tri_center(i),
                    -_tri_normal(i), tri, intersection_point, depth)) {

            if (depth < min_thickness) {
                depth = min_thickness;
            } else if (depth > max_thickness) {
                depth = min_thickness;
            }
        } else { // Normal from mesh missed mesh back
            depth = min_thickness;
        }
        _tri_thickness(i) = depth;
    }

    // Smooth the thickness over the neighboring triangles
    const int nTri = _mesh.getNumFaces();
    for (int it = 0; it < get_thickness_smoothing_iterations(); ++it) {
        SimTK::Vector smoothed(nTri);
        for (int i = 0; i < nTri; ++i) {
            double sum = _tri_thickness(i);
            int n = 1;
            for (int nb : _tri_neighbors[i]) {
                sum += _tri_thickness(nb);
                ++n;
            }
            smoothed(i) = sum / n;
        }
        _tri_thickness = smoothed;
    }
}

void Esrafilian2027ContactMesh::generateDecorations(bool fixed,
        const ModelDisplayHints& hints, const SimTK::State& state,
        SimTK::Array_<SimTK::DecorativeGeometry>& geometry) const {
    Super::generateDecorations(fixed, hints, state, geometry);

    // The mesh is rigid in the frame of its body, so it is fixed geometry (as the
    // Geometry of a body): the OpenSim GUI then redraws it when its Appearance
    // (color, opacity, representation) is changed. As dynamic geometry the GUI
    // made it once and only moved it afterwards.
    if (!fixed) { return; }

    if (!get_Appearance().get_visible()) return;
    if (!hints.get_show_contact_geometry()) return;

    if (_decorative_mesh.get() != nullptr) {
        try {
            // Force the loading of the mesh to see if it has bad contents
            // (e.g., binary vtp).
            // We do not want to do this in extendFinalizeFromProperties b/c
            // it's expensive to repeatedly load meshes.
            _decorative_mesh->getMesh();
        } catch (const std::exception& e) {
            log_warn("Visualizer couldn't open {} because: {}", get_mesh_file(),
                    e.what());
            // No longer try to visualize this mesh.
            _decorative_mesh.reset();
            return;
        }
    }
    //_decorative_mesh->setScaleFactors(get_scale_factors());

    // SET TRANSFORM
    //  B: base Frame (Body or Ground)
    //  F: PhysicalFrame that this ContactGeometry is connected to
    //  P: the frame defined (relative to F) by the location and orientation
    //     properties.

    const auto& X_BF = getFrame().findTransformInBaseFrame();
    const auto& X_FP = getTransform();
    const auto X_BP = X_BF * X_FP;

    _decorative_mesh->setTransform(X_BP);
    _decorative_mesh->setBodyId(getFrame().getMobilizedBodyIndex());

    // SET APPERANCE
    _decorative_mesh->setColor(get_Appearance().get_color());
    _decorative_mesh->setOpacity(get_Appearance().get_opacity());

    if (get_Appearance().get_visible()) {
        _decorative_mesh->setRepresentation(
                (VisualRepresentation)get_Appearance().get_representation());
    } else {
        _decorative_mesh->setRepresentation(SimTK::DecorativeGeometry::Hide);
    }

    geometry.push_back(*_decorative_mesh);
}

void Esrafilian2027ContactMesh::createObbTree(OBBTreeNode& node,
        const SimTK::PolygonalMesh& mesh,
        const SimTK::Array_<int>&
                faceIndices) { // Find all vertices in the node and build the
                               // OrientedBoundingBox.
    node._numTriangles = faceIndices.size();

    set<int> vertexIndices;
    for (int i = 0; i < (int)faceIndices.size(); i++) {
        for (int j = 0; j < 3; j++) {
            vertexIndices.insert(mesh.getFaceVertex(faceIndices[i], j));
        }
    }
    SimTK::Vector_<SimTK::Vec3> points((int)vertexIndices.size());
    int index = 0;
    for (set<int>::iterator iter = vertexIndices.begin();
            iter != vertexIndices.end(); ++iter) {
        points[index++] = mesh.getVertexPosition(*iter);
    }
    node._bounds = SimTK::OrientedBoundingBox(points);
    if (faceIndices.size() > 3) {

        // Order the axes by size.

        int axisOrder[3];
        const SimTK::Vec3& size = node._bounds.getSize();
        if (size[0] > size[1]) {
            if (size[0] > size[2]) {
                axisOrder[0] = 0;
                if (size[1] > size[2]) {
                    axisOrder[1] = 1;
                    axisOrder[2] = 2;
                } else {
                    axisOrder[1] = 2;
                    axisOrder[2] = 1;
                }
            } else {
                axisOrder[0] = 2;
                axisOrder[1] = 0;
                axisOrder[2] = 1;
            }
        } else if (size[0] > size[2]) {
            axisOrder[0] = 1;
            axisOrder[1] = 0;
            axisOrder[2] = 2;
        } else {
            if (size[1] > size[2]) {
                axisOrder[0] = 1;
                axisOrder[1] = 2;
            } else {
                axisOrder[0] = 2;
                axisOrder[1] = 1;
            }
            axisOrder[2] = 0;
        }

        // Try splitting along each axis.

        for (int i = 0; i < 3; i++) {
            SimTK::Array_<int> child1Indices, child2Indices;
            splitObbAxis(mesh, faceIndices, child1Indices, child2Indices,
                    axisOrder[i]);
            if (child1Indices.size() > 0 && child2Indices.size() > 0) {
                // It was successfully split, so create the child nodes.

                node._child1 = new OBBTreeNode();
                node._child2 = new OBBTreeNode();
                createObbTree(*node._child1, mesh, child1Indices);
                createObbTree(*node._child2, mesh, child2Indices);
                return;
            }
        }
    }

    // This is a leaf node
    node._triangles.insert(
            node._triangles.begin(), faceIndices.begin(), faceIndices.end());
}

void Esrafilian2027ContactMesh::splitObbAxis(const SimTK::PolygonalMesh& mesh,
        const SimTK::Array_<int>& parentIndices,
        SimTK::Array_<int>& child1Indices, SimTK::Array_<int>& child2Indices,
        int axis) { // For each face, find its minimum and maximum extent along
                    // the axis.
    SimTK::Vector minExtent(parentIndices.size());
    SimTK::Vector maxExtent(parentIndices.size());
    SimTK::Array_<int> vertexIndices(3);
    for (int i = 0; i < (int)parentIndices.size(); i++) {
        for (int j = 0; j < 3; j++) {
            vertexIndices[j] = mesh.getFaceVertex(parentIndices[i], j);
        }
        SimTK::Real minVal = mesh.getVertexPosition(vertexIndices[0])(axis);
        SimTK::Real maxVal = mesh.getVertexPosition(vertexIndices[0])(axis);
        minVal = std::min(
                minVal, mesh.getVertexPosition(vertexIndices[1])(axis));
        maxVal = std::max(
                maxVal, mesh.getVertexPosition(vertexIndices[1])(axis));
        minExtent[i] = std::min(
                minVal, mesh.getVertexPosition(vertexIndices[2])(axis));
        maxExtent[i] = std::max(
                maxVal, mesh.getVertexPosition(vertexIndices[2])(axis));
    }

    // Select a split point that tries to put as many faces as possible
    // entirely on one side or the other.

    SimTK::Real split = (median(minExtent) + median(maxExtent)) / 2;

    // Choose a side for each face.

    for (int i = 0; i < (int)parentIndices.size(); i++) {
        if (maxExtent[i] <= split)
            child1Indices.push_back(parentIndices[i]);
        else if (minExtent[i] >= split)
            child2Indices.push_back(parentIndices[i]);
        else if (0.5 * (minExtent[i] + maxExtent[i]) <= split)
            child1Indices.push_back(parentIndices[i]);
        else
            child2Indices.push_back(parentIndices[i]);
    }
}

bool Esrafilian2027ContactMesh::rayIntersectionTest(const SimTK::Vec3& origin,
        const SimTK::UnitVec3& direction, const double& min_proximity,
        const double& max_proximity) {

    double obb_distance = -1;
    SimTK::Array_<int> obb_triangles;
    bool intersection_dectected = false;

    // dummy variables
    int tri;
    SimTK::Vec3 intersection_point;
    SimTK::Real distance;

    if (_obb.rayIntersectOBB(
                _mesh, origin, direction, tri, intersection_point, distance)) {

        if ((distance > min_proximity) && (distance < max_proximity)) {
            intersection_dectected = true;
        }
    }

    // Shoot the ray in the opposite direction
    if (min_proximity < 0.0) {
        if (_obb.rayIntersectOBB(_mesh, origin, -direction, tri,
                    intersection_point, distance)) {

            distance = -distance;
            if ((distance > min_proximity) && (distance < max_proximity)) {
                intersection_dectected = true;
            }
        }
    }

    // ray didn't intersect
    if (intersection_dectected == false) {
        distance = -1;
        intersection_point = -1;
        tri = -1;
    }

    // store values (only for matlab and python access)
    _ray_intersect_distance = distance;
    _ray_intersect_point = intersection_point;
    _ray_intersect_tri = tri;

    return intersection_dectected;
}

bool Esrafilian2027ContactMesh::rayIntersectMesh(const SimTK::Vec3& origin,
        const SimTK::UnitVec3& direction, const double& min_proximity,
        const double& max_proximity, int& tri, SimTK::Vec3& intersection_point,
        SimTK::Real& distance) const {

    double obb_distance = -1;
    SimTK::Array_<int> obb_triangles;

    if (_obb.rayIntersectOBB(
                _mesh, origin, direction, tri, intersection_point, distance)) {

        if ((distance > min_proximity) && (distance < max_proximity)) {
            return true;
        }
    }

    // Shoot the ray in the opposite direction
    if (min_proximity < 0.0) {
        if (_obb.rayIntersectOBB(_mesh, origin, -direction, tri,
                    intersection_point, distance)) {

            distance = -distance;
            if ((distance > min_proximity) && (distance < max_proximity)) {
                return true;
            }
        }
    }

    // ray didn't intersect
    distance = -1;
    intersection_point = -1;
    tri = -1;

    return false;
}

void Esrafilian2027ContactMesh::printMeshDebugInfo() const {

    log_trace("Mesh Properties: {}", getName());
    log_trace("{:<10} {:<15} {:<15} {:<15} {:<15} {:<35} {:<35}", "Tri #",
            "Area", "Thickness", "Elastic Modulus", "Poissons Ratio", "Center",
            "Normal");

    const SimTK::Vector& area = getTriangleAreas();
    const SimTK::Vector_<SimTK::Vec3>& center = getTriangleCenters();
    const SimTK::Vector_<SimTK::UnitVec3>& normal = getTriangleNormals();

    for (int i = 0; i < getNumFaces(); i++) {
        double t = getTriangleThickness(i);
        double E = getTriangleElasticModulus(i);
        double v = getTrianglePoissonsRatio(i);
        double a = area(i);
        SimTK::Vec3 c = center(i);
        SimTK::Vec3 n = normal(i);

        log_trace("{:<10} {:<15} {:<15} {:<15} {:<15} {:<35} {:<35}", i, a, t,
                E, v, c.toString(), n.toString());
    }
}

//=============================================================================
//               Esrafilian2027ContactMesh :: OBBTreeNode
//=============================================================================
Esrafilian2027ContactMesh::OBBTreeNode::OBBTreeNode(const OBBTreeNode& copy)
        : _bounds(copy._bounds), _triangles(copy._triangles),
          _numTriangles(copy._numTriangles) {
    if (copy._child1 == NULL) {
        _child1 = NULL;
        _child2 = NULL;
    } else {
        _child1 = new OBBTreeNode(*copy._child1);
        _child2 = new OBBTreeNode(*copy._child2);
    }
}

Esrafilian2027ContactMesh::OBBTreeNode& Esrafilian2027ContactMesh::OBBTreeNode::operator=(const OBBTreeNode& copy)
{
    _bounds = copy._bounds;
    _triangles = copy._triangles;
    _numTriangles = copy._numTriangles;
    if (copy._child1 == NULL) {
        _child1 = NULL;
        _child2 = NULL;
    }
    else {
        _child1 = new OBBTreeNode(*copy._child1);
        _child2 = new OBBTreeNode(*copy._child2);
    }
    return *this;
}

Esrafilian2027ContactMesh::OBBTreeNode::~OBBTreeNode() {
    if (_child1 != NULL) delete _child1;
    if (_child2 != NULL) delete _child2;
}

bool Esrafilian2027ContactMesh::OBBTreeNode::rayIntersectOBB(
        const SimTK::PolygonalMesh& mesh, const SimTK::Vec3& origin,
        const SimTK::UnitVec3& direction, int& tri_index,
        SimTK::Vec3& intersection_point, double& distance) const {

    if (_child1 != NULL) {
        // Recursively check the child nodes. Each child keeps its own hit
        // (triangle, point and distance), so that the triangle and point
        // returned are those of the closer hit.
        SimTK::Real child1distance, child2distance;
        bool child1intersects = _child1->_bounds.intersectsRay(
                origin, direction, child1distance);
        bool child2intersects = _child2->_bounds.intersectsRay(
                origin, direction, child2distance);

        int tri1 = -1;
        int tri2 = -1;
        SimTK::Vec3 point1(0);
        SimTK::Vec3 point2(0);
        double hit1 = SimTK::Infinity;
        double hit2 = SimTK::Infinity;
        bool found1 = false;
        bool found2 = false;

        if (child1intersects && child2intersects) {
            // The ray intersects both child nodes. First check the closer
            // one, then the other only if its box starts before the hit.
            if (child1distance < child2distance) {
                found1 = _child1->rayIntersectOBB(
                        mesh, origin, direction, tri1, point1, hit1);
                if (!found1 || child2distance < hit1) {
                    found2 = _child2->rayIntersectOBB(
                            mesh, origin, direction, tri2, point2, hit2);
                }
            } else {
                found2 = _child2->rayIntersectOBB(
                        mesh, origin, direction, tri2, point2, hit2);
                if (!found2 || child1distance < hit2) {
                    found1 = _child1->rayIntersectOBB(
                            mesh, origin, direction, tri1, point1, hit1);
                }
            }
        } else if (child1intersects) {
            found1 = _child1->rayIntersectOBB(
                    mesh, origin, direction, tri1, point1, hit1);
        } else if (child2intersects) {
            found2 = _child2->rayIntersectOBB(
                    mesh, origin, direction, tri2, point2, hit2);
        }

        // Return the closer hit
        if (found1 && (!found2 || hit1 <= hit2)) {
            tri_index = tri1;
            intersection_point = point1;
            distance = hit1;
            return true;
        }
        if (found2) {
            tri_index = tri2;
            intersection_point = point2;
            distance = hit2;
            return true;
        }
        return false;
    }

    // Reached a leaf node: return the nearest hit in front of the origin
    // among all containing triangles
    bool found = false;
    int best_tri = -1;
    SimTK::Vec3 best_point(0);
    double best_distance = SimTK::Infinity;
    for (int i = 0; i < (int)_triangles.size(); i++) {
        SimTK::Vec3 point;
        double d;
        if (rayIntersectTri(mesh, origin, direction, _triangles[i], point, d) &&
                d >= 0.0 && d < best_distance) {
            found = true;
            best_tri = _triangles[i];
            best_point = point;
            best_distance = d;
        }
    }
    if (found) {
        tri_index = best_tri;
        intersection_point = best_point;
        distance = best_distance;
    }
    return found;
}

bool Esrafilian2027ContactMesh::OBBTreeNode::rayIntersectTri(
        const SimTK::PolygonalMesh& mesh, SimTK::Vec3 origin,
        SimTK::Vec3 direction, int tri_index, SimTK::Vec3& intersection_pt,
        double& distance) const {

    /*
    origin - reference point of casting ray
            (i.e. center of triangle from which ray is cast)

    direction - casting ray direction vector
                (i.e. normal to triangle from which ray is cast)

    tri_index - The triangle index of the test target

    www.lighthouse3d.com/tutorials/maths/ray-triangle-intersection/
    */
    int v0_ind = mesh.getFaceVertex(tri_index, 0);
    int v1_ind = mesh.getFaceVertex(tri_index, 1);
    int v2_ind = mesh.getFaceVertex(tri_index, 2);

    SimTK::Vec3 v0 = mesh.getVertexPosition(v0_ind);
    SimTK::Vec3 v1 = mesh.getVertexPosition(v1_ind);
    SimTK::Vec3 v2 = mesh.getVertexPosition(v2_ind);

    SimTK::Vec3 e1, e2, h, s, q;
    double a, f, u, v;

    // find triangle edges
    for (int i = 0; i < 3; ++i) {
        e1(i) = v1(i) - v0(i);
        e2(i) = v2(i) - v0(i);
    }

    h = SimTK::cross(direction, e2);
    a = dot(e1, h);

    // If the ray is parallel to the triangle plane, there is no intersection.
    // a = 2 * (triangle area) * cos(angle between ray and triangle normal),
    // so the tolerance is relative to the size of the triangle (an absolute
    // tolerance would reject more grazing rays on finer meshes).
    if (std::abs(a) < 1e-6 * e1.norm() * e2.norm()) {
        return (false);
    }

    // Else on to second test
    // find triangle edges
    f = 1 / a;
    for (int i = 0; i < 3; i++) { s(i) = origin(i) - v0(i); }

    u = f * SimTK::dot(s, h);
    if (u < 0 || u > 1.0) return (false);

    q = SimTK::cross(s, e1);

    v = f * SimTK::dot(direction, q);
    double w = 1 - u - v;

    if (v < 0.0 || w < 0.0)
        return (false);

    else {
        // else there is a line intersection
        // at this stage we can compute the distance to the intersection
        // point on the line
        //     point(t) = p + t * d
        //  where
        //      p is a point in the line
        //      d is a vector that provides the line's direction
        //      t is the distance
        intersection_pt = w * v0 + u * v1 + v * v2;
        distance = f * SimTK::dot(e2, q);
        return (true);
    }
}

const SimTK::OrientedBoundingBox&
Esrafilian2027ContactMesh::OBBTreeNode::getBounds() const {
    return _bounds;
}

bool Esrafilian2027ContactMesh::OBBTreeNode::isLeafNode() const {
    return (_child1 == NULL);
}

const Esrafilian2027ContactMesh::OBBTreeNode
Esrafilian2027ContactMesh::OBBTreeNode::getFirstChildNode() const {
    SimTK_ASSERT_ALWAYS(_child1, "Called getFirstChildNode() on a leaf node");
    return OBBTreeNode(*_child1);
}

const Esrafilian2027ContactMesh::OBBTreeNode
Esrafilian2027ContactMesh::OBBTreeNode::getSecondChildNode() const {
    SimTK_ASSERT_ALWAYS(_child2, "Called getFirstChildNode() on a leaf node");
    return OBBTreeNode(*_child2);
}

const SimTK::Array_<int>&
Esrafilian2027ContactMesh::OBBTreeNode::getTriangles() const {
    SimTK_ASSERT_ALWAYS(
            _child2 == NULL, "Called getTriangles() on a non-leaf node");
    return _triangles;
}

int Esrafilian2027ContactMesh::OBBTreeNode::getNumTriangles() const {
    return _numTriangles;
}
