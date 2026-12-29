#ifndef OPENSIM_ESRAFILIAN2027_CONTACT_MESH_H_
#define OPENSIM_ESRAFILIAN2027_CONTACT_MESH_H_
/* -------------------------------------------------------------------------- *
 *                           Esrafilian2027ContactMesh.h                           *
 * -------------------------------------------------------------------------- *
 * The OpenSim API is a toolkit for musculoskeletal modeling and simulation.  *
 * See http://opensim.stanford.edu and the NOTICE file for more information.  *
 * OpenSim is developed at Stanford University and supported by the US        *
 * National Institutes of Health (U54 GM072970, R24 HD065690) and by DARPA    *
 * through the Warrior Web program.                                           *
 *                                                                            *
 * Copyright (c) 2005-2017 Stanford University and the Authors                *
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

#include "osimPluginDLL.h"
#include <array>
#include <unordered_map>
#include "OpenSim/Simulation/Model/ContactGeometry.h"
#include "OpenSim/Simulation/Model/PhysicalOffsetFrame.h"

namespace OpenSim {

//=============================================================================
//                       Esrafilian2027ArticularContact
//=============================================================================
/**
This component is used to represent the articular surfaces
in the Esrafilian2027ArticularContactForce component. The Esrafilian2027ContactMesh reads
in a triangle mesh from the mesh_file property (.stl, .vtp, .obj) that
represents only the contact surface. This component can only be used with the
Esrafilian2027ArticularContactForce component to be in contact with another
Esrafilian2027ContactMesh.

# Mesh Requirements
The mesh does not need to be closed (ie water tight)
and a smaller number of triangles in the mesh will lead to faster
collision detection performance. The normal vectors of the mesh should be
pointing outwards from the articular surface towards the opposing contact
mesh. Misdirected triangle normals is a common issue when constructing new
meshes.

\image html fig_Esrafilian2027ContactMesh.png width=600px

# Variable Thickness
The Esrafilian2027ContactMesh can calculate the local thickness at each triangle
to generate spatially varying thickness maps. Here the optional mesh_back_file
property must be defined using a mesh to represent the subchondral bone or
back side of an implant component. The thickness is calculated by casting a
normal ray from the center of each triangle in the mesh_file mesh towards the
mesh_back_file mesh. The thickness is clipped so that it remains within the
range defined by min_thickness and max_thickness.

# Scaling
The mesh can be linearly scaled in the x,y,z directions using the
scale_factors property. When using the ScaleTool, these scale factors are
set based on the frame set in the scale_frame socket. It is generally
advisable to scale both Esrafilian2027ContactMesh meshes used as a contacting pair
by the same scale factors to ensure the congruency of the articulating
surfaces is not substaintially altered. For example, in a knee joint the
scale_frame socket for both the femur and tibia Esrafilian2027ContactMeshes would
be connected to the femur frame to ensure both meshes are scaled by the femur
scale factors.

# Choosing the coarseness of the mesh
Because the contact force and potential energy are calculated based on
the triangle areas and normals, and the derivatives of these outputs with
respect to joint coordinates are commonly calculated in integrators and
optimizers, the best performance will be achieved with a smooth mesh whose
triangle areas are similar sized. In some extreme cases where the mesh becomes
excessively coarse, the simulation slow down caused by jumps in the computed
forces outweighs the speed up in collison detection gained by reducing the
number of triangles in the mesh. For details on a convergence study based on
triangle area see [1]. Note that the GPU implementation described in the paper
is not implemented here.

# Collison Detection
The collision detection algorithm is described in the Esrafilian2027ArticularContact
class description. The Esrafilian2027ContactMesh stores all geometric mesh data and
also performs ray intersection tests with a individual mesh triangles or an
Oriented Bounding Box (OBB) hierarchy. Here, a SimTK::OrientedBoundingBox
is constructed for the mesh_file geometry using code adapted from
SimTK::ContactGeometry::TriangularMesh::OBBTreeNodeImpl.
                                                                               
# References

   [1] Smith, C. R., Won Choi, K., Negrut, D., & Thelen, D. G. (2018).
       Efficient computation of cartilage contact pressures within dynamic
       simulations of movement. Computer Methods in Biomechanics and
       Biomedical Engineering: Imaging & Visualization, 6(5), 491-498.
*/

class OSIMPLUGIN_API Esrafilian2027ContactMesh : public ContactGeometry {
    OpenSim_DECLARE_CONCRETE_OBJECT(Esrafilian2027ContactMesh, ContactGeometry)
 public :
    class OBBTreeNode;    
    //=====================================================================
    // PROPERTIES
    //=====================================================================
    OpenSim_DECLARE_PROPERTY(mesh_file, std::string,
        "Path to triangle mesh geometry file representing the contact "
        "surface (supports .obj, .stl, .vtp).")

    OpenSim_DECLARE_PROPERTY(elastic_modulus, double,
        "Uniform Elastic Modulus value for every triangle in mesh. "
        "The default value is 1000000.0 Pa.")

    OpenSim_DECLARE_PROPERTY(poissons_ratio, double,
        "Uniform Poissons Ratio value for every triangle "
        "in mesh. "
        "The default value is 0.5.")

    OpenSim_DECLARE_PROPERTY(thickness, double,
        "Uniform thickness of elastic layer for entire mesh. "
        "The default value is 0.005 meters")

    OpenSim_DECLARE_PROPERTY(use_variable_thickness, bool,
        "Compute the local thickness for each triangle in mesh_file by "
        "calculating the distance along a normal ray cast from the center "
        "of each triangle in the mesh_file to intersection with the "
        "mesh_back_file. If use_variable_thickness is true, "
        "mesh_back_file must be defined and the 'thickness' property "
        "value is not used."
        "The Default value is false.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(mesh_back_file, std::string,
        "Path to traingle mesh geometry file representing the backside "
        "of contact surface elastic layer (bone / backside of "
        "artifical component) mesh geometry file (supports .obj, "
        ".stl, .vtp). ")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(min_thickness, double,
        "Minimum thickness threshold for elastic layer [m] "
        "when calculating variable thickness for each triangle.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(max_thickness, double,
        "Maximum thickness threshold for elastic layer [m] when "
        "calculating variable thickness for each triangle.")

    OpenSim_DECLARE_PROPERTY(thickness_smoothing_iterations, int,
        "Number of smoothing passes of the variable thickness over the "
        "neighboring triangles (each pass replaces the thickness of a "
        "triangle by the average of itself and its edge neighbors). The "
        "thickness measured with a ray from each triangle to the "
        "mesh_back_file differs from triangle to triangle, and a jump in "
        "thickness is a jump in the contact pressure, which can make the "
        "integrator of a simulation take extremely small steps. Smoothing "
        "removes the jumps (one pass already removes most of the single-triangle "
        "outliers; more passes lower the accuracy against the FE thickness). 0 "
        "uses the thickness as measured. Only used if use_variable_thickness is "
        "true. The default value is 1.")

    OpenSim_DECLARE_PROPERTY(scale_factors, SimTK::Vec3,
        "[x,y,z] scale factors applied to vertex locations of the"
        " mesh_file and mesh_back_file meshes.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_modulus, double,
        "'frpve' elastic_foundation_formulation: through-thickness stiffness "
        "K [Pa] of this layer. Not given: the fitted value of the tissue in "
        "the source code (getFrpveTissueValues(); the tissue is "
        "frpve_tissue or, without it, taken from the name of the mesh: "
        "tibia, femur, patella or meniscus), else 150e6 Pa.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_shear_modulus, double,
        "'frpve' elastic_foundation_formulation: in-plane shear stiffness G "
        "[Pa] of this layer. It couples neighboring triangles (load "
        "spreading inside the layer); a very large value removes the "
        "coupling. Not given: the fitted value of the tissue in the source "
        "code (see frpve_modulus), else 20e6 Pa.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_stiffening_exponent, double,
        "'frpve' elastic_foundation_formulation: exponent s of the strain "
        "stiffening of this layer. The compliance of the layer, h / K, is "
        "divided by (1 + (e / onset)^q)^(s / q) (onset = "
        "frpve_stiffening_onset, q = frpve_stiffening_sharpness of the "
        "contact; not given there: the fitted values of the pair of "
        "tissues, getFrpveContactStiffening()), where e is the "
        "local overlap depth divided by the summed thickness of the two "
        "layers (the same strain measure as frpve_spreading_exponent). s > 0: the layer gets stiffer "
        "as it is compressed (the collagen network of cartilage takes load "
        "once the tissue is compressed and expands sideways), so the pressure "
        "rises faster than linearly with the overlap. Not given: the fitted "
        "value of the tissue in the source code "
        "(getFrpveTissueStiffeningExponent(); 0 for an unknown tissue). "
        "0: linear.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_spreading_exponent, double,
        "'frpve' elastic_foundation_formulation: exponent m of the "
        "load-dependent spreading of this layer. The spreading term of the "
        "layer, h^3 / (3 G), is multiplied by (1 + e / 0.1)^m, where e is "
        "the local overlap depth divided by the summed thickness of the two "
        "layers. m < 0: less spreading where the contact is deep (the "
        "pressure peaks more, as in fluid-pressurized cartilage); 0: the "
        "spreading does not depend on the load. Not given: the fitted value "
        "of the tissue in the source code (see frpve_modulus), else 0.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_tissue, std::string,
        "'frpve' elastic_foundation_formulation: tissue of this mesh, "
        "'tibia', 'femur', 'patella', 'meniscus' or 'meniscus_beam' "
        "(or 'custom': no fitted values), for the fitted values "
        "that are used when frpve_modulus or frpve_shear_modulus is not "
        "given. Not given: taken from the name of the mesh.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(fibril_axes_file, std::string,
        "Collagen fibril axis of the surface layer of each triangle, for the "
        "tissue outputs of the contact (fibril strain, max principal stress, "
        "max shear strain): a text file with one line 'x y z' per triangle "
        "(vector in the mesh frame, in the order of the mesh file; the sign "
        "does not matter). Not given: the axis follows the rule of the tissue "
        "(see computeFibrilAxes in the source: along the surface towards a "
        "reference point of the tissue, for a mesh in the knee frame).")

    //=========================================================================
    // SOCKETS
    //=========================================================================
    OpenSim_DECLARE_SOCKET(scale_frame, PhysicalFrame,
            "When using the ScaleTool, the scale factors from this "
            "frame will be used to scale the mesh.")

    //=========================================================================
    // METHODS
    //=========================================================================
    public :
    // CONSTRUCTORS
    Esrafilian2027ContactMesh();

    Esrafilian2027ContactMesh(const std::string& name, const std::string& mesh_file);

    Esrafilian2027ContactMesh(const std::string& name, const std::string& mesh_file,
            const PhysicalFrame& frame);

    Esrafilian2027ContactMesh(const std::string& name, const std::string& mesh_file,
            const PhysicalFrame& frame, const SimTK::Vec3& location,
            const SimTK::Vec3& orientation);

    Esrafilian2027ContactMesh(const std::string& name, const std::string& mesh_file,
            const PhysicalFrame& frame, const SimTK::Vec3& location,
            const SimTK::Vec3& orientation, bool use_variable_thickness,
            const std::string& mesh_back_file, double min_thickness,
            double max_thickness);

    Esrafilian2027ContactMesh(const std::string& name, 
        SimTK::Vector_<SimTK::Vec3> vertices, 
        std::vector<std::vector<int>> triangles);

    // TODO This function must be overriden for because this component is
    // derived from OpenSim::ContactGeometry (createSimTKContactGeometry() is
    // not virtual in ContactGeometry any more, the Impl function is).
    SimTK::ContactGeometry createSimTKContactGeometryImpl() const override {
        return SimTK::ContactGeometry();
    };

    const SimTK::PolygonalMesh& getPolygonalMesh() const { return _mesh; }

    int getNumFaces() const { return _num_faces; }
    int getNumTriangles() const { return _num_faces; }

    int getNumVertices() const { return _num_vertices; }

    const std::vector<std::vector<int>>&  getTriangleConnectivity() const {
        return _faces;
    };

    const std::set<int>& getNeighborTris(int tri) const {
        return _tri_neighbors[tri];
    }

    const std::vector<std::vector<int>>& getRegionalTriangleIndices() const {
        return _regional_tri_ind;
    }

    /** Number of regions the mesh triangles are divided into for the regional
        contact outputs (6 for tibia, femur, patella and generic meshes, 3 for
        menisci). */
    int getNumRegions() const { return (int)_regional_names.size(); }

    /** Anatomical name of each region, in the same order as
        getRegionalTriangleIndices() (e.g. "medial_anterior"). */
    const std::vector<std::string>& getRegionalNames() const {
        return _regional_names;
    }

    const double& getTriangleThickness(int i) const {
        return _tri_thickness(i);
    }

    const double& getTriangleElasticModulus(int i) const {
        return _tri_elastic_modulus(i);
    }

    const double& getTrianglePoissonsRatio(int i) const {
        return _tri_poissons_ratio(i);
    }

    /** Triangles sharing an edge with triangle i (-1 where the edge is on
    the mesh border). */
    const std::array<int, 3>& getTriangleEdgeNeighbors(int i) const {
        return _tri_edge_neighbors[i];
    }

    /** For each edge of triangle i: edge length divided by the distance
    between the two triangle centers (0 on the mesh border). */
    const std::array<double, 3>& getTriangleEdgeCoupling(int i) const {
        return _tri_edge_coupling[i];
    }

    /** Fitted 'frpve' values of a named tissue: layer modulus K and shear
    modulus G in Pa. Fitted against finite element knee models with
    fibril-reinforced poroviscoelastic cartilage (one global fit over the
    tibiofemoral, patellofemoral and meniscus contacts). Returns false for
    an unknown tissue name. This table is the single place to update after a
    refit. */
    static bool getFrpveTissueValues(const std::string& tissue,
        double& K, double& G);

    /** Fitted spreading exponent m of a named tissue (see
    frpve_spreading_exponent and getFrpveTissueValues()); 0 for an unknown
    tissue name. */
    static double getFrpveTissueExponent(const std::string& tissue);

    /** Fitted strain stiffening exponent s of a named tissue (see
    frpve_stiffening_exponent and getFrpveTissueValues(); update all three
    tables together after a refit); 0 for an unknown tissue name. */
    static double getFrpveTissueStiffeningExponent(const std::string& tissue);

    /** Fitted onset strain e0 and sharpness q of the strain stiffening of
    the 'frpve' contact between two named tissues (the order of the two does
    not matter): tibia - femur and patella - femur have their own values,
    fitted together with the values of getFrpveTissueValues(); every other
    pair gets 0.1 and 1. Used when frpve_stiffening_onset /
    frpve_stiffening_sharpness of the contact are not given. */
    static void getFrpveContactStiffening(const std::string& tissue_a,
        const std::string& tissue_b, double& onset, double& sharpness);

    /** Entry depth [m] of the 'frpve' contact of a named casting tissue: the
    overlap over which a triangle that comes into contact takes up its share
    of the sideways spread pressure (a soft proximity gate: the pressure of a
    triangle starts at zero and grows continuously, which variable-step
    integrators and COMAK need, and the thin low-pressure tail at the edge of
    the contact is cut). A fitted constant of the contact law, not a user
    setting: tibia 0.25 mm (the cartilage tibiofemoral contact, fitted to the
    contact area of the FE knees), all other tissues 0.02 mm. */
    static double getFrpveTissueEntryDepth(const std::string& tissue);

    /** Layer modulus [Pa] used by the 'frpve' formulation for this mesh:
    the value of the named frpve_tissue, or frpve_modulus for 'custom'. */
/** The tissue for the fitted frpve values: frpve_tissue or, without it,
    'tibia', 'femur', 'patella' or 'meniscus' if the name of the mesh has
    it; "" if neither (or 'custom'). */
    std::string getFrpveTissue() const;
    double getFrpveModulus() const;
    /** Spreading exponent used by the 'frpve' formulation for this mesh. */
    double getFrpveSpreadingExponent() const;

    /** Strain stiffening exponent s used by the 'frpve' formulation for this
    mesh (frpve_stiffening_exponent, else the fitted value of the tissue). */
    double getFrpveStiffeningExponent() const;

    /** Entry depth [m] of the 'frpve' contact whose casting mesh this is
    (getFrpveTissueEntryDepth() of its tissue). */
    double getFrpveEntryDepth() const;

    /** Shear modulus [Pa] used by the 'frpve' formulation for this mesh. */
    double getFrpveShearModulus() const;

    /** Surface fluid pressure of a cartilage layer from the contact pressure
    p of one contact on this mesh: u = a * p + b * <p>, where <p> is the
    area weighted mean of p over the triangles within FLUID_PRESSURE_RADIUS of
    each triangle. The coefficients depend on the tissue of this mesh and on
    the tissue of the contact partner (tibia: femur or meniscus; femur:
    tibia, meniscus or patella; patella: femur); the fluid pressures of the
    contacts on one mesh add. Fitted to the FRPVE finite element knees, where
    the cartilage is sealed and undrained, so u follows the pressure at once
    (FRPVE-COMAK repository: fit_tissue/fluid_pressure_fit.py). Returns false
    when there is no fit (meniscus mesh, bone, unknown tissue). The
    surface layer constants are in getSurfaceLayerConstants. */
    static bool getFluidPressureCoefficients(const std::string& tissue,
        const std::string& partner_tissue, bool medial, double& a, double& b);

    /** The fluid pressure of one contact on this mesh (zeros without a fit):
    a * p + b * <p> per triangle, with the coefficients of its compartment
    (medial: medial condyle / tibia plateau, see getFluidPressureCoefficients). */
    SimTK::Vector calcFluidPressure(const std::string& partner_tissue,
        const SimTK::Vector& pressure) const;
    static constexpr double FLUID_PRESSURE_RADIUS = 0.003;      // [m]

    /** u[i] += b * <p>_i for every triangle i (see getFluidPressureCoefficients). */
    void addDiskAverage(double b, const SimTK::Vector& p,
        SimTK::Vector& u) const;

#ifndef SWIG      // implementation of the contact outputs, not part of the scripting API
    /** Constants of the surface layer surrogate of one tissue (see
    calcSurfaceLayerResponse). Lengths in mm, pressures and stresses in MPa. */
    struct SurfaceLayerConstants {
        double fibril_a, fibril_b;  // fibril stress law a * eps + b * eps^2
        double e1[4];               // alpha, beta, gamma, m: strain of e1
        double fib[4];              // alpha, beta, gamma, m: fibril strain
        bool shear_pdc;             // shear: pdc [c, m, n, c2, rr, s] or
        double shear[6];            //        c   [c, m, s]
    };
    /** The constants of the tissue of this mesh (tissue) with the tissue of
    the contact partner, in the table of the source code (the medial and the
    lateral tibia have their own set). Returns false when there is no fit
    (meniscus mesh or partner, bone, unknown tissue). */
    static bool getSurfaceLayerConstants(const std::string& tissue,
        const std::string& partner_tissue, bool medial,
        SurfaceLayerConstants& k);

    /** Per triangle quantities of the surface layer of the cartilage. */
    struct SurfaceLayerResponse {
        SimTK::Vector max_principal_stress;     // [Pa]
        SimTK::Vector fibril_strain;            // [%]
        SimTK::Vector max_shear_strain;         // [%]
    };
    /** Surrogate of the finite element surface layer from the contact
    pressure [Pa] and the proximity (overlap depth) [m] of one contact on this
    mesh. With p the pressure smoothed over FLUID_PRESSURE_RADIUS [MPa], h the
    thickness [mm], H the Hessian of the pressure in the tangent plane
    (Gaussian weighted quadratic fit of the pressure of the contact over the
    triangles within HESSIAN_RADIUS, standard deviation half of it), r the
    distance [mm] to the nearest triangle that is not loaded (pressure <=
    SURFACE_LAYER_LOADED) and v the fibril axis: the strain is
    E11 = alpha p^m - beta h^2 Hxx, E22 = alpha p^m - beta h^2 Hyy,
    E12 = -beta h^2 Hxy, Enn = -gamma (E11 + E22), the fibril strain is
    v.E.v (tension only) and the max principal stress is
    4 * 12.16 * (a eps + b eps^2) of the strain with the constants of e1; the
    max shear strain is (c p^m d^n + c2 (h^2 lap)^rr) ((r + 0.5) / h)^s
    (d = proximity / thickness, lap = -(Hxx + Hyy)) or c p^m ((r + 0.5) / h)^s.
    Zero where p <= SURFACE_LAYER_LOADED and for a mesh without constants. */
    SurfaceLayerResponse calcSurfaceLayerResponse(
        const std::string& partner_tissue, const SimTK::Vector& pressure,
        const SimTK::Vector& proximity) const;
    static constexpr double SURFACE_LAYER_LOADED = 0.05;        // [MPa]
    static constexpr double HESSIAN_RADIUS = 0.0045;            // [m]
    static_assert(FLUID_PRESSURE_RADIUS <= HESSIAN_RADIUS,
        "the neighbour search is limited to HESSIAN_RADIUS");

    /** The triangle whose center is nearest to the point (mesh frame) within
    max_distance (at most HESSIAN_RADIUS), or -1. */
    int findNearestTriangle(const SimTK::Vec3& point,
        double max_distance) const;
#endif // SWIG

    /** Fibril axis (unit vector in the mesh frame) of each triangle. */
    const SimTK::Vector_<SimTK::Vec3>& getTriangleFibrilAxes() const {
        return _tri_fibril_axis;
    }

    const SimTK::Vector& getTriangleAreas() const { return _tri_area; }

    const SimTK::Vector_<SimTK::Vec3>& getTriangleCenters() const {
        return _tri_center;
    }

    const SimTK::Vector_<SimTK::UnitVec3>& getTriangleNormals() const {
        return _tri_normal;
    }

    const SimTK::Matrix_<SimTK::Vec3>& getFaceVertexLocations() const {
        return _face_vertex_locations;
    }

    const SimTK::Vector_<SimTK::Vec3>& getVertexLocations() const {
        return _vertex_locations;
    }

    const OBBTreeNode& getOBBTreeNode() const { return _obb; }

    int getOBBNumTriangles() const { return _obb._numTriangles; }

    //C++ API use
#ifndef SWIG
    bool rayIntersectMesh(const SimTK::Vec3& origin,
        const SimTK::UnitVec3& direction, const double& min_proximity,
        const double& max_proximity, int& tri,
        SimTK::Vec3& intersection_point, SimTK::Real& distance) const;
#endif // SWIG

    //SWIG exposure for MATLAB/Python geometry queries 
    bool rayIntersectionTest(
        const SimTK::Vec3& origin, const SimTK::UnitVec3& direction,
        const double& min_proximity, const double& max_proximity);

    /*** Access the distance from ray origin to mesh contact.
         You must call rayIntersectionTest() prior to calling this function.
    */
    const SimTK::Real& getRayIntersectionDistance() const {
        return _ray_intersect_distance;
    };

    /*** Access the intersection point where ray-mesh contact occurs.
         You must call rayIntersectionTest() prior to calling this function.
    */
    const SimTK::Vec3& getRayIntersectionPoint() const {
        return _ray_intersect_point;
    };

    /*** Access the distance from ray origin to mesh contact.
         You must call rayIntersectionTest() prior to calling this function.
    */
    const int& getRayIntersectionTriangle() const {
        return _ray_intersect_tri;
    };

    void generateDecorations(bool fixed, const ModelDisplayHints& hints,
            const SimTK::State& s,
            SimTK::Array_<SimTK::DecorativeGeometry>& geometry) const override;

    const PhysicalFrame& getMeshFrame() const {
        return getComponent<PhysicalOffsetFrame>("mesh_frame");
    };

    void printMeshDebugInfo() const;

private:
    void setNull();
    void constructProperties();

    void extendFinalizeFromProperties() override;
    // Checks the material properties (when the model is initialized)
    void extendAddToSystem(SimTK::MultibodySystem& system) const override;
    void extendScale(const SimTK::State& s, const ScaleSet& scaleSet) override;
    void extendConnectToModel(Model& model) override;

    void initializeMesh();
    // the properties that the mesh data and the triangle thickness depend on
    std::string meshDataKey() const;
    std::string findMeshFile(const std::string& file);

    void createObbTree(OBBTreeNode& node, const SimTK::PolygonalMesh& mesh,
            const SimTK::Array_<int>& faceIndices);

    void splitObbAxis(const SimTK::PolygonalMesh& mesh,
            const SimTK::Array_<int>& parentIndices,
            SimTK::Array_<int>& child1Indices,
            SimTK::Array_<int>& child2Indices, int axis);

    void computeVariableThickness();

    // Sparse operator of the area weighted mean over the triangles within
    // radius of each triangle (itself included), built once with a grid.
    void buildDiskAverage(double radius);

    // Uniform grid of the triangle centers (cells of HESSIAN_RADIUS)
    void buildSurfaceGrid();

    // Medial or lateral compartment of each triangle (tibia) and the fibril
    // axis of each triangle (see the property fibril_axes_file)
    void computeFibrilAxes();
    void assignCompartments();

    // visit(j, squared distance) for the triangles within radius of a point
    template <class Visitor>
    void forEachNear(const SimTK::Vec3& point, double radius,
        Visitor&& visit) const;

    // Divide the triangles into anatomical regions (_regional_tri_ind and
    // _regional_names) based on the bone the mesh is attached to.
    void computeRegions();

    // Member Variables
    SimTK::PolygonalMesh _mesh;
    SimTK::PolygonalMesh _mesh_back;
    std::string _full_mesh_file_path;
    SimTK::Vector_<SimTK::Vec3> _tri_center;
    SimTK::Vector_<SimTK::UnitVec3> _tri_normal;
    SimTK::Vector _tri_area;
    std::vector<std::vector<int>> _regional_tri_ind;
    std::vector<int> _regional_n_tri;
    std::vector<std::string> _regional_names;
    std::vector<std::set<int>> _tri_neighbors;
    std::vector<std::array<int, 3>> _tri_edge_neighbors;
    std::vector<std::array<double, 3>> _tri_edge_coupling;
    std::vector<int> _disk_start;       // list j: entries _disk_start[j] ... [j+1]-1
    std::vector<int> _disk_tri;         // the triangles i within the radius of j
    std::vector<double> _disk_weight;   // weight of j in the mean of i
    std::unordered_map<long long, std::vector<int>> _surface_grid;
    std::vector<char> _tri_medial;                   // 1: medial compartment
    SimTK::Vector_<SimTK::Vec3> _tri_fibril_axis;    // unit, in the mesh frame
    int _num_vertices;
    int _num_faces;
    std::vector<std::vector<int>> _faces;
    SimTK::Vector_<SimTK::Vec3> _vertex_locations;
    SimTK::Matrix_<SimTK::Vec3> _face_vertex_locations;
    SimTK::Vector _tri_thickness;
    SimTK::Vector _tri_elastic_modulus;
    SimTK::Vector _tri_poissons_ratio;
    bool _init_mesh_from_file;
    bool _mesh_is_cached;
    std::string _cached_mesh_file;
    std::string _cached_mesh_data_key;
    
    
    
    int _ray_intersect_tri;
    SimTK::Vec3 _ray_intersect_point;
    SimTK::Real _ray_intersect_distance;

    // We cache the DecorativeMeshFile if we successfully
    // load the mesh from file so we don't try loading from disk every frame.
    // This is mutable since it is not part of the public interface.
    mutable SimTK::ResetOnCopy<std::unique_ptr<SimTK::DecorativeMesh>>
            _decorative_mesh;

#ifndef SWIG
//=========================================================================
//                            OBB TREE NODE
//=========================================================================
public:

    class OBBTreeNode {
        
    public:
        

        OBBTreeNode() : _child1(nullptr), _child2(nullptr), _numTriangles(0) {}
        OBBTreeNode(const OBBTreeNode& copy);
        OBBTreeNode& operator=(const OBBTreeNode& copy);
        ~OBBTreeNode();

        bool rayIntersectOBB(const SimTK::PolygonalMesh& mesh,
                const SimTK::Vec3& origin, const SimTK::UnitVec3& direction,
                int& tri_index, SimTK::Vec3& intersection_point,
                double& distance) const;

        bool rayIntersectTri(const SimTK::PolygonalMesh& mesh,
                SimTK::Vec3 origin, SimTK::Vec3 direction, int tri_index,
                SimTK::Vec3& intersection_pt, double& distance) const;

        const SimTK::OrientedBoundingBox& getBounds() const;
        bool isLeafNode() const;
        const OBBTreeNode getFirstChildNode() const;
        const OBBTreeNode getSecondChildNode() const;
        const SimTK::Array_<int>& getTriangles() const;
        int getNumTriangles() const;

        SimTK::OrientedBoundingBox _bounds;
        OBBTreeNode* _child1;
        OBBTreeNode* _child2;
        SimTK::Array_<int> _triangles;
        int _numTriangles;

    }; // END of class OBBTreeNode

    OBBTreeNode _obb;
    OBBTreeNode _back_obb;

    // A mesh file as it was read, and the search trees built from it, shared
    // by every contact mesh of the process that uses the file (the same mesh
    // in another model, or in a model that is loaded again), so a file is
    // read and its tree is built once. Kept for as long as a mesh uses it.
    struct MeshFileData;
    std::shared_ptr<MeshFileData> _mesh_file_data;
    std::shared_ptr<MeshFileData> _mesh_back_file_data;
    static std::shared_ptr<MeshFileData> getMeshFileData(
            const std::string& file);
    static void loadSharedMesh(std::shared_ptr<MeshFileData>& data,
            const std::string& file, SimTK::PolygonalMesh& mesh);
    void createSharedObbTree(const std::shared_ptr<MeshFileData>& data,
            OBBTreeNode& node, const SimTK::PolygonalMesh& mesh);
#endif // SWIG



    //=========================================================================
}; // END of class ContactGeometry
   //=========================================================================

} // end of namespace OpenSim

#endif // OPENSIM_ESRAFILIAN2027_CONTACT_MESH_H_
