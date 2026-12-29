#ifndef OPENSIM_ESRAFILIAN2027_ARTICULAR_CONTACT_FORCE_H_
#define OPENSIM_ESRAFILIAN2027_ARTICULAR_CONTACT_FORCE_H_
/* -------------------------------------------------------------------------- *
 *                     Esrafilian2027ArticularContactForce.h                       *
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
#include "OpenSim/Simulation/Model/Force.h"
#include "Esrafilian2027ContactMesh.h"
#include <memory>

namespace OpenSim { class Esrafilian2027DistanceField; }
#include <map>
#include <mutex>
#include <vector>
namespace OpenSim { class Esrafilian2027BeamMeniscus; }


namespace OpenSim {
/**
This Force component models the contact between a pair of triangulated surface
meshes (.vtp, .stl, .obj). It was orginially designed to represent articular 
contact between cartilage, mensici, or joint implants [1], but is 
generalizable so it could also represent foot-floor contact or a skin-device 
interfaces etc. The formulation of the contact model has previously been 
called an elastic foundation model [2] or discrete element analysis [3,4]. 
In this implementation, non-deforming triangulated meshes are allowed to 
interpenetrate and the proximity (distance between the meshes) is calculated 
for each triangle. For every triangle with a positive proximity (ie triangle 
interpenetrated the opposing mesh), the contact pressure on the triangle face 
is then calculated based on the proximity and material properties. This 
formulation is much faster than a finite element approach, but only calculates 
the contact pressures on the mesh surface and not the internal stresses. 
Additionally, it provides a simplifed representation of the contact as the 
meshes do not deform, but instead are geometrically rigid (ie the vertices 
within a mesh do not move relative to each other), but the contacting mesh 
pair are allowed to interpenetrate.

The while the force calculatation is similar to the ElasticFoundationForce
component, the Esrafilian2027ArticularContactForce provides a different 
parameterization of the relationship between the overlap depth and material 
properties to calculate the contact pressure. Additionally, it provides the 
proximity, pressure, and potential_energy for each mesh triangle as an output 
so that maps of these calculated values on the mesh surface can be visualized. 
Finally, it provides improved computational performance through a different 
collision detection method.

To calculate the pressure for each triangle, it is necessary to detect the 
mesh triangles that are interpenetrating (commonly called contact or collision
detection in computer graphics literature) and calculate the proximity. This 
task is extremely slow if a brute force approach is applied to check every 
triangle in one mesh against every triangle in another mesh. Smith et al, 
CMBBE I&V, 2018 [1] introduced a method to efficiently detect contact between 
triangular meshes using Oriented Bounding Boxes (OBBs, a common approach in 
computer graphics) and several additional speed-ups that leverage the fact 
that changes in contact between timesteps are generally small. This approach 
has been implemented in the Esrafilian2027ArticularContactForce component along 
with some additional features.

Two articulating triangular meshes are defined as Esrafilian2027ContactMesh
components (Sockets: casting_mesh and target_mesh). These meshes are fixed to
bodies in the model, and thus their relative poses are determined by the
model coordinates. To detect contact, a normal ray is cast from the center of
each triangle in the casting mesh towards the overlapping target
mesh. Ray intersection tests are then performed against an Oriented Bounding
Box tree constructed around the target mesh. This algorithm is implemented in
the computeMeshProximity() function with the OBB construction and ray
intersection queries managed by the Esrafilian2027ContactMesh.

\image html fig_Esrafilian2027ArticularContactForce_contact_detection.png width=600px

The major speed-up in the algorithm leverages the fact that changes in joint
coordinates and thus contact patterns between time steps are generally small. 
Thus, after reposing the meshes, (i.e. realizePosition()) each
triangle in the casting mesh is tested against the contacting target triangle
from the previous pose. Additional speed-up can be gained by casting the normal
ray in both directions (by setting min_proximity to a negative value), so 
even some of the out-of-contact triangles are "remembered". If the previous 
contacting triangle test fails, the casting ray is checked against the 
neighboring triangles (those that share a vertex) in the target mesh. Then if 
this test fails, the expensive casting ray--OBB test is performed. If the 
meshes were not in contact at the previous time step this does not cause an 
issue, just a slower solution, as here the ray-OBB tests will be peformed for 
every triangle in the casting_mesh.  


# Swapping the contact meshes changes the resulting forces

The ray casting is only performed from the casting_mesh towards the 
target_mesh. Thus, a pressure map is only generated for the casting_mesh. 
A force vector is computed for each triangle in the casting_mesh using
Force = -normal*area*pressure, and the resultant force of
all triangle forces is applied to the body to which the casting_mesh is
attached. An equal and opposite force is applied to the body to which the
target_mesh is attached. The important ramification of this is that if the
casting_mesh and target_mesh are switched, the simulation results will NOT be
exactly the same. For best performance, the casting_mesh should be set to the
mesh that contains the smaller number of triangles.

As it is still useful to visualize the proximity and
pressure maps for the target_mesh, and in most situations the resultant force
from the target_mesh are very close to the mirrored casting_mesh resultant
force, there is a ModelingOption named "flip_meshes" that will cause the ray
casting to also be performed from the target_mesh to calculate triangle
proximity and pressure values. Note the applied contact force in this case is
still only that calculated for the casting_mesh, and the time needed for 
collision detection is approximately doubled. The pressure of the target
mesh follows target_pressure_method: by default ('force_transfer') the force
p * A of each casting triangle is transferred to the target triangle it
presses on (the target pressure is the sum of the transferred forces over the
target triangle area, so the force of the casting mesh is conserved; the
target proximity is still found by casting from the target mesh);
'ray_cast' computes the target pressure with the contact law from the target
proximity, as the original code did.

# Potential Pitfalls
\image html fig_Esrafilian2027ArticularContactForce_pitfalls.png width=600px

Case 1
The casting_mesh mesh has significant curvature and the material properties 
are set in a manner that results in a compliment contact where large 
interpenetrations with curvature may occur. In this scenario,
the distance along the normal ray from the casting_mesh to the target_mesh
may be unrealistically large, resulting in high contact pressures. If only 
one mesh has high curvature, then this mesh can be defined as the target_mesh
and the excessive proximity values are avoided. Another potential solution is
to ensure that the initial positions of the meshes are set so that there is 
minimal or no contact, thus as the simulation progresses the increasing 
contact pressures will prevent significant interpentration of the meshes. 

Case 2
Another pitfall of highly curved meshes is the potential for false contact 
detection as shown in the figure. Here, a triangle on the side of the patellar
cartilage will be incorrectly identified as in contact with the femur. This 
problem can be avoided by setting min_proximity and max_proximity properties
to values that limit the potential contact search area to feasible locations 
for your application. The min_proximity and max_proximity properties limit the 
search region for a contact triangle along the ray cast from the casting_mesh.
The min_proximity can be set to a negative value if you would like proximity 
maps for the out of contact triangles. For example, if you are visualizing 
kinematics measured with fluoroscopy and only have meshes of the bones, using 
a negative min_proximity enables the distance between the subcondral surfaces 
to be calculated for each triangle in the casting_mesh.

Case 3
To reduce the number of triangles in the Esrafilian2027ContactMesh and thus speed
up the collision detection, the meshes do not need to be closed surfaces
(water tight). However, this can cause issues if the initial positions of the 
meshes are set improperly or the positions of the meshes within a simulation 
progress to infeasible configurations. The figure depicts that the patella 
has been spun 180*, so if soft tissues pull the patella straight into the 
femur, no contact will be detected because the backside of the patella will 
collide with the femur. However, while the meshes do not need to be closed,
they can be closed to avoid this issue for applications such as simulating the
contact between a spinning ball bouncing on a surface.


# The pressure-depth relationship

The relationship between overlap depth and pressure can be either linear or
non-linear, depending on the value of the elastic_foundation_formulation
property. The implemented equations are those proposed in Bei and Fregly, Med
Eng Phys, 2004 [2]:

Linear:
\f[
   P = E\frac{(1-\nu)}{(1 + \nu)(1-2\nu)}\frac{d}{h}
\f]

Non-Linear:
\f[
  P = -E\frac{(1-\nu)}{(1 + \nu)(1-2\nu)}\ln{\left(1-\frac{d}{h}\right)}
\f]

Where:
 - \f$ P \f$: pressure
 - \f$ E \f$: elastic modulus
 - \f$ \nu \f$: Poisson's ratio
 - \f$ d \f$: depth of overlap
 - \f$ h \f$: height (i.e., thickness) of the elastic layer

# Material/mesh properties

The original Bei and Fregly formulation assumes that a rigid object is
contacting an object with a thin elastic layer. This assumption is appropriate
when modeling joint replacements where a metal component (rigid) contacts a
polyethylene component (elastic). To model cartilage-cartilage contact, this
approach requires that the two cartilage layers are lumped together into one
elastic layer, necessitating that a constant thickness, elastic modulus, and
Poisson's ratio is assumed for each contacting triangle pair. Thus the total
overlap depth is split equally between each triangle contact pair. As
cartilage-cartilage contact often involves articulations between cartilage
surfaces with varying thickness and material properties, the Bei and Fregly
approach was extended to accommodate variable properties. The
use_lumped_contact_model property controls whether the constant property or
variable property formulation is used. 

\image html fig_Esrafilian2027ArticularContactForce_lumped_model.png width=600px

The variable property formulation is described in Zevenbergen et al,
PLOS One, 2018 [5]. Here, the following system of four equations must be
solved to obtain the local overlap depth (proximity) and pressure for the
casting and target triangles.

\f[
 \begin{align}
  P_\mathrm{casting} &= f(E,\nu,h,d_\mathrm{casting}) \\
  P_\mathrm{target} &= f(E,\nu,h,d_\mathrm{target}) \\
  P_\mathrm{casting} &= P_\mathrm{target} \\
  d &= d_\mathrm{casting} + d_\mathrm{target}
  \end{align}
\f]

Here, the first two equations use the Bei and Fregly elastic foundation model
(linear or non-linear) to define the relationship between the local mesh
properties, local overlap depth and computed pressure. The third equation is a
force equilibrium, assuming that the force applied to a pair of contacting
triangles is equal and opposite. This formulation further assumes that the
triangles in contact have the same area. The fourth equation states that the
total overlap depth of the meshes (which is readily calculated) is the sum of
the local overlap depths of the two elastic layers in contact.

This system of equations can be solved analytically if the linear pressure-
depth relationship is used. If the non-linear relationship is used, the
system of equations is solved with a Newton iteration (a few iterations, started
at the linear solution, which converges monotonically).

The non-linear relationship is only defined for strains (overlap depth divided
by the layer thickness) below one: the pressure goes to infinity when the
overlap reaches the thickness. Above the strain max_strain of a layer (default
0.8) the pressure is therefore continued linearly with the slope it has at
max_strain. The pressure and the potential energy are then finite, continuous
and have a continuous derivative for any overlap, and the potential energy is
always the integral of the pressure over the depth. A strain above max_strain
is not physical for cartilage and usually means that the meshes are too deep in
each other, so a warning is shown once. The linear formulation is finite for any
overlap and does not use max_strain.

# Outputs

This component has some outputs such as triangle_proximity, triangle_pressure,
triangle_fluid_pressure and triangle_potential_energy that return a SimTK::Vector (size = number of 
triangles) with a value corresponding to each triangle face in the respective 
target or casting mesh.
The triangle_fluid_pressure is the fluid pressure of the surface layer of the
cartilage, u = a * p + b * <p>, with p the contact pressure of this contact and
<p> its area weighted mean over the triangles within 3 mm; the coefficients
depend on the tissue of the mesh and of the partner mesh, and the fluid
pressures of the contacts on one mesh add (see
Esrafilian2027ContactMesh::getFluidPressureCoefficients). It is zero for a
mesh without a fit (meniscus, bone).
The same holds for the other surface layer outputs: triangle_max_principal_stress
[Pa], triangle_fibril_strain [%] and triangle_max_shear_strain [%] are the
surface layer of the cartilage computed from the pressure smoothed over 3 mm,
the pressure curvature, the thickness, the overlap and the distance to the
edge of the contact (Esrafilian2027ContactMesh::calcSurfaceLayerResponse; the
constants are in the table of getSurfaceLayerConstants, for the tibia with a
femur partner, the patella with a femur partner and the femur with a tibia
or patella partner). They are not additive: where two contacts load one mesh
the results files show the largest of the values, not their sum (the
pressure and the fluid pressure are added). All are zero where the smoothed pressure is below 0.05 MPa. Like the
other target outputs they need the modeling option flip_meshes.
There are also "summary" outputs that return values associated with the entire 
mesh such as contact area, mean/max proximity/pressure, center of
proximity/pressure etc. Finally, there are regional summary outputs which
return a SimTK::Vector (size = number of regions of the mesh). Here, the
entries in the vector reflect the summary metrics corresponding to the subset
of mesh triangles located in each anatomical region. The regions and their
names (Esrafilian2027ContactMesh::getRegionalNames()) depend on the bone the mesh is
attached to (taken from the mesh name, the frame it is attached to, or the mesh
file name) and assume the mesh is expressed in the knee frame (x anterior,
y proximal, z lateral for a right knee, origin at the knee joint center):

- tibia: medial/lateral (z), each divided in an inner (towards the midline) and
  outer half of its z range, each divided in thirds of its anterior-posterior
  range (anterior, central, posterior), 12 regions (e.g. medial_inner_anterior).
  Followed by 10 regions that overlap them (medial_central_disc,
  medial_anterior_sector, _posterior_, _internal_, _external_ and the same for
  lateral): a central
  ellipse (40% of the compartment extent) and four sectors cut by the diagonals
  of the compartment extent, 22 regions in total.
- femur: medial/lateral (z), each divided by the sagittal plane angle from +y
  towards posterior (0-135 posterior, 135-225 central, 225-360 anterior), each
  divided in an inner (towards the midline) and outer half of the z range found
  at that angle (5 degree bins), 12 regions (e.g. medial_inner_anterior).
- patella: medial/lateral (z), each divided in thirds of its proximal-distal
  range (proximal, central, distal), 6 regions.
- meniscus: angle in the transverse plane about the center of the meniscus, in
  three 120 degree slices (anterior, central, posterior), 3 regions.
- any other mesh: the half spaces [-x, +x, -y, +y, -z, +z] of the local mesh
  coordinate system (x_negative, x_positive, ...), 6 regions.

The regional columns of the report (e.g. in the ForceReporter .mot file) and the
regional datasets of the JointMechanicsTool h5 file are named with the region
names, such as contact_force_medial_anterior_x.

All outputs are reported in the local mesh reference frame (ie the reference
frame of the mesh_file. The ContactForce and ContactMoment outputs are 
expressed in this frame and calculated at the origin of this frame.). 

# References

   [1] Smith, C. R., Won Choi, K., Negrut, D., & Thelen, D. G. (2018).
       Efficient computation of cartilage contact pressures within dynamic
       simulations of movement. Computer Methods in Biomechanics and
       Biomedical Engineering: Imaging & Visualization, 6(5), 491-498.

   [2] Bei, Y., & Fregly, B. J. (2004). Multibody dynamic simulation of knee
       contact mechanics. Medical engineering & physics, 26(9), 777-789.

   [3] Volokh, K. Y., Chao, E. Y. S., & Armand, M. (2007). On foundations of
       discrete element analysis of contact in diarthrodial joints. Molecular
       & cellular biomechanics: MCB, 4(2), 67.

   [4] Abraham, C. L., Maas, S. A., Weiss, J. A., Ellis, B. J., Peters, C.
       L., & Anderson, A. E. (2013). A new discrete element analysis method
       for predicting hip joint contact stresses. Journal of biomechanics,
       46(6), 1121-1127.

   [5] Zevenbergen, L., Smith, C. R., Van Rossom, S., Thelen, D. G., Famaey,
       N., Vander Sloten, J., & Jonkers, I. (2018). Cartilage defect location
       and stiffness predispose the tibiofemoral joint to aberrant loading
       conditions during stance phase of gait. PloS one, 13(10), e0205842.
*/
class OSIMPLUGIN_API Esrafilian2027ArticularContactForce : public Force {
    OpenSim_DECLARE_CONCRETE_OBJECT(Esrafilian2027ArticularContactForce, Force)

    struct ContactStats;
    struct DistanceFieldCache;
    struct PoseMemo;

public:
    //=========================================================================
    // PROPERTIES
    //=========================================================================
    OpenSim_DECLARE_PROPERTY(min_proximity, double, "The minimum proximity "
        "that is valid between contacting meshes to limit the search distance "
        "along the casting_mesh normal ray used for collision detection. Note "
        "this can be negative if proximity maps should include triangles that "
        "are not in contact."
        "Default value set to 0.0 meters.")

    OpenSim_DECLARE_PROPERTY(max_proximity, double, "The maximum proximity "
        "that is valid between contacting meshes to limit the search distance "
        "along the casting_mesh normal ray used for collision detection."
        "Default value set to 0.01 meters.")

    OpenSim_DECLARE_PROPERTY(elastic_foundation_formulation, std::string,
        "Formulation for depth-pressure relationship: "
        "'linear', 'nonlinear' or 'frpve'. "
        "'frpve' is a non-local layer law fitted to a fibril-reinforced "
        "poroviscoelastic (FRPVE) finite element cartilage model: the "
        "pressure in a triangle also depends on its neighbors, so load "
        "spreads inside the layer. It uses the frpve_modulus and "
        "frpve_shear_modulus of the two Esrafilian2027ContactMeshes and ignores "
        "elastic_modulus, poissons_ratio and use_lumped_contact_model. "
        "Default value set to 'nonlinear'.")

    OpenSim_DECLARE_PROPERTY(use_lumped_contact_model, bool,
        "Combine the thickness and the average material properties between "
        "the Esrafilian2027ContactMeshes for both meshes and use Bei & Fregly 2003 "
        "lumped parameter Elastic Foundation model.")

    OpenSim_DECLARE_PROPERTY(max_strain, double,
        "The nonlinear elastic foundation formulation is only defined for "
        "strains (overlap depth divided by layer thickness) below 1. Above "
        "this strain of a layer, the pressure is continued linearly with the "
        "slope it has at max_strain, so the pressure and the potential energy "
        "stay finite, continuous and smooth for any overlap. Not used by the "
        "linear formulation. Default value set to 0.8.")

    OpenSim_DECLARE_PROPERTY(frpve_warm_start, bool,
        "'frpve' formulation: start the pressure solve from the pressures of "
        "the last solve (faster; the result is the same within the tolerance "
        "of the solve). Set it to false if a simulation stalls. It is not "
        "used for a contact on a beam meniscus. The COMAK tools set it from "
        "their own frpve_warm_start. Default: true.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_modulus, double,
        "Formulation 'frpve' only: layer modulus [Pa] used for BOTH meshes of "
        "this contact, in place of the frpve_modulus of the two "
        "Esrafilian2027ContactMesh components. Lets two contacts that share a "
        "mesh (the femoral cartilage in the tibiofemoral and patellofemoral "
        "contacts) use different values. Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_shear_modulus, double,
        "Formulation 'frpve' only: layer shear modulus [Pa] (in-plane "
        "spreading of the pressure) used for BOTH meshes of this contact, in "
        "place of the frpve_shear_modulus of the two mesh components. "
        "Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_casting_modulus, double,
        "Formulation 'frpve' only: layer modulus [Pa] of the CASTING mesh in "
        "this contact only. Replaces the value of the mesh component and, for "
        "this side, the contact-wide frpve_modulus. Lets a mesh that takes "
        "part in two contacts have its own effective value in each (for "
        "example the femoral cartilage against the tibia and against the "
        "patella). Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_casting_shear_modulus, double,
        "Formulation 'frpve' only: layer shear modulus [Pa] of the CASTING "
        "mesh in this contact only (see frpve_casting_modulus). "
        "Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_casting_spreading_exponent, double,
        "Formulation 'frpve' only: spreading exponent m of the CASTING mesh in "
        "this contact only (see frpve_casting_modulus). Not set by default.")

    OpenSim_DECLARE_PROPERTY(frpve_thickness_exponent, double,
        "Formulation 'frpve' only: exponent b of the thickness in the normal "
        "compliance of the layers of this contact. The compliance of a layer "
        "is h_eff / K with h_eff = h_ref (h / h_ref)^b. b = 1 (default): "
        "proportional to the thickness (a uniformly strained layer). b = 0: "
        "independent of the thickness, as the finite element knee models "
        "show for the pressure at a given overclosure. The in-plane "
        "spreading keeps the real thickness.")

    OpenSim_DECLARE_PROPERTY(frpve_spreading_thickness_exponent, double,
        "Formulation 'frpve' only: exponent g of the thickness in the in-plane "
        "spreading coefficient of the layers of this contact: h_ref^3 "
        "(h / h_ref)^g / G instead of h^3 / G. g = 3 (default) is the "
        "earlier law. The spreading grows with the cube of the thickness, "
        "much faster than the finite element pressure maps show; smaller g "
        "reduces the difference between thick and thin layers.")

    OpenSim_DECLARE_PROPERTY(frpve_reference_thickness, double,
        "Formulation 'frpve' only: reference thickness h_ref (m) of "
        "frpve_thickness_exponent; the modulus K is the one of a layer of "
        "this thickness. Default 0.002.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_stiffening_onset, double,
        "Formulation 'frpve' only: strain e0 of the strain stiffening of the "
        "layers of this contact (frpve_stiffening_exponent of the meshes, or "
        "of this contact). The compliance of a layer is divided by "
        "(1 + (e / e0)^q)^(s / q), with e the local overlap depth divided by "
        "the summed thickness of the two layers. Below e0 the layer stays "
        "nearly linear, well above it the stiffness grows as (e / e0)^s. "
        "Not given: the fitted value of the pair of tissues of the two "
        "meshes in the source code "
        "(Esrafilian2027ContactMesh::getFrpveContactStiffening(): tibia - "
        "femur and patella - femur have their own values; any other pair "
        "0.1, with frpve_stiffening_sharpness 1 the form (1 + e / 0.1)^s of "
        "earlier versions).")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_stiffening_sharpness, double,
        "Formulation 'frpve' only: exponent q of the transition of the strain "
        "stiffening around frpve_stiffening_onset. q = 1: gradual from zero "
        "strain; larger q: the layer stays linear until close to the onset "
        "and then stiffens. Not given: the fitted value of the pair of "
        "tissues (see frpve_stiffening_onset; 1 for a pair without a fitted "
        "value).")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_casting_stiffening_exponent, double,
        "Formulation 'frpve' only: strain stiffening exponent s of the "
        "CASTING mesh in this contact only (see frpve_stiffening_exponent of "
        "the mesh). Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_target_stiffening_exponent, double,
        "Formulation 'frpve' only: strain stiffening exponent s of the "
        "TARGET mesh in this contact only (see frpve_stiffening_exponent of "
        "the mesh). Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_target_modulus, double,
        "Formulation 'frpve' only: layer modulus [Pa] of the TARGET mesh in "
        "this contact only (see frpve_casting_modulus). Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_target_shear_modulus, double,
        "Formulation 'frpve' only: layer shear modulus [Pa] of the TARGET "
        "mesh in this contact only (see frpve_casting_modulus). "
        "Not set by default.")

    OpenSim_DECLARE_OPTIONAL_PROPERTY(frpve_target_spreading_exponent, double,
        "Formulation 'frpve' only: spreading exponent m of the TARGET mesh in "
        "this contact only (see frpve_casting_modulus). Not set by default.")

    OpenSim_DECLARE_PROPERTY(target_pressure_method, std::string,
        "How the pressure of the TARGET mesh is found (flip_meshes): "
        "'force_transfer' (the force p A of every casting triangle is "
        "added to the target triangle that it presses on, the pressure of a "
        "target triangle is the sum of these forces over its area: the force "
        "of the casting mesh is conserved; no second collision pass for the "
        "pressure) or 'ray_cast' (the target mesh is cast onto the casting "
        "mesh like the casting mesh onto the target mesh, the original "
        "method). Default value set to 'force_transfer'.")

    OpenSim_DECLARE_PROPERTY(target_transfer_subdivision, int,
        "'force_transfer' only: each casting triangle is split in n x n equal "
        "sub-triangles (n = this value, 1 to 8) and the force of each one "
        "(1 / n^2 of the triangle) goes to the target triangle that a ray "
        "along the casting triangle normal from its center hits (nearest hit "
        "within 6 mm in either direction; a point whose ray misses uses the "
        "target triangle of its contact, else the nearest target triangle "
        "center within 1.5 mm). 1: one point per casting triangle. Default "
        "value set to 2.")

    OpenSim_DECLARE_PROPERTY(contact_method, std::string,
        "How the overlap of the meshes is found: 'distance_field' (the depth "
        "of the casting triangle centers below the target surface is read "
        "from a signed distance grid of the target mesh, and the force acts "
        "along the gradient of that field) or 'ray_cast' (a ray along the "
        "casting triangle normal, the original method). The distance field "
        "has no dependence on the casting normals and no ray misses, and "
        "works with open and closed target meshes. Default value set to "
        "'distance_field'.")

    OpenSim_DECLARE_PROPERTY(field_voxel_size, double,
        "Grid spacing in meters of the signed distance grid used by "
        "contact_method 'distance_field'. Smaller is more accurate but needs "
        "more memory and time to build (cubic). Default value set to 0.001.")

    OpenSim_DECLARE_PROPERTY(field_edge_taper_width, double,
        "Width in meters of the smooth fade-out of the contact at a free edge "
        "of the target mesh, used by contact_method 'distance_field': the "
        "depth of a casting triangle is multiplied by a weight that goes "
        "smoothly from 1 (this far or more from the edge) to 0 (at the edge). "
        "Without it, a triangle that slides off the edge of the cartilage "
        "loses its force abruptly, which makes the integrator fail. 0 turns "
        "the fade off. Default value set to 0.003.")

    OpenSim_DECLARE_PROPERTY(field_grid_snap, bool,
        "If true, the nodes of the signed distance grid used by "
        "contact_method 'distance_field' are placed at integer multiples of "
        "field_voxel_size in the frame of the target mesh (instead of "
        "starting at the bounding box of the mesh). The grid of a mirrored "
        "mesh (z -> -z) is then the mirror of the original grid, so two "
        "limbs that are exact mirrors of each other give identical contact "
        "results. If false, the grid starts at the bounding box of the mesh "
        "minus a margin (the behavior before this property existed; the "
        "result depends on the phase of the grid relative to the mesh, by "
        "about 0.5 percent of the force). Default value set to true.")

    //=========================================================================
    // Connectors
    //=========================================================================
    OpenSim_DECLARE_SOCKET(target_mesh, Esrafilian2027ContactMesh,
        "Target mesh for collision detection.")

    OpenSim_DECLARE_SOCKET(casting_mesh, Esrafilian2027ContactMesh,
        "Ray casting mesh for collision detection.")


    //=========================================================================
    // OUTPUTS
    //=========================================================================
    // number of colliding triangles
    OpenSim_DECLARE_OUTPUT(target_num_contacting_triangles, int,
        getTargetNumContactingTriangles, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_num_contacting_triangles, int,
        getCastingNumContactingTriangles, SimTK::Stage::Dynamics)

    // tri proximity
    OpenSim_DECLARE_OUTPUT(target_triangle_proximity, SimTK::Vector,
        getTargetTriangleProximity, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_triangle_proximity, SimTK::Vector,
        getCastingTriangleProximity, SimTK::Stage::Position)

    // tri pressure
    OpenSim_DECLARE_OUTPUT(target_triangle_pressure, SimTK::Vector,
        getTargetTrianglePressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_triangle_pressure, SimTK::Vector,
        getCastingTrianglePressure, SimTK::Stage::Dynamics)

    // tri fluid pressure of the surface layer [Pa] (u = a * p + b * <p>, see
    // Esrafilian2027ContactMesh::getFluidPressureCoefficients); zero for a
    // mesh without a fit (meniscus, bone)
    OpenSim_DECLARE_OUTPUT(target_triangle_fluid_pressure, SimTK::Vector,
        getTargetTriangleFluidPressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_triangle_fluid_pressure, SimTK::Vector,
        getCastingTriangleFluidPressure, SimTK::Stage::Dynamics)

    // tri surface layer of the cartilage: max principal stress [MPa],
    // fibril strain [-], max shear strain [-] (see
    // Esrafilian2027ContactMesh::calcSurfaceLayerResponse)
    OpenSim_DECLARE_OUTPUT(target_triangle_max_principal_stress, SimTK::Vector,
        getTargetTriangleMaxPrincipalStress, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_triangle_max_principal_stress, SimTK::Vector,
        getCastingTriangleMaxPrincipalStress, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(target_triangle_fibril_strain, SimTK::Vector,
        getTargetTriangleFibrilStrain, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_triangle_fibril_strain, SimTK::Vector,
        getCastingTriangleFibrilStrain, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(target_triangle_max_shear_strain, SimTK::Vector,
        getTargetTriangleMaxShearStrain, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_triangle_max_shear_strain, SimTK::Vector,
        getCastingTriangleMaxShearStrain, SimTK::Stage::Dynamics)

    // tri potential energy
    OpenSim_DECLARE_OUTPUT(target_triangle_potential_energy, SimTK::Vector,
        getTargetTrianglePotentialEnergy, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_triangle_potential_energy, SimTK::Vector,
        getCastingTrianglePotentialEnergy, SimTK::Stage::Dynamics)

    // contact area
    OpenSim_DECLARE_OUTPUT(target_total_contact_area, double,
        getTargetTotalContactArea, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_total_contact_area, double,
        getCastingTotalContactArea, SimTK::Stage::Position)

    OpenSim_DECLARE_OUTPUT(target_regional_contact_area, SimTK::Vector,
        getTargetRegionalContactArea, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_regional_contact_area, SimTK::Vector,
        getCastingRegionalContactArea, SimTK::Stage::Position)

    // mean proximity
    OpenSim_DECLARE_OUTPUT(target_total_mean_proximity, double,
        getTargetTotalMeanProximity, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_total_mean_proximity, double,
        getCastingTotalMeanProximity, SimTK::Stage::Position)

    OpenSim_DECLARE_OUTPUT(target_regional_mean_proximity, SimTK::Vector,
        getTargetRegionalMeanProximity, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_regional_mean_proximity, SimTK::Vector,
        getCastingRegionalMeanProximity, SimTK::Stage::Position)

    // max proximity
    OpenSim_DECLARE_OUTPUT(target_total_max_proximity, double,
        getTargetTotalMaxProximity, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_total_max_proximity, double,
        getCastingTotalMaxProximity, SimTK::Stage::Position)

    OpenSim_DECLARE_OUTPUT(target_regional_max_proximity, SimTK::Vector,
        getTargetRegionalMaxProximity, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_regional_max_proximity, SimTK::Vector,
        getCastingRegionalMaxProximity, SimTK::Stage::Position)

    // mean pressure
    OpenSim_DECLARE_OUTPUT(target_total_mean_pressure, double,
        getTargetTotalMeanPressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_total_mean_pressure, double,
        getCastingTotalMeanPressure, SimTK::Stage::Dynamics)

    OpenSim_DECLARE_OUTPUT(target_regional_mean_pressure, SimTK::Vector,
        getTargetRegionalMeanPressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_regional_mean_pressure, SimTK::Vector,
        getCastingRegionalMeanPressure, SimTK::Stage::Dynamics)

    // max pressure
    OpenSim_DECLARE_OUTPUT(target_total_max_pressure, double,
        getTargetTotalMaxPressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_total_max_pressure, double,
        getCastingTotalMaxPressure, SimTK::Stage::Dynamics)

    OpenSim_DECLARE_OUTPUT(target_regional_max_pressure, SimTK::Vector,
        getTargetRegionalMaxPressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_regional_max_pressure, SimTK::Vector,
        getCastingRegionalMaxPressure, SimTK::Stage::Dynamics)

    // center of proximity
    OpenSim_DECLARE_OUTPUT(target_total_center_of_proximity, SimTK::Vec3,
        getTargetTotalCenterOfProximity, SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_total_center_of_proximity, SimTK::Vec3,
        getCastingTotalCenterOfProximity, SimTK::Stage::Position)

    OpenSim_DECLARE_OUTPUT(target_regional_center_of_proximity,
        SimTK::Vector_<SimTK::Vec3>, getTargetRegionalCenterOfProximity,
        SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(casting_regional_center_of_proximity,
        SimTK::Vector_<SimTK::Vec3>, getCastingRegionalCenterOfProximity,
        SimTK::Stage::Position)

    // center of pressure
    OpenSim_DECLARE_OUTPUT(target_total_center_of_pressure, SimTK::Vec3,
        getTargetTotalCenterOfPressure, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_total_center_of_pressure, SimTK::Vec3,
        getCastingTotalCenterOfPressure, SimTK::Stage::Dynamics)

    OpenSim_DECLARE_OUTPUT(target_regional_center_of_pressure,
        SimTK::Vector_<SimTK::Vec3>, getTargetRegionalCenterOfPressure,
        SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_regional_center_of_pressure,
        SimTK::Vector_<SimTK::Vec3>, getCastingRegionalCenterOfPressure,
        SimTK::Stage::Dynamics)

    // contact force
    OpenSim_DECLARE_OUTPUT(target_total_contact_force, SimTK::Vec3,
        getTargetTotalContactForce, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_total_contact_force, SimTK::Vec3,
        getCastingTotalContactForce, SimTK::Stage::Dynamics)

    OpenSim_DECLARE_OUTPUT(target_regional_contact_force,
        SimTK::Vector_<SimTK::Vec3>, getTargetRegionalContactForce,
        SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_regional_contact_force,
        SimTK::Vector_<SimTK::Vec3>, getCastingRegionalContactForce,
        SimTK::Stage::Dynamics)

    // contact moment
    OpenSim_DECLARE_OUTPUT(target_total_contact_moment, SimTK::Vec3,
        getTargetTotalContactMoment, SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_total_contact_moment, SimTK::Vec3,
        getCastingTotalContactMoment, SimTK::Stage::Dynamics)

    OpenSim_DECLARE_OUTPUT(target_regional_contact_moment,
        SimTK::Vector_<SimTK::Vec3>, getTargetRegionalContactMoment,
        SimTK::Stage::Dynamics)
    OpenSim_DECLARE_OUTPUT(casting_regional_contact_moment,
        SimTK::Vector_<SimTK::Vec3>, getCastingRegionalContactMoment,
        SimTK::Stage::Dynamics)

    //=========================================================================
    // METHODS
    //=========================================================================

    Esrafilian2027ArticularContactForce();

    Esrafilian2027ArticularContactForce(const std::string& name,
        Esrafilian2027ContactMesh& target_mesh, Esrafilian2027ContactMesh& casting_mesh);

public:

    //-------------------------------------------------------------------------
    // Output Methods
    //-------------------------------------------------------------------------

    //number of contacting triangles
    int getTargetNumContactingTriangles(const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_target_num_contacting_trianglesCV);
    }

    int getCastingNumContactingTriangles(const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_casting_num_contacting_trianglesCV);
    }

    //tri proximity
    SimTK::Vector getTargetTriangleProximity(const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_target_triangle_proximityCV);
    }
    SimTK::Vector getCastingTriangleProximity(const SimTK::State& state) const {
        return getCacheVariableValue
            (state, this->_casting_triangle_proximityCV);
    }

    //tri pressure
    SimTK::Vector getTargetTrianglePressure(const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_target_triangle_pressureCV);
    }
    SimTK::Vector getCastingTrianglePressure(const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_casting_triangle_pressureCV);
    }

    //tri fluid pressure (computed on request from the triangle pressure)
    // (the fluid pressure and the surface layer quantities are calibrated for
    // the 'frpve' contact only: a 'linear' or 'nonlinear' contact has no such
    // outputs, they are zero and are not evaluated)
    SimTK::Vector getTargetTriangleFluidPressure(const SimTK::State& state) const {
        if (get_elastic_foundation_formulation() != "frpve") {
            return SimTK::Vector(getConnectee<Esrafilian2027ContactMesh>(
                "target_mesh").getTriangleAreas().size(), 0.0);
        }
        return getConnectee<Esrafilian2027ContactMesh>("target_mesh").
            calcFluidPressure(getConnectee<Esrafilian2027ContactMesh>(
                "casting_mesh").getFrpveTissue(),
                getTargetTrianglePressure(state));
    }
    SimTK::Vector getCastingTriangleFluidPressure(const SimTK::State& state) const {
        if (get_elastic_foundation_formulation() != "frpve") {
            return SimTK::Vector(getConnectee<Esrafilian2027ContactMesh>(
                "casting_mesh").getTriangleAreas().size(), 0.0);
        }
        return getConnectee<Esrafilian2027ContactMesh>("casting_mesh").
            calcFluidPressure(getConnectee<Esrafilian2027ContactMesh>(
                "target_mesh").getFrpveTissue(),
                getCastingTrianglePressure(state));
    }

    //tri surface layer (computed on request, all three together)
    SimTK::Vector getTargetTriangleMaxPrincipalStress(
        const SimTK::State& state) const {
        return calcSurfaceLayer(state, false).max_principal_stress;
    }
    SimTK::Vector getCastingTriangleMaxPrincipalStress(
        const SimTK::State& state) const {
        return calcSurfaceLayer(state, true).max_principal_stress;
    }
    SimTK::Vector getTargetTriangleFibrilStrain(
        const SimTK::State& state) const {
        return calcSurfaceLayer(state, false).fibril_strain;
    }
    SimTK::Vector getCastingTriangleFibrilStrain(
        const SimTK::State& state) const {
        return calcSurfaceLayer(state, true).fibril_strain;
    }
    SimTK::Vector getTargetTriangleMaxShearStrain(
        const SimTK::State& state) const {
        return calcSurfaceLayer(state, false).max_shear_strain;
    }
    SimTK::Vector getCastingTriangleMaxShearStrain(
        const SimTK::State& state) const {
        return calcSurfaceLayer(state, true).max_shear_strain;
    }

    //tri potential energy
    SimTK::Vector getTargetTrianglePotentialEnergy(
        const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_target_triangle_potential_energyCV);
    }
    SimTK::Vector getCastingTrianglePotentialEnergy(
        const SimTK::State& state) const {
        return this->getCacheVariableValue
            (state, this->_casting_triangle_potential_energyCV);
    }

    //Lazy computed outputs

    //contact_area
    double getTargetTotalContactArea(const SimTK::State& state) const {
        if (!this->isCacheVariableValid(state, this->_target_total_contact_areaCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_contact_areaCV);
    }

    double getCastingTotalContactArea(const SimTK::State& state) const {
        if (!this->isCacheVariableValid(state, this->_casting_total_contact_areaCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_contact_areaCV);
    }

    SimTK::Vector getTargetRegionalContactArea(
        const SimTK::State& state) const {
        
        if (!this->isCacheVariableValid(state, this->_target_regional_contact_areaCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_contact_areaCV);
    }

    SimTK::Vector getCastingRegionalContactArea(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_contact_areaCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_contact_areaCV);
    }

    //mean proximity
    double getTargetTotalMeanProximity(const SimTK::State& state) const {
        
        if (!this->isCacheVariableValid(state, this->_target_total_mean_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_mean_proximityCV);
    }

    double getCastingTotalMeanProximity(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_mean_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_mean_proximityCV);
    }

    SimTK::Vector getTargetRegionalMeanProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_regional_mean_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_mean_proximityCV);
    }

    SimTK::Vector getCastingRegionalMeanProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_mean_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_mean_proximityCV);
    }

    //max proximity
    double getTargetTotalMaxProximity(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_max_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_max_proximityCV);
    }

    double getCastingTotalMaxProximity(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_max_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_max_proximityCV);
    }

    SimTK::Vector getTargetRegionalMaxProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_regional_max_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_max_proximityCV);
    }

    SimTK::Vector getCastingRegionalMaxProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_max_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_max_proximityCV);
    }

    //mean pressure
    double getTargetTotalMeanPressure(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_mean_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_mean_pressureCV);
    }

    double getCastingTotalMeanPressure(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_mean_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_mean_pressureCV);
    }

    SimTK::Vector getTargetRegionalMeanPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_mean_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_mean_pressureCV);
    }

    SimTK::Vector getCastingRegionalMeanPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_mean_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_mean_pressureCV);
    }

    //max pressure
    double getTargetTotalMaxPressure(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_max_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_max_pressureCV);
    }

    double getCastingTotalMaxPressure(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_max_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_max_pressureCV);
    }

    SimTK::Vector getTargetRegionalMaxPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_regional_max_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_max_pressureCV);
    }

    SimTK::Vector getCastingRegionalMaxPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_max_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_max_pressureCV);
    }

    //center of proximity
    SimTK::Vec3 getTargetTotalCenterOfProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_center_of_proximityCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_center_of_proximityCV);
    }

    SimTK::Vec3 getCastingTotalCenterOfProximity(
        const SimTK::State& state) const {
        
        if (!this->isCacheVariableValid(state, this->_target_total_center_of_proximityCV)) {
            realizeContactMetricCaches(state);
        }
        
        return this->getCacheVariableValue
            (state, this->_casting_total_center_of_proximityCV);
    }

    SimTK::Vector_<SimTK::Vec3> getTargetRegionalCenterOfProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, 
            this->_target_regional_center_of_proximityCV)) {

            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_center_of_proximityCV);
    }

    SimTK::Vector_<SimTK::Vec3> getCastingRegionalCenterOfProximity(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, 
            this->_casting_regional_center_of_proximityCV)) {

            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_center_of_proximityCV);
    }

    //center of pressure
    SimTK::Vec3 getTargetTotalCenterOfPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_center_of_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_center_of_pressureCV);
    }

    SimTK::Vec3 getCastingTotalCenterOfPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_center_of_pressureCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_center_of_pressureCV);
    }

    SimTK::Vector_<SimTK::Vec3> getTargetRegionalCenterOfPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, 
            this->_target_regional_center_of_pressureCV)) {

            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_center_of_pressureCV);
    }

    SimTK::Vector_<SimTK::Vec3> getCastingRegionalCenterOfPressure(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, 
            this->_casting_regional_center_of_pressureCV)) {

            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_center_of_pressureCV);
    }

    //contact force
    SimTK::Vec3 getTargetTotalContactForce(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_contact_forceCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_contact_forceCV);
    }

    SimTK::Vec3 getCastingTotalContactForce(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_contact_forceCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_contact_forceCV);
    }

    SimTK::Vector_<SimTK::Vec3> getTargetRegionalContactForce(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_regional_contact_forceCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_contact_forceCV);
    }

    SimTK::Vector_<SimTK::Vec3> getCastingRegionalContactForce(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_contact_forceCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_contact_forceCV);
    }

    //contact moment
    SimTK::Vec3 getTargetTotalContactMoment(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_total_contact_momentCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_total_contact_momentCV);
    }

    SimTK::Vec3 getCastingTotalContactMoment(const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_total_contact_momentCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_total_contact_momentCV);
    }

    SimTK::Vector_<SimTK::Vec3> getTargetRegionalContactMoment(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_target_regional_contact_momentCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_target_regional_contact_momentCV);
    }

    SimTK::Vector_<SimTK::Vec3> getCastingRegionalContactMoment(
        const SimTK::State& state) const {

        if (!this->isCacheVariableValid(state, this->_casting_regional_contact_momentCV)) {
            realizeContactMetricCaches(state);
        }

        return this->getCacheVariableValue
            (state, this->_casting_regional_contact_momentCV);
    }

    // END Lazy outputs

    double computePotentialEnergy(
        const SimTK::State& state) const override;

    void computeForce(const SimTK::State& state,
        SimTK::Vector_<SimTK::SpatialVec>& bodyForces,
        SimTK::Vector& generalizedForces) const override;

    OpenSim::Array<double> getRecordValues(const SimTK::State& s) const override;
    OpenSim::Array<std::string> getRecordLabels() const override;

protected:
    void extendAddToSystem(SimTK::MultibodySystem& system) const override;

    // Forgets the beam meniscus: a copy of the force holds the pointer of the
    // original. The meniscus that deforms this contact sets it again in its
    // own extendAddToSystem(), which runs after the connections.
    void extendConnectToModel(Model& model) override;

    // Throws InvalidPropertyValue for an unknown elastic_foundation_formulation
    // or a max_strain outside (0, 1)
    void checkPropertyValues() const;

    void computeMeshProximity(const SimTK::State& state,
        const Esrafilian2027ContactMesh& casting_mesh,
        const Esrafilian2027ContactMesh& target_mesh,
        const std::string& cache_mesh_name) const;

    void computeMeshProximity(const SimTK::State& state,
        const Esrafilian2027ContactMesh& casting_mesh,
        const Esrafilian2027ContactMesh& target_mesh,
        const std::string& cache_mesh_name,
        SimTK::Vector& triangle_proximity) const;

    void computeMeshDynamics(const SimTK::State& state,
        const Esrafilian2027ContactMesh& casting_mesh,
        const Esrafilian2027ContactMesh& target_mesh) const;

    void computeMeshDynamics(const SimTK::State& state,
        const Esrafilian2027ContactMesh& casting_mesh,
        const Esrafilian2027ContactMesh& target_mesh,
        SimTK::Vector_<SimTK::Vec3>& triangle_force,
        SimTK::Vector& triangle_pressure,SimTK::Vector& triangle_energy) const;

    /** Pressure and potential energy of all casting triangles for the
    'frpve' formulation. Solves, on the triangles in contact,
        (hC/KC + hT/KT) p - div( (hC^3/GC + hT^3/GT)/3 grad p ) = proximity
    with p >= 0 and p = 0 outside the contact, where h is the layer
    thickness, K the frpve_modulus and G the frpve_shear_modulus of the
    casting (C) and target (T) mesh. */
    void computeTrianglePressure(
        const Esrafilian2027ContactMesh& casting_mesh,
        const Esrafilian2027ContactMesh& target_mesh,
        const SimTK::Vector& triangle_proximity,
        const std::vector<int>& target_tri,
        SimTK::Vector& triangle_pressure,
        SimTK::Vector& triangle_energy,
        const std::vector<double>* target_thickness = nullptr) const;

    /** min_proximity used by the collision detection: the property, or at
    most -2 mm (a gap) for the 'frpve' formulation. */
    double getMinProximityUsed() const;

    void computeFrpvePressure(const Esrafilian2027ContactMesh& casting_mesh,
        const Esrafilian2027ContactMesh& target_mesh,
        const SimTK::Vector& triangle_proximity,
        const std::vector<int>& target_tri,
        SimTK::Vector& triangle_pressure,
        SimTK::Vector& triangle_energy,
        const std::vector<std::vector<double>>* d_proximity = nullptr,
        std::vector<std::vector<double>>* d_pressure = nullptr,
        const std::vector<double>* target_thickness = nullptr) const;

    SimTK::Vec3 computeContactForceVector(
        double pressure, double area, SimTK::Vec3 normal) const;

    SimTK::Vec3 computeContactMomentVector(
        double pressure, double area, SimTK::Vec3 normal,
        SimTK::Vec3 center) const;

    ContactStats computeContactStats(const Esrafilian2027ContactMesh& mesh,
        const SimTK::Vector& total_triangle_proximity,
        const SimTK::Vector& total_triangle_pressure,
        const std::vector<int>& triIndices) const;

    void realizeContactMetricCaches(const SimTK::State& state) const;
    
    //void computeRegionalContactStats(const SimTK::State& state) const;

public:
    /** Check the contact settings of a model before a tool runs: 'frpve'
    and the beam meniscus model need contact_method 'distance_field'. Writes
    one clear error line per problem to the log and returns false, so that
    the tool can stop cleanly instead of failing with an exception later. */
    static bool checkModelContactSettings(const Model& model,
        const std::string& tool_name);

    /** The message for 'frpve' with a contact_method other than
    'distance_field'. */
    static std::string frpveRayCastMessage(const std::string& contact_name);

    /** Contact of the casting mesh for given positions of its triangle
    centers (casting mesh frame), without using or changing the cache of the
    state: proximity [m], pressure [Pa] and the force on each casting triangle
    [N, casting mesh frame]. Only for contact_method 'distance_field'. Used by
    Esrafilian2027BeamMeniscus to find the shape of a deformable meniscus. */
    /** (Optional tangent of computeCastingContactAtCenters(): for every
    field d_center[k] of changes of the triangle centers [casting mesh
    frame], d_force[k] gets the change of the triangle forces to first
    order. It is the exact derivative of the 'frpve' pressure solve (the
    linear system of the triangles that press, solved once more per field)
    with the depth changing along the contact normal; the changes of the
    normal and of the fade-out at a free edge are left out. d_force stays
    empty for another formulation.) */
    void computeCastingContactAtCenters(const SimTK::State& state,
        const SimTK::Vector_<SimTK::Vec3>& triangle_center,
        SimTK::Vector& triangle_proximity,
        SimTK::Vector& triangle_pressure,
        SimTK::Vector_<SimTK::Vec3>& triangle_force,
        const std::vector<SimTK::Vector_<SimTK::Vec3>>* d_center = nullptr,
        std::vector<SimTK::Vector_<SimTK::Vec3>>* d_force = nullptr) const;

    /** Triangle centers of the casting mesh [casting mesh frame]: those of
    the mesh, moved by the deformation if the casting mesh is a surface of a
    beam meniscus. */
    SimTK::Vector_<SimTK::Vec3> getCastingTriangleCenters(
        const SimTK::State& state) const;

    /** Called by Esrafilian2027BeamMeniscus when the model is connected:
    the meniscus that deforms the casting mesh (nullptr = rigid). */
    void setCastingMeshDeformer(const Esrafilian2027BeamMeniscus* meniscus)
        const { _beam_meniscus = meniscus; }

private:
    void setNull();
    void constructProperties();

    // Surface layer response of the casting or the target mesh from the
    // pressure of this contact (zeros without a fit; the coefficients are in
    // the tables of Esrafilian2027ContactMesh), kept per state
    const Esrafilian2027ContactMesh::SurfaceLayerResponse& calcSurfaceLayer(
        const SimTK::State& state, bool casting) const;

    // target_pressure_method 'force_transfer': pressure, energy and force of
    // the target triangles from the casting triangles (cache variables)
    void transferCastingToTarget(const SimTK::State& state) const;

    //=========================================================================
    // Member Variables
    //=========================================================================
private:
    mutable SimTK::ReferencePtr<const Esrafilian2027BeamMeniscus>
        _beam_meniscus;
    // the pressures of the last frpve solve of each mesh (warm start)
    // (a copy of the force starts without it)
    struct FrpveWarmStart {
        std::mutex mutex;
        std::map<const void*, std::vector<double>> last;
        FrpveWarmStart() {}
        FrpveWarmStart(const FrpveWarmStart&) {}
        FrpveWarmStart& operator=(const FrpveWarmStart&) { return *this; }
    };
    mutable FrpveWarmStart _frpve_warm_start;
    //=========================================================================
private:
    mutable CacheVariable<std::vector<int>> _target_triangle_previous_contacting_triangleCV;
    mutable CacheVariable<std::vector<int>> _casting_triangle_previous_contacting_triangleCV;
    mutable CacheVariable<int> _target_num_active_trianglesCV;
    mutable CacheVariable<int> _casting_num_active_trianglesCV;
    mutable CacheVariable<int> _target_num_contacting_trianglesCV;
    mutable CacheVariable<int> _casting_num_contacting_trianglesCV;
    mutable CacheVariable<int> _target_num_contacting_triangles_sameCV;
    mutable CacheVariable<int> _casting_num_contacting_triangles_sameCV;
    mutable CacheVariable<int> _target_num_contacting_triangles_neighborCV;
    mutable CacheVariable<int> _casting_num_contacting_triangles_neighborCV;
    mutable CacheVariable<int> _target_num_contacting_triangles_differentCV;
    mutable CacheVariable<int> _casting_num_contacting_triangles_differentCV;
    mutable CacheVariable<SimTK::Vector> _target_triangle_proximityCV;
    mutable CacheVariable<SimTK::Vector> _casting_triangle_proximityCV;
    mutable CacheVariable<SimTK::Vector> _target_triangle_pressureCV;
    // surface layer response of the casting / target mesh (computed on
    // request, kept while the positions are the same)
    mutable CacheVariable<Esrafilian2027ContactMesh::SurfaceLayerResponse>
        _casting_surface_layerCV;
    mutable CacheVariable<Esrafilian2027ContactMesh::SurfaceLayerResponse>
        _target_surface_layerCV;
    mutable CacheVariable<SimTK::Vector> _casting_triangle_pressureCV;
    mutable CacheVariable<SimTK::Vector> _target_triangle_potential_energyCV;
    mutable CacheVariable<SimTK::Vector> _casting_triangle_potential_energyCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _target_triangle_forceCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _casting_triangle_forceCV;
    // total force, moment about the origin of the casting frame and moment
    // about the origin of the target frame, in ground (see computeForce)
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _resultant_in_groundCV;
    mutable CacheVariable<double> _target_total_contact_areaCV;
    mutable CacheVariable<double> _target_total_mean_proximityCV;
    mutable CacheVariable<double> _target_total_max_proximityCV;
    mutable CacheVariable<SimTK::Vec3> _target_total_center_of_proximityCV;
    mutable CacheVariable<double> _target_total_mean_pressureCV;
    mutable CacheVariable<double> _target_total_max_pressureCV;
    mutable CacheVariable<SimTK::Vec3> _target_total_center_of_pressureCV;
    mutable CacheVariable<SimTK::Vec3> _target_total_contact_forceCV;
    mutable CacheVariable<SimTK::Vec3> _target_total_contact_momentCV;
    mutable CacheVariable<double> _casting_total_contact_areaCV;
    mutable CacheVariable<double> _casting_total_mean_proximityCV;
    mutable CacheVariable<double> _casting_total_max_proximityCV;
    mutable CacheVariable<SimTK::Vec3> _casting_total_center_of_proximityCV;
    mutable CacheVariable<double> _casting_total_mean_pressureCV;
    mutable CacheVariable<double> _casting_total_max_pressureCV;
    mutable CacheVariable<SimTK::Vec3> _casting_total_center_of_pressureCV;
    mutable CacheVariable<SimTK::Vec3> _casting_total_contact_forceCV;
    mutable CacheVariable<SimTK::Vec3> _casting_total_contact_momentCV;
    mutable CacheVariable<SimTK::Vector> _target_regional_contact_areaCV;
    mutable CacheVariable<SimTK::Vector> _target_regional_mean_proximityCV;
    mutable CacheVariable<SimTK::Vector> _target_regional_max_proximityCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _target_regional_center_of_proximityCV;
    mutable CacheVariable<SimTK::Vector> _target_regional_mean_pressureCV;
    mutable CacheVariable<SimTK::Vector> _target_regional_max_pressureCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _target_regional_center_of_pressureCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _target_regional_contact_forceCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _target_regional_contact_momentCV;
    mutable CacheVariable<SimTK::Vector> _casting_regional_contact_areaCV;
    mutable CacheVariable<SimTK::Vector> _casting_regional_mean_proximityCV;
    mutable CacheVariable<SimTK::Vector> _casting_regional_max_proximityCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _casting_regional_center_of_proximityCV;
    mutable CacheVariable<SimTK::Vector> _casting_regional_mean_pressureCV;
    mutable CacheVariable<SimTK::Vector> _casting_regional_max_pressureCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _casting_regional_center_of_pressureCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _casting_regional_contact_forceCV;
    mutable CacheVariable<SimTK::Vector_<SimTK::Vec3>> _casting_regional_contact_momentCV;

    struct ContactStats
    {
        double contact_area;
        double mean_proximity;
        double max_proximity;
        SimTK::Vec3 center_of_proximity;
        double mean_pressure;
        double max_pressure;
        SimTK::Vec3 center_of_pressure;
        SimTK::Vec3 contact_force;
        SimTK::Vec3 contact_moment;
    };

    // the warning about overlaps above max_strain is shown once
    mutable bool _max_strain_warning_issued = false;
    mutable bool _max_proximity_warning_issued = false;
    mutable bool _frpve_convergence_warning_issued = false;
    mutable bool _transfer_loss_warning_issued = false;
    mutable bool _frpve_nonfinite_warning_issued = false;

    std::vector<std::string> _region_names;
    // Signed distance grids by mesh (contact_method distance_field); built
    // on first use.
    mutable std::shared_ptr<DistanceFieldCache> _distance_field_cache;
    // the contact of the last pose that was computed (see computeForce)
    mutable std::shared_ptr<PoseMemo> _pose_memo;
    const Esrafilian2027DistanceField& getDistanceField(
        const Esrafilian2027ContactMesh& mesh) const;

    std::vector<std::string> _stat_names;
    std::vector<std::string> _stat_names_vec3;
    std::vector<std::string> _mesh_data_names;
};
//=============================================================================
// END of class Esrafilian2027ArticularContactForce
//=============================================================================
}; // end of namespace OpenSim

#endif // OPENSIM_ESRAFILIAN2027_ARTICULAR_CONTACT_FORCE_H_
