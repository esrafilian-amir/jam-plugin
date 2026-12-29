#ifndef OPENSIM_ESRAFILIAN2027_BEAM_MENISCUS_H_
#define OPENSIM_ESRAFILIAN2027_BEAM_MENISCUS_H_
/* -------------------------------------------------------------------------- *
 *                     Esrafilian2027BeamMeniscus.h                           *
 * -------------------------------------------------------------------------- *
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

#include "OpenSim/Simulation/Model/ModelComponent.h"
#include "osimPluginDLL.h"
#include <array>
#include <string>
#include <vector>

namespace OpenSim {

class Esrafilian2027ArticularContactForce;
class Blankevoort1991Ligament;
class PathPoint;
class PhysicalFrame;

#ifndef SWIG
/** The ring (curved beam) of a meniscus and its softest deformation shapes.

The meniscus is cut into cross-sections along its arc. The sections are rigid
and are joined by 3-D shear-flexible beam elements (stiffness along the arc
from the circumferential fibres, shear and twist from the matrix). The softest
shapes of this beam (after the six rigid motions), measured by the mean
squared displacement of the surface nodes, are the deformation shapes of the
meniscus. A shape amplitude of 1 means a root-mean-square node displacement
of 1 (length unit of the input).

The ring is built from the two contact surfaces of the meniscus (superior and
inferior), because the musculoskeletal models have no volume mesh: the volume
is the set of columns between the two surfaces along the thin direction of
the meniscus (each superior triangle is projected on the inferior surface;
the column between them is cut into four cells). The outer wall needs no
mesh. This is the C++ version of build_from() of meniscus_ring.py (which
takes a volume mesh); with the columns as "elements" the rest is identical.

Any consistent units (the model uses m and Pa). */
class OSIMPLUGIN_API Esrafilian2027MeniscusRing {
public:
    /** Build from the two surfaces (vertices and triangles).
    hoop_modulus: stiffness along the arc, shear_modulus: shear stiffness. */
    void buildFromSurfaces(
        const std::vector<SimTK::Vec3>& superior_vertices,
        const std::vector<std::array<int, 3>>& superior_triangles,
        const std::vector<SimTK::Vec3>& inferior_vertices,
        const std::vector<std::array<int, 3>>& inferior_triangles,
        int number_of_sections, double hoop_modulus, double shear_modulus,
        int number_of_shapes);

    /** Build from volume cells (centers, volumes) and surface nodes. */
    void build(const std::vector<SimTK::Vec3>& nodes,
        const std::vector<SimTK::Vec3>& cell_centers,
        const std::vector<double>& cell_volumes,
        int number_of_sections, double hoop_modulus, double shear_modulus,
        int number_of_shapes);

    /** Displacement of a point of the meniscus per unit amplitude of each
    shape: basis[3 * k + c] = component c of shape k. */
    void basis(const SimTK::Vec3& point, std::vector<double>& basis) const;

    int getNumSections() const { return _ns; }
    int getNumShapes() const { return _nshapes; }
    /** Scales of three stiffness terms of the beam (all 1 by default: an isotropic section with the hoop modulus E and the shear modulus G).
    out_of_plane_bending: of E in the bending that moves the section along its thin direction (the vertical flapping of the meniscus; the in-plane
    bending that opens or closes the C uses E). torsion: of G in the twist about the arc. transverse_shear: of G in the shear deformation of the section.
    Call before build(). */
    void setStiffnessScales(double out_of_plane_bending, double torsion, double transverse_shear) {
        _fOut = out_of_plane_bending; _fTor = torsion; _fShear = transverse_shear; }
    /** Stiffness of each shape: force per unit amplitude. */
    const std::vector<double>& getShapeStiffness() const { return _lambda; }
    const std::vector<SimTK::Vec3>& getSectionCenters() const { return _r; }
    const std::vector<double>& getSectionAreas() const { return _area; }
    const std::vector<double>& getSectionI1() const { return _i1; }
    const std::vector<double>& getSectionI2() const { return _i2; }
    const std::vector<double>& getSectionAngles() const { return _thc; }
    double getVolume() const { return _volume; }

private:
    double angle(const SimTK::Vec3& p) const;

    double _fOut = 1.0, _fTor = 1.0, _fShear = 1.0;
    int _ns = 0;
    int _nshapes = 0;
    double _volume = 0;
    SimTK::Vec3 _center, _e1, _e2, _axis;
    double _start = 0;
    std::vector<SimTK::Vec3> _r, _tan, _n1;
    std::vector<double> _area, _i1, _i2, _thc;
    std::vector<double> _lambda;
    std::vector<double> _phi; // (6 * _ns) x _nshapes, row major
};
#endif

/** A deformable meniscus ("beam" meniscus model) for models whose meniscus is
a rigid body with Esrafilian2027ArticularContactForce contacts on its superior
(femur) and inferior (tibia) surfaces.

meniscus_model = 'rigid': nothing changes, the meniscus is the rigid body of
the model (also the behavior of a model without this component).

meniscus_model = 'beam': on top of the rigid motion of its body (the six
coordinates of the model) the meniscus changes shape. The shape is a
combination of the softest deformation shapes of a ring beam that is built,
when the model is initialized, from the contact meshes of the meniscus (see
Esrafilian2027MeniscusRing), so any meniscus geometry works without further
input.

The shape amplitudes are NOT coordinates of the model. For every pose they
are the solution of the static equilibrium of the shapes,

    stiffness_k * a_k = load of the contact pressures and of the ligaments
                        on shape k            (k = 1 ... number_of_shapes),

found by a Newton iteration inside this component (the contact is evaluated a
few times per pose). The model therefore keeps its coordinates and states,
and COMAK, the forward simulations and the JointMechanicsTool work unchanged:
the menisci are softer, but there is nothing new to list as a secondary
coordinate.

What deforms: the triangle centers of the casting contact meshes of the
meniscus, where the contact (depth, pressure, force and its point of
application) is evaluated. The meniscus meshes must be the casting meshes of
their contacts and the contacts must use contact_method 'distance_field'.
The triangle normals and areas are kept (small deformations), the ligament
attachment points of the model do not move; their effect on the shapes is
included to first order (force of the ligament on the shapes, and the change
of that force when the attachment moves, as a stiffness). The maps of the
other (target) mesh, written when flip_meshes is on, see the undeformed
meniscus.

Use setMeniscusModel() to switch all menisci of a model. */
class OSIMPLUGIN_API Esrafilian2027BeamMeniscus : public ModelComponent {
    OpenSim_DECLARE_CONCRETE_OBJECT(Esrafilian2027BeamMeniscus, ModelComponent)

public:
    OpenSim_DECLARE_PROPERTY(meniscus_model, std::string,
        "'rigid': the meniscus is the rigid body of the model. 'beam': the "
        "meniscus also changes shape as a ring beam (deformable meniscus). "
        "Default: 'beam'.")
    OpenSim_DECLARE_LIST_PROPERTY(contact_forces, std::string,
        "Paths of the Esrafilian2027ArticularContactForce components whose "
        "casting mesh is a surface of this meniscus (usually two: femur on "
        "the superior surface, tibia on the inferior surface).")
    OpenSim_DECLARE_LIST_PROPERTY(ligaments, std::string,
        "Paths of the Blankevoort1991Ligament components attached to the "
        "meniscus that load its shapes. Empty (default): all ligaments with "
        "a path point on the body of the meniscus.")
    OpenSim_DECLARE_PROPERTY(number_of_sections, int,
        "Number of cross-sections of the ring along its arc (keep it a "
        "power of two: 16, 32, 64). Default: 32.")
    OpenSim_DECLARE_PROPERTY(number_of_shapes, int,
        "Number of deformation shapes. Default: 10.")
    OpenSim_DECLARE_PROPERTY(hoop_modulus, double,
        "Stiffness of the meniscus along its arc [Pa]. Default: 30e6.")
    OpenSim_DECLARE_PROPERTY(shear_modulus, double,
        "Shear stiffness of the meniscus [Pa]. Default: 300e6.")
    OpenSim_DECLARE_PROPERTY(out_of_plane_bending_scale, double,
        "Factor on hoop_modulus in the bending of the meniscus along its thin "
        "direction (vertical flapping). The circumferential fibres make the "
        "in-plane bending (opening or closing of the C) as stiff as the hoop "
        "modulus, but the section is much more compliant when it flaps, because "
        "the radial tie fibres and the ground substance carry that deformation. "
        "Default: 1.")
    OpenSim_DECLARE_PROPERTY(torsion_scale, double,
        "Factor on shear_modulus in the twist of the meniscus about its arc. "
        "Default: 1.")
    OpenSim_DECLARE_PROPERTY(transverse_shear_scale, double,
        "Factor on shear_modulus in the transverse shear deformation of the "
        "cross-section. Default: 1.")

    OpenSim_DECLARE_OUTPUT(amplitudes, SimTK::Vector, getAmplitudes,
        SimTK::Stage::Position)
    OpenSim_DECLARE_OUTPUT(max_displacement, double, getMaxDisplacement,
        SimTK::Stage::Position)

    Esrafilian2027BeamMeniscus();

    /** Switch the meniscus model of a whole model: 'rigid' or 'beam'.
    'beam' adds an Esrafilian2027BeamMeniscus for every meniscus that has
    none yet. A meniscus is a body that carries casting contact meshes and
    whose name, or the name of those meshes, contains "menisc". Call it
    before initSystem(). Returns the number of menisci found. */
    static int setMeniscusModel(Model& model, const std::string& meniscus_model);

    /** Amplitudes of the deformation shapes [m] at this pose (zeros for
    'rigid'). */
    SimTK::Vector getAmplitudes(const SimTK::State& state) const;

    /** Largest displacement of a casting triangle of the meniscus [m]. */
    double getMaxDisplacement(const SimTK::State& state) const;

    /** Displacement [m] of a point of the meniscus (in the frame of the two
    meniscus surfaces from which the ring was built, undeformed position)
    at this pose: sum of the shapes at the point times their amplitudes.
    Zero for 'rigid'. Used to compare the deformed meniscus with other models
    node by node. */
    SimTK::Vec3 getDisplacementAt(const SimTK::State& state,
        const SimTK::Vec3& point) const;

    /** Stiffness of the shapes [N/m]. */
    const std::vector<double>& getShapeStiffness() const {
        return _ring.getShapeStiffness();
    }

    bool isBeam() const { return get_meniscus_model() == "beam"; }
    /** Newton iterations of the last solution of the shape (diagnostic). */
    int getLastIterations() const { return _last_iterations; }

#ifndef SWIG
    /** Used by the contact force: move the triangle centers of its casting
    mesh [casting mesh frame] by the deformation at this pose. */
    void addTriangleDisplacements(const SimTK::State& state,
        const Esrafilian2027ArticularContactForce& contact,
        SimTK::Vector_<SimTK::Vec3>& centers) const;

    const Esrafilian2027MeniscusRing& getRing() const { return _ring; }
#endif

protected:
    void extendFinalizeFromProperties() override;
    void extendAddToSystem(SimTK::MultibodySystem& system) const override;

private:
    void constructProperties();
    void solveAmplitudes(const SimTK::State& state, SimTK::Vector& a) const;

    struct ContactInfo {
        // (plain pointers: these structs are copied into vectors)
        const Esrafilian2027ArticularContactForce* force = nullptr;
        SimTK::Rotation R_BM;        // casting mesh frame to meniscus body
        std::vector<double> basis;   // per triangle: 3 x nshapes, body frame
    };
    struct LigamentInfo {
        const Blankevoort1991Ligament* ligament = nullptr;
        const PathPoint* point = nullptr;
        std::vector<double> basis;   // 3 x nshapes, body frame
    };

    // built in extendAddToSystem (when the whole model is connected)
    mutable Esrafilian2027MeniscusRing _ring;
    mutable std::vector<ContactInfo> _contacts;
    mutable std::vector<LigamentInfo> _ligaments;
    mutable SimTK::ReferencePtr<const PhysicalFrame> _body;
    mutable CacheVariable<SimTK::Vector> _amplitudesCV;
    mutable CacheVariable<SimTK::Vector> _last_amplitudesCV;
    mutable int _last_iterations = 0;
    mutable bool _convergence_warning_issued = false;
};

} // namespace OpenSim

#endif // OPENSIM_ESRAFILIAN2027_BEAM_MENISCUS_H_
