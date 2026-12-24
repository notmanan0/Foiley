# Changelog

## 3.1.0

The first release of the C++ version; it contains everything listed under 3.0.0 too, which was never published.

Aircraft
* Propellers act on the aircraft: thrust, its moment about the centre of gravity and the torque enter lift, drag, trim and
  stability. A propeller can take the blades of a file from `foiley prop design`; then its thrust follows speed and rpm. The
  thrust line tilts, and a study can set the throttle so that the thrust equals the drag. *Results of projects with a propeller
  change.*
* Every point of a study uses section polars at its own Mach number. Before, a speed sweep used one for all.
* Shocks: Korn's relation with Lock's law gives the wave drag of each strip, with a warning past drag divergence.
* Flap types: plain, split, slotted and Fowler. Hinge moments of all control surfaces.
* Flexible wings: stiffness in bending and torsion along the span. A study then finds the loaded shape, its loads and the
  speed at which the wing diverges.
* Flight simulation in six degrees of freedom, without small angles, for any control inputs: `foiley plane fly`, and the tab
  Flight of the desktop application.
* The flow across a fuselage adds drag at an angle of attack or sideslip.
* The command line sets flap types, stiffness and propellers: `foiley plane set`.

Surface panel method
* Its pressures include the boundary layer's.
* Wings that touch or cross, such as a fin on a tail, a T-tail, or fins at the tips of a tail, are cut along each other. Small
  gaps are closed (`--seal`, 3 % of the chord). Both used to give false forces.

Airfoils
* Polars recover more points at low Reynolds numbers: 3 of 820 points of a survey fail to converge, 34 before.

Tests now compare with measurements of wings, flaps, propellers and stability derivatives; the README has the results.

## 3.0.0

Rewritten in C++, with a new 3D method, so aircraft results differ from 2.1.0. Airfoil results still match XFOIL 6.99.

New
* The lift of each wing strip follows its viscous section polar, so wings stall. Before, only the drag did.
* The surface panel method is new too. Wings and bodies are joined, its strips stall like the lattice's, and it works in every
  study: level flight, trim, stability. Pressures go to CSV and VTK files and show in the desktop application.
* Propeller slipstreams with swirl act on the wings and tail. Propellers are analysed with polars of their own section.
* Studies stored in the project take the place of polar types T1 to T9: sweeps of angle, sideslip, speed or a control,
  with level flight, trim, stability and the response to a control step.
* Control surfaces are set on the wing, anywhere along the span, without a hinged airfoil.
* One program: the desktop application is part of `foiley`.

Speed, on a 24-thread desktop
* An aircraft at 13 angles with its section polars: 0.6 s instead of 3.2 s. Without viscosity it takes as long as
  before with the same panels, about 20 ms; there are now more of them, for 26 ms.

Removed
* The AVL port; the free wake; the root locus.
* Import of STEP, `.avl` and `.plr` files; foil polars in `.xfl` and `.fl5` projects; export of xflr5 XML and mass files.
* The XFoil command script mode, `serve`, JSON job scripts, the plate generator and the noise estimate.
* Results stored in old projects are not read; run the studies again.

Earlier versions: see the tag `v2.1.0`.
