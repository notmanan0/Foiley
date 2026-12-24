# Changelog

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
