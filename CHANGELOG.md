# Changelog

## 3.0.0

Rewritten in C++, with a new 3D method, so aircraft results differ from 2.1.0. Airfoil results still match XFOIL 6.99.

New
* The lift of each wing strip follows its viscous section polar, so wings stall. Before, only the drag did.
* Propeller slipstreams with swirl act on the wings and tail. Propellers are analysed with polars of their own section.
* Studies stored in the project take the place of polar types T1 to T9: sweeps of angle, sideslip, speed or a control,
  with level flight, trim, stability and the response to a control step.
* Control surfaces are set on the wing, anywhere along the span, without a hinged airfoil.
* One program: the desktop application is part of `foiley`.

Faster and slower, on a 24-thread desktop
* An aircraft at 13 angles with its section polars: 0.6 s instead of 3.2 s. Without viscosity: 62 ms instead of 22 ms.

Removed
* The surface panel method, with its surface pressures in 3D; the AVL port; the free wake; the root locus.
* Import of STEP, `.avl` and `.plr` files; foil polars in `.xfl` and `.fl5` projects; export of xflr5 XML and mass files.
* The XFoil command script mode, `serve`, JSON job scripts, the plate generator and the noise estimate.
* Results stored in old projects are not read; run the studies again.

Earlier versions: see the tag `v2.1.0`.
