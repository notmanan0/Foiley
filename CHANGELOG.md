# Changelog

## 3.0.0

Rewritten in C++. The numbers differ from 2.1.0, because the 3D method is a new one.

Added
* Aircraft: strips coupled to viscous section polars by Newton's method, through the stall; two-way coupling of wings and
  fuselages; propeller slipstreams with swirl; ground effect; control surfaces as hinged sections.
* Studies stored in the project: sweeps of angle, sideslip, speed or a control, with level flight, trim, stability and
  the response to a control step.
* An optimiser with several design points and limits on thickness, moment and maximum lift.
* Propeller design and analysis with computed polars and motor matching.
* One program: the desktop application is part of `foiley`.

Removed
* The AVL port, the surface panel method, the free wake, and the XFoil command script mode.
* Import of `.xfl`, `.fl5` and STEP files, export of xflr5 XML and mass files, the plate generator, the noise
  estimate, `serve`, and JSON job scripts (studies in the project take their place).
* Results stored in old projects are not read; run the studies again.

Earlier versions: see the tag `v2.1.0`.
