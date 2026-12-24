# Foiley

[![CI](https://github.com/notmanan0/Foiley/actions/workflows/ci.yml/badge.svg)](https://github.com/notmanan0/Foiley/actions/workflows/ci.yml)
[![License: GPL-2.0-or-later](https://img.shields.io/badge/license-GPL--2.0--or--later-blue)](LICENSE)

Foiley predicts the lift, drag, trim and stability of airfoils, wings, propellers and whole aircraft. It is one
program with two front ends: a desktop application and a command line. It is written in C++23.

![An aircraft in Foiley Studio](docs/aircraft.png)
![Studies in Foiley Studio](docs/studies.png)

## Build

CMake 3.24 or later and a C++23 compiler: at least GCC 14, Clang 18, Apple Clang 21 or Visual Studio 2026. Every change is
built and tested on Linux, macOS and Windows. On Windows, Clang makes the fastest program.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release -j8
```

The program is `build/bin/foiley`. It needs a processor with AVX2 (2013 or later) or an ARM one.

| option | default | meaning |
|---|---|---|
| `FOILEY_STUDIO` | ON | the desktop application; downloads GLFW, Dear ImGui and ImPlot while configuring |
| `FOILEY_NATIVE` | OFF | optimise for this computer only |
| `FOILEY_TESTS` | ON | the tests |

On Linux the desktop application also needs the X11 development packages (`xorg-dev`). `-DFOILEY_STUDIO=OFF` builds
the command line alone, with no dependencies.

## Use

`foiley studio [project]` opens the desktop application. It edits airfoils, computes polars, edits aircraft with a live
3D view and runs studies in the background. Files can be dropped on the window. Unsaved work is copied every 20 seconds
and offered again after a crash.

```
foiley foil polar 2412 --re 1e5,1e6 --alpha=-4:14:0.5 -o polars
foiley foil optimize 2412 --point 0.6@5e5 --thickness 0.11 -o better.dat
foiley new glider.foiley                                       # a project with an example aircraft
foiley plane run glider.foiley --alpha=-4:14:1                 # lift, drag and moment
foiley plane run glider.foiley --alpha 4 --pressures cp.vtk    # pressures on the surface, for ParaView (or .csv)
foiley plane run glider.foiley --speed-sweep 8:20:1 --level --trim elevator --stability
foiley plane fly glider.foiley --speed 12 --input elevator=-2@1:0.5 --duration 10 -o path.csv
foiley prop design --thrust 6 --speed 15 --rpm 8000 --diameter 0.25 -o prop.json
foiley plane set glider.foiley --propeller prop.json --at 0,0,0 --rpm 8000 -o powered.foiley
foiley plane run powered.foiley --speed-sweep 10:18:2 --level --trim elevator --power-balance
foiley run glider.foiley -o results                            # every study stored in the project
```

`foiley --help` lists every command and option.

**Files.** A project is one JSON file, `.foiley`, with the airfoils, aircraft and studies. Projects of Foiley 1 and 2,
xflr5 `.xfl` and flow5 `.fl5` projects, and their plane `.xml` files open directly; `foiley convert` turns them into
`.foiley`. From `.xfl` and `.fl5` come the airfoils, the aircraft and the plane polars as studies, without their computed
results; what cannot be kept is listed. The readers follow the source code of both programs. Nine projects that people saved
with xflr5 open and run; no project saved by flow5 was at hand to try. Airfoils are read and written as coordinate files; polars as CSV or XFoil
polar files; aircraft go out to AVL and STL, and a fuselage can come in from STL. Angles are in degrees, everything else
in SI units.

## What it computes

**Airfoils.** A linear-vorticity panel method is solved together with integral boundary layers (Drela and Giles, the
XFoil formulation: e^N transition, separation bubbles, stall, a wake) by one Newton iteration. Angle, lift, Reynolds
number, flap and Mach sweeps; NACA 4, 5 and 6 series; class-shape, PARSEC and Karman-Trefftz shapes; prescribed-speed
inverse design; optimisation for several design points with limits on thickness, moment and maximum lift.

**Aircraft.** Two methods, chosen per study. The lattice puts vortex rings on the camber surfaces. The surface method
(`--surface`) puts sources and doublets on the real surface of wings and bodies (Morino), so it has thickness, the
pressure everywhere and the flow at the joint of wing and fuselage. Both come with

* every strip coupled to viscous polars of its own section, Reynolds number and flap angle, by Newton's method, so that
  viscous drag, loss of lift and the start and spread of a stall come out of the solution;
* a wake that leaves along the wind, and induced drag from the far wake;
* fuselages that change the flow at the wings and feel the wings' flow in turn, with friction and cross-flow drag; for the
  lattice they are slender bodies;
* propellers: slipstreams with swirl, and thrust, torque and their moments on the aircraft, at a given throttle or at the one
  where the thrust equals the drag;
* the ground, subsonic compressibility (Prandtl-Glauert), sideslip and rotation, and an estimate of the drag of shocks (Korn and
  Lock);
* plain flaps as real hinged sections, also in the viscous polars; split, slotted and Fowler flaps from measured
  effectiveness; hinge moments;
* wings that bend and twist under load, given their stiffness, with the speed of torsional divergence.

**Flight mechanics.** Level flight, trim with any control, stability derivatives including the delay of the downwash at
the tail, neutral point, the natural modes and the response to a control step. `plane fly` integrates the full equations of
motion instead, with loads from the aircraft method at every step.

**Propellers.** Minimum-induced-loss design, blade-element analysis with computed section polars, and matching to an
electric motor.

## How well it does

The tests compare the methods with exact solutions and with wind tunnels:

| case | result |
|---|---|
| XFOIL 6.99, four polars at Re 1e6, 0 to 8 degrees | lift, drag, moment and transition equal but for the last printed digit |
| Karman-Trefftz sections, exact lift | within 0.004 + 0.3 % |
| NACA 23012 wing of aspect ratio 6, NACA Report 530, -3 to 8 degrees | CL within 0.021, Cm within 0.006 |
| wing with a fuselage, NACA Report 540 | lift slope over that of the wing alone: lattice 1.05 to 1.08, surface method 1.02 to 1.03, measured 1.01 to 1.06 |
| surface method: spheroids of fineness 2 and 10 | highest speed within 0.3 %, pitching moment within 1 % of the exact solution |
| surface method: the middle of a very long wing | pressures within 0.05 of the airfoil solver's |
| rectangular wing of aspect ratio 2, elliptic wing, ground effect, phugoid | agree with theory |
| tapered wing of aspect ratio 8 at Re 4.3 million, NACA TN 1270 | CL at 0 and 12 degrees 0.27 and 1.26, measured 0.26 and 1.18; profile drag 0.0063, measured 0.0070; maximum CL 1.75, measured 1.54 |
| flaps of the NACA 23012, NACA Reports 664 and 668 | lift of split, slotted and Fowler flaps at 20 and 30 degrees within 0.1 (measured 0.6 to 1.95); hinge moment coefficients of a plain flap within 0.065 (measured 0.08 to 0.38) |
| drag rise of the NACA 0012 without lift, NASA TM 81927 | 0.0012 at Mach 0.76, measured 0.0005; 0.0053 at Mach 0.80, measured 0.0057 |
| roll damping of wings of aspect ratio 2.6 and 5.2, swept 0 to 60 degrees, NACA TN 1835 | within 0.06 (measured 0.19 to 0.37) |
| their rolling moment due to sideslip | within 0.0014 CL per degree (measured 0.0012 to 0.0115) |
| propeller APC 10x7E from standstill to J = 0.48, UIUC data base, sections assumed NACA 4409 | thrust coefficient within 0.009, power coefficient within 0.005 (measured 0.11 to 0.07 and 0.05) |
| beam with a large tip load; divergence of a long straight wing | exact deflection within 0.0003 of the length; 7 % above strip theory, which leaves out the finite span |
| free flight after small control inputs, without viscosity | within 3 % of the linear response |

Limits to keep in mind:

* The integral boundary layer predicts too much maximum lift. NACA 0012 at Re 6 million: 1.80, measured about 1.6.
* Below Re 200 000 some points near a bursting separation bubble do not converge. They are left out and reported.
* Beyond the stall, drag and lift are estimates.
* Shocks are a drag estimate only: they do not change the lift, the moment or the pressures. The airfoil solver refuses Mach
  numbers above 0.95, and there is no supersonic flow.
* The yawing moment due to roll of swept wings is uncertain. At 45 and 60 degrees the lattice gives 1.4 to 1.7 times the values of
  NACA TN 1835, the surface method a fifth to two thirds of them.
* Slotted and Fowler flaps are averages of good slots; the shape of the slot is not an input. Between flaps and the wing beside
  them there is no gap.
* Flexible wings bend up and down and twist. They are static: there is no flutter, and flight simulations take the aircraft as
  rigid.
* A propeller's thrust depends on its axial speed only: the side force and yawing moment of an inclined propeller are left out.
* With the surface method, a wing's end that just grazes the edge of another part can still show a false suction peak in a few
  panels: in 6 of 4500 combinations of a sliding fin, a tail, a wing and a fuselage.

Times on a 24-thread desktop, program start included: a polar of 41 points 0.05 s; an aircraft at 13 angles with
all its section polars 0.8 s; the same without viscosity 0.06 s, with the surface method 0.4 s.

## Source

| directory | contents |
|---|---|
| `src/core` | arrays, splines, linear algebra, automatic differentiation, JSON |
| `src/foil` | airfoil geometry, panel method, boundary layer, polars, optimiser |
| `src/aero` | aircraft, the lattice and surface methods, studies, stability, propellers |
| `src/cli`, `src/studio` | the two front ends |
| `tests` | the tests; `foiley_tests wing tunnel` runs single groups |

Versions up to 2.1 were written in Rust; they are in the history, at the tag `v2.1.0`. Only they read STEP bodies.

## Licence

GPL 2.0 or later, see [LICENSE](LICENSE). The boundary-layer closure relations follow XFoil by Mark Drela and Harold
Youngren.
