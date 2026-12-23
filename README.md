# Foiley

[![CI](https://github.com/notmanan0/Foiley/actions/workflows/ci.yml/badge.svg)](https://github.com/notmanan0/Foiley/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/notmanan0/Foiley?include_prereleases&sort=semver)](https://github.com/notmanan0/Foiley/releases)
[![License: GPL-2.0-or-later](https://img.shields.io/badge/license-GPL--2.0--or--later-blue)](LICENSE)

**Design a wing or plane and see how it'll fly, without the app freezing on you.**

Foiley predicts the lift, drag, trim and stability of airfoils, wings and
whole aircraft. It covers the xflr5 / flow5 workflow, imports their projects,
and is written in Rust.

* **2D:** a port of XFoil 6.99 (wake, separate top/bottom Ncrit, integrated CDp, file formats). Six committed MIT 6.99 polars run in CI and match at printed precision; the optional 51-case raw-array audit against the double-precision Fortran reports the remaining convergence and rounding differences. See [the upgrade and validation notes](docs/xfoil-6.99.md).
* **3D:** VLM1/VLM2 (with near-field yaw moments, compressibility and optional slender-body fuselage), Galerkin linear-doublet `PanelP1`, and integrated AVL 3.52.
* **Flight dynamics:** stability analysis.

One binary, `foiley`, has two front ends:

* **Foiley Studio** (`foiley studio`): a desktop GUI. Analyses,
  meshing, saves and loads run in the background, with progress, an ETA and
  a Cancel button.
* **The command line** (`foiley <command>`): for scripts and servers. It
  shows progress bars or JSON progress events, writes tables, CSV or JSON,
  and runs JSON job scripts. It also runs XFoil scripts from stdin: the
  analysis, geometry and inverse commands listed in
  [docs/xfoil-6.99.md](docs/xfoil-6.99.md); it exits with an error if a
  script uses others.

## Download

Builds for Windows, Linux (x86-64 and aarch64) and macOS (Apple silicon) are
on the [releases page](https://github.com/notmanan0/Foiley/releases). Each
archive holds the headless `foiley` binary and its companions next to it:
`foiley-studio` (the GUI) and `foiley-import` (xflr5 / flow5 archives and
STEP bodies). On Windows, double-click `foiley.exe` for Foiley
Studio; anywhere, `foiley --help` lists the commands.

To build from source (current stable Rust):

```
cargo build --release                   # headless `foiley` (no GUI or GL code)
cargo build --release --manifest-path companions/studio/Cargo.toml
cargo build --release --manifest-path companions/import/Cargo.toml
target/release/foiley --help            # CLI
companions/studio/target/release/foiley-studio   # GUI
```

`foiley studio` runs `foiley-studio` from the same directory as `foiley`
(else from `PATH`), so copy it next to `foiley` to launch Studio through the
CLI. `foiley` itself links no windowing or GL code.

How a start is routed (`crates/cli/src/launch.rs`):

| start | opens |
|---|---|
| `foiley studio [files] [--module 2d]` (alias `gui`) | Studio (`foiley-studio`) |
| `foiley project.foiley`: an existing file that is not a command name | Studio, with that file |
| Windows: double-click, a shortcut, "Open with", a file dropped on `foiley.exe` | Studio, with no console window |
| `foiley <command> ...` | the command line |
| `foiley < script.txt`: no command, script on stdin | XFoil |

On Windows `foiley.exe` is a console program, so shells wait for it and
print its output. Its embedded manifest (`crates/cli/foiley.manifest`) tells
Windows 11 24H2 and later not to create a console window when it is started
from Explorer; older Windows shows one briefly. From the desktop `foiley`
starts `foiley-studio` detached and exits.

On Linux `foiley-studio` loads X11, Wayland and OpenGL at run time and file
dialogs use the XDG portal; `foiley` itself contains no GUI code and runs on a
headless server.

Pushing a tag `vX.Y.Z` (equal to the version in `Cargo.toml`) runs
`.github/workflows/release.yml`. It builds `foiley` for Linux (x86-64,
aarch64; glibc 2.28+), Windows (x86-64) and macOS (Apple silicon),
smoke-tests the three programs, and publishes a GitHub release with the archives
and their checksums. A version with a hyphen (`0.1.0-dev.1`) is published as
a pre-release. Notes in `.github/release-notes/vX.Y.Z.md`, if present, open
the release text.

`.cargo/config.toml` builds with `-C target-cpu=native`. Remove that line to
build portable binaries; the SIMD kernels detect CPU features at run time.
Use `cargo build --profile dist` for a fully optimised (fat LTO) release.

### Headless Studio captures

`foiley-studio` built with `--features snap` provides `foiley snap` (run
through `foiley`, or as `foiley-studio snap`). It runs Studio without a
desktop window and writes PNGs and a JSON manifest.

```sh
cargo snap --preset views
cargo snap --module plane --nav cad --do "settle; trace orbit; drag mmb vp:0.5,0.5 400 0 24; end" --gif
cargo snap project.foiley --module 3d --script capture.snap --out target/snap/example
```

`foiley snap --help` lists the steps and options. The headless viewport
uses the CPU painter. Egui rasterizes the result with wgpu and records the
adapter in the manifest. Windows can use WARP, and Linux can use a Mesa
software adapter when one is available. The published archives omit snap
to keep their download size down.

## Layout

| crate | contents |
|---|---|
| `crates/foil2d` | the 2D engine and airfoil layer. Engine: the XFoil 6.99 panel method, boundary layer and Newton solver, the XFoil-compatible batch script runner (`script`), design operations (`gdes`) and inverse design (`inverse`: QDES/MDES) as functions. The regression tests can still select 6.97 numerics to compare with the 6.97 Fortran (F015 matrix); Foiley's pipelined, fine-parallel, scalar and AVX2 paths are bit-identical to its own sequential run. Airfoil layer: `Foil` geometry and file I/O (Selig and Lednicer .dat), generators (NACA 4/5-digit, 4-digit modified, 16-, 6- and 6A-series, CST, PARSEC, Kármán–Trefftz, cambered plates; see [docs/airfoil-families.md](docs/airfoil-families.md)), the optimiser (MOPSO/GA), the 2D analysis service with convergence recovery, polar types 1/2/3/4/6, batch polar meshes |
| `crates/core` | `Vec3`, progress and cancellation handles, dense LU and eigenvalues (faer, multithreaded), interpolation, ISA atmosphere |
| `crates/aero3d` | plane/wing/fuselage model (elliptic, NURBS, STL/STEP), reference dimensions, inertia, meshing (thin and thick triangles, flaps, tips, fuselage), VLM1/VLM2 (free wake, compressibility, slender-body fuselage, near-field yaw moments), Galerkin linear-doublet `PanelP1`, integrated AVL 3.52 solver, polar types T1 to T9 (T9: elevator-trimmed glide), trim, stability and control derivatives, modes, time responses, XML/AVL/STL exchange |
| `crates/prop` | minimum-induced-loss propeller design and blade-element analysis (the relations of QMIL and QPROP), motor-propeller matching, and tonal noise (Gutin) |
| `crates/app` | project file (`.foiley`, JSON), imports (including xflr5 `.xfl`, flow5 `.fl5`, `.plr`), automatic 2D polar meshes for 3D runs, the background **job manager** |
| `crates/cli` | the headless `foiley` binary: command line, XFoil mode, start-up routing to the companions |
| `companions/studio` | `foiley-studio`: Foiley Studio (egui) and `snap`, a workspace of its own run by `foiley studio` |
| `companions/import` | `foiley-import`: xflr5 `.xfl`, flow5 `.fl5` and `.plr` archives to Foiley projects, STEP B-rep bodies to triangles; `foiley` runs it for those files (next to `foiley`, on `PATH`, or `$FOILEY_IMPORT`) |

## Design differences from xflr5 / flow5

Problems found in the xflr5 / flow5 sources, and what Foiley does instead:

| flow5 / xflr5 | Foiley |
|---|---|
| Streamlines, meshing, CAD import and project saving run on the GUI thread, and the GUI thread waits on worker futures, so Windows marks the window "Not Responding". | Jobs run on a dedicated pool that leaves one core free for the interface. Meshing, saving and opening a project are background jobs too (*File › Import* reads its file directly). |
| Some task paths exit without posting their final message, and the dialog then waits forever. | Every job ends in exactly one terminal state (Done, Failed or Cancelled), even if the solver panics. Panics are caught per job (the build uses `panic = "unwind"`). |
| Cancel flags are global, non-atomic statics, so starting one task un-cancels the others. | Each job has its own atomic cancel handle. Cancellation is checked between points and matrix blocks, and above 2,000 unknowns the LU factorization is blocked and checks between column tiles. Measured cancel latency: 17 ms p95 over 10 cancels of a 14,100-unknown factorization (i7-14650HX). |
| Workers write into polars the GUI is drawing, and deleting a foil during a run can crash. | A job owns immutable copies of its inputs. Results stream through a mutex-protected buffer and are merged on the UI thread, and finished points appear live in the plots. |
| Unconverged XFoil points are skipped, with no retry. | Recovery strategy: re-initialise the boundary layer with more iterations, then march in sub-steps from the last converged point or from easier neighbouring points. Points that still fail are listed and marked in the plots. Sweeps march outwards from zero lift so each point warm-starts on the attached-flow branch. |
| Analysis settings are process-global. | Every setting is stored with the polar, so results are reproducible from the project file alone. |
| Lednicer .dat files are misread, and the clockwise check is a no-op. | Selig and Lednicer are both parsed, the orientation is detected from the data, and errors are reported clearly. |
| Project save is not atomic. | Saves write to a temp file and rename it. There is an autosave every 3 minutes when modified; after a crash the next start offers to recover it, and closing with unsaved changes asks first. Undo/redo covers 40 steps, one per drag. |

All settings have hover help that explains the parameter and its typical
values (for example Ncrit: 9 is an average wind tunnel, 11–12 quiet free air).

## Command line

```
foiley foil info naca2412 my_foil.dat
foiley foil polar "NACA 4412" --re 3e5 --alpha=-4:14:0.5 -f csv -o polar.csv
foiley foil polar naca0012 --type 2 --re 2e5 --cl 0.1:1.2:0.1      # fixed-lift polar
foiley foil polar naca0012 --re-sweep 1e5:1e6:1e5 --at-alpha 4      # type 4
foiley foil polar naca2412 --flap-sweep=-10:20:2 --hinge 0.75,0.5   # type 6
foiley foil point naca2412 --alpha 5 -o cp_and_bl.csv               # Cp and boundary layer
foiley foil batch naca2412 e387.dat --re 5e4:1e6:8 --ncrit 9,11 --out-dir polars --save mesh.foiley
foiley foil design naca0012 --flap 0.7,0.5,10 --thickness 0.10 --te-gap 0.002 -o new.dat
foiley foil inverse naca2412 --alpha 2 --segment upper,0.3,0.7 --scale 0.97 -o inv.dat   # QDES
foiley foil inverse naca2412 --mode full --segment lower,0.2,0.7 --bump 0.03 -o inv.dat  # MDES
foiley foil optimize naca0012 --re 5e5 --alpha 3 --objectives "cl/cd:max,cm:0" -o best.dat
foiley foil optimize naca2412 --shape cst --cst-order 5 --alpha 4 -o best.dat  # CST weights
foiley foil optimize "NACA 2412" --project study.foiley --from-3d-polar auto --station 45% --spar 0.30,11.5% --shape cst --cst-order 4 --name "NACA 2412 opt" --save study.foiley -o opt.dat
foiley foil optimize naca2412 --shape cst --cst-order 4 --op "Slow:1.15e5:0.90:<=orig" --op "Cruise:1.75e5:0.50:min" --op "Fast:2.70e5:0.20:min" --spar 0.30,11.5% -o opt.dat
foiley foil gen naca "64(2)-415" -o 642415.dat      # also 23112, 0012-64, 16-212, 64A010, "2412 closed TE"
foiley foil gen cst --upper 0.17,0.16,0.15 --lower=-0.17,-0.16,-0.15 -o cst.dat
foiley foil gen parsec --rle 0.012 --upper 0.35,0.075,-0.6 --te 0,0.002,4,10 -o parsec.dat
foiley foil gen kt --x-center 0.08 --y-center 0.05 --te-angle 10 --exact 0,4   # exact inviscid CL, Cm
foiley foil gen plate --thickness 0.02 --camber 0.05 --save models.foiley
foiley foil fit-cst e387.dat --order 8 --json > e387-cst.json

foiley plane info glider.xml                     # xflr5 / flow5 XML or a .foiley project
foiley plane analyze glider.xml --type t2 --method vlm2 --range=-2:10:1 --strips span.csv
foiley plane analyze tests/data/projects/flapped.foiley --type t7 --gain 1,0,5 --gain 1,1,5 --response doublet:0.5 --response-out r.csv
foiley plane analyze tests/data/projects/flapped.foiley --type t9 --elevator 1,-10,10 --range 7:21:1 --save trimmed.foiley
foiley plane analyze glider.xml --method panelp1 --inviscid --speed 20 -f json -o out.json
foiley plane analyze glider.xml --method panelp1 --inviscid --range=0:6:2  # Galerkin linear doublets
foiley plane analyze glider.xml --free-wake 4 --range 2:8:2            # relaxed VLM wake
foiley plane import-fuselage glider.xml --file body.step --units auto --mass 0.3 --save g.foiley
foiley plane export g.foiley --avl g.avl --mass g.mass --stl g.stl --xml g.xml
foiley project old_design.xfl --save converted.foiley   # xflr5 .xfl, flow5 .fl5, .plr polars
foiley run docs/examples/glider_study.json       # scripted study (see the example)

foiley < script.xfoil                            # XFoil-compatible menu mode
```

* Missing 2D polars for viscous 3D runs are computed automatically
  over the Reynolds range the analysis needs (`--auto-polars N`).
* NACA foils referenced by an imported plane are generated automatically,
  in every family Foiley generates.
* If a foil has polars for several Mach numbers, Ncrit values or trips, a 3D
  run asks which to use: `--family-mach`, `--family-ncrit`,
  `--family-ncrit-bot` and `--family-xtr`.
* `plane export --avl` writes the foils next to the `.avl` file and stops
  before it replaces a `.dat` file that holds something else (`--force`
  replaces it).
* In a sideslip (T5) and other lateral results, the rolling and yawing
  moments are in wind axes with xflr5's signs. `Clb` and `Cnb` in the
  stability output have the opposite signs, AVL's.
* Batch and scripted 2D CSV filenames include a hash of the foil and run
  settings, so runs at nearby Reynolds numbers produce separate files.
  An explicit `-o` path keeps the filename you supply.
* Ctrl-C cancels the running job; a second press quits.
* `--json-progress` emits progress and log events as JSON lines on stderr.

## GUI

There are five workspaces: **Foil design**, **2D analysis**, **Plane design**,
**3D analysis** and **Stability**. A project explorer sits on the left, and
the Jobs and Log panel is always visible at the bottom.

* **Foil design.**
  * **Create** generates NACA 4/5-digit (standard, reflexed, any design CL,
    closed TE), 4-digit modified, 16-, 6- and 6A-series sections, CST,
    PARSEC, Kármán–Trefftz and cambered-plate foils with a live preview.
    *Fit to selected foil* fits CST weights to a foil, and *Edit
    parameters* reopens the recipe of a generated foil.
  * Every geometric operation is previewed as an overlay before you apply it
    or save it as a new foil: flap, thickness and camber, max-point positions,
    LE radius, TE gap, repanelling, normalisation, interpolation.
  * **Inverse design** (mixed QDES / full MDES): plot the surface speed,
    scale, bump or smooth a segment, see the target, and solve.
  * **Optimiser** (MOPSO particle swarm or genetic algorithm) with
    Hicks–Henne bumps or CST weights and an optional flap. Supports
    single-alpha objectives (`Cl`, `Cd`, `Cl/Cd`, `Cpmin`, `Cm`) and a
    multi-point operating-point table (`Re`, target `CL`, drag goal:
    minimise, `<= original`, `<= max CD`, or target `CD`) with a chordwise
    spar minimum-thickness floor and an original-versus-candidate drag
    comparison table. *Use points from 3D analysis* (or *Optimise this wing
    section* from 3D analysis) populates the table from a wing station's
    slow-flight, cruise and fast-glide conditions, saves the candidate as a
    new foil, duplicates the aircraft with the candidate replacing sections
    that used the station's dominant foil on that wing, and reruns the 3D
    study alongside the original polar. The best design and score history
    update live.
* **2D analysis.** Polar types 1/2/3/4/6 and single points.
  * Four configurable polar plots.
  * Click a point to see its Cp and boundary-layer distributions.
  * Batch polar meshes.
  * Unconverged points are marked.
* **Plane design.**
  * Wing, section and point-mass tables, with a live 3D view meshed in the
    background.
  * Fuselages: elliptic frames, NURBS frames of control points, or an
    imported STL/STEP surface. STEP files carry their unit; STL files do
    not and are read as metres unless you choose one.
  * A summary shows span, area, MAC, aspect ratio, wing loading, tail
    volumes, CoG and inertia.
  * Export to AVL (.avl + foil files, .mass), STL and xflr5 XML.
* **3D analysis.**
  * Polar types T1 to T8 with the methods VLM1, VLM2 and `PanelP1`
    (linear-doublet triangles). Definitions that name the retired LLT and
    constant-doublet methods run viscous VLM2 and `PanelP1`.
  * T9 elevator-trimmed glide polars with VLM2. Compare sink rate, L/D and
    elevator deflection across the same airspeeds for two aircraft variants.
  * Optional free (relaxed) wake for VLM, drawn in the 3D view.
  * Viscous drag from the 2D polars; ground effect; altitude or water.
  * Mass overrides, flap presets, extra drag, T6 ranges and T7 gains.
  * Plots update live while a job runs.
  * Span distributions, and a 3D view coloured by Cp or loading with lift vectors.
* **Stability.** Trim, static margin and neutral point; a modes table;
  dimensional and non-dimensional derivatives; state matrices; root locus.
  Modal time responses, and forced responses to step, pulse, doublet or
  sine control inputs (T7 gains give the control derivatives).

### Elevator-trimmed glide

In **3D analysis**, open `tests/data/projects/flapped.foiley` and pick **T9 –
elevator-trimmed glide** with VLM2. Select the elevator wing, set its travel
limits and enter the airspeed sweep in m/s. The CLI example above uses wing
index `1` and ±10° travel. Positive deflection moves the trailing edge down.
The elevator wing must be symmetric and two-sided, with a hinge defined on
both end foils of at least one section. All its hinged regions move together.

T9 solves the angle of attack and elevator deflection at each requested speed
so the lift/drag resultant balances weight and the pitching moment about the
centre of gravity is zero. It uses a rigid wake and zero sideslip. With
viscous analysis enabled, the automatic polars sample five positions across
the elevator travel. Speeds without a solution within the travel limits or
without usable 2D polar coverage are left as gaps. The failure reasons appear
in the log and JSON results.

To compare an airfoil variant with the baseline, run T9, choose **Optimise
this wing section** on the main wing, then choose **Save foil & rerun 3D
study** after the optimiser finds a feasible candidate. Both polars remain
visible at matched airspeeds. Studio reports the lowest sampled sink rate
and highest sampled L/D for each aircraft and plots the required elevator
deflection. The T9 CSV also includes `elevator_deg`.

### 3D viewport

Plane Design and 3D Analysis use a world-space orbit camera with a target,
distance, yaw and pitch. It fits the aircraft's bounding sphere when you
select a plane and keeps the same framing as you orbit. The viewport offers
perspective and orthographic projection, Z-up turntable and free trackball,
and wheel zoom toward the cursor.

Standard navigation uses left-drag to orbit, right-drag to pan and the
wheel to zoom. CAD/Blender navigation uses middle-drag to orbit, Shift +
middle-drag to pan and Ctrl + middle-drag to zoom. Keys 1, 3 and 7 select
front, side and top views, with Ctrl or Shift for the opposite. 5 switches
projection, F fits the aircraft, G toggles the grid, and R or 0 resets the
view. Studio saves these preferences.

OpenGL uses a depth buffer to hide edges behind surfaces. Studio uses its
CPU painter if viewport GL setup fails. Set `FOILEY_VIEW3D_CPU=1` to force it.
A ray from the cursor selects wings or bodies in Plane Design and reads
panel pressure in 3D Analysis. The toolbar, clickable orientation gizmo and
ground grid accompany labelled CoG, point-mass and neutral-point markers.
Analysis overlays require a manifest matching the geometry and, for mesh-based
methods, the mesh hash. A mismatch shows the geometry and a notice.

`foiley studio project.foiley --module 3d` opens a project in a given
workspace. File › Import also reads xflr5 `.xfl`, flow5 `.fl5`, `.plr` and
AVL `.avl` files, and shows a conversion report (what was mapped,
approximated and skipped, and why); `foiley project` prints the same report.
Projects with a left half wing or a wing turned about the vertical axis are
saved in format 4, which older versions of Foiley refuse; all others stay in
format 3.

## Feature coverage compared with xflr5 / flow5

| area | status |
|---|---|
| XFoil direct analysis, polar types 1/2/3/4/6, Cp and boundary layer, batch polar meshes | ✔ |
| Foil generators: NACA 4/5-digit (incl. reflexed, any CL, closed TE), 4-digit modified, 16-, 6- and 6A-series; CST with least-squares fitting; PARSEC; Kármán–Trefftz with exact solution; cambered plates | ✔ (beyond xflr5, which generates NACA 4/5-digit only) |
| Foil design: NACA, flap, TE gap, LE radius, thickness/camber, max-point positions, repanel, derotate/normalise, interpolation | ✔ |
| Mixed and full inverse design (QDES / MDES) | ✔ GUI and CLI (all other XFoil menus via `foiley xfoil`) |
| Foil optimiser: MOPSO and genetic algorithm, Hicks–Henne bumps or CST weights, flap, multi-point operating-point table with spar floor, 3D wing-station handoff and rerun | ✔ |
| Planes: multi-section wings, dihedral, twist, sweep, fins, flaps (control surfaces), point masses, inertia | ✔ |
| Fuselages: elliptic frames, NURBS (xflr5/flow5 frames), STL and STEP surfaces | ✔ (STEP: planes, cylinders, cones, spheres, tori, revolutions, extrusions and B-spline/NURBS surfaces; faceted bodies too; other surface types, such as offset surfaces, are skipped with a note; internal cavities are left out; assemblies are placed part by part, and parts that touch or overlap are not joined) |
| VLM1, VLM2, Galerkin linear-doublet triangles (`PanelP1`), ground effect | ✔ |
| Free (relaxed) wake for VLM | ✔ |
| Polar types T1 fixed speed, T2 fixed lift, T3 glide, T4 fixed α, T5 sideslip, T6 control, T7 stability, T8 list | ✔ |
| T9 elevator-trimmed glide at prescribed airspeeds (Foiley extension) | ✔ (VLM2) |
| Stability derivatives, control derivatives, state matrices, modes, root locus, modal and forced time responses | ✔ |
| Import: xflr5 `.xfl` and flow5 `.fl5` projects (foils, polars, planes, plane polar definitions), `.plr` polars, AVL `.avl` geometry, plane and wing XML with their units, `.dat`, XFoil polar text | ✔ (plane polar results and operating points are not imported; every import lists what it mapped, approximated and skipped; the readers were tested against byte streams built from the C++ write code and hand-written minimal files, not real project files) |
| Export: AVL `.avl` and `.mass`, STL mesh, xflr5 XML, `.dat`, XFoil polar text, CSV, JSON | ✔ (the AVL and XML exports list what the format cannot hold) |

A body on a wing adds a little lift. For a wing of aspect ratio 8 with a round
body through its middle, compared with the wing alone:

| Body diameter / span | VLM2 | `PanelP1` | Cylinder theory |
|---:|---:|---:|---:|
| 3% | +3% | +1% | +2.5% |
| 7% | +7% | +3 to +4% | +5.6% |
| 12% | +10% | +7% | +8.7% |

`PanelP1` joins the wing's root to the body edge to edge, also where a high or
low wing passes partly over or under the body, so its lift hardly depends on the
mesh. Both methods leave out the boundary layer (see the wind tunnel comparison
below). `PanelP1` cuts a wing at a body only at the root of a two-sided wing. It
warns when a wing passes through a nacelle further out, or when a root does not
meet the body in one closed curve; VLM2 can take a wing through a body anywhere.

Viscous drag is interpolated between the 2D polars in log Re and log CD (skin
friction and total drag are close to power laws of Re). Against withheld polars
of five NACA sections, the rms error between stations a factor of two apart is
1.2–3.3% (2.1–13.8% when interpolated linearly).

Airfoil coordinates in percent, millimetres or metres are scaled to unit chord
when a `.dat` file is read. A deflected flap is recognised by its contour
length and keeps its scale.

## Validation

`cargo test --release --workspace` runs all of the checks below.

**XFoil engine**

* Polars are compared line for line with the double-precision Fortran
  XFoil reference polars, for the sequential, pipelined and parallel sweeps.

**2D service**

* The NACA 0012 drag and lift slope match XFoil.
* Fixed-lift polars satisfy Re = Re√CL/√CL.
* Recovery: a NACA 2412 point at Re 4.5e5 fails from a cold start in XFoil
  and is recovered.
* Cancellation and invalid inputs return errors instead of hanging.
* Inverse design: a mixed inverse changes only the targeted segment.
* Optimiser: NACA 0012 Cl/Cd improves (53 → 73 in a short run).

**Airfoil generators** ([docs/airfoil-families.md](docs/airfoil-families.md))

* The 5-digit (standard and reflexed), 4-digit modified, 16-, 6- and
  6A-series generators match the ordinates of NASA Langley's NACA4 and NACA6
  programs within 1.6e-5 of chord aft of x/c = 0.0125 (5-decimal tables).
* All 10,500 codes XFoil generates (any 1- to 4-digit code, 210xx-250xx)
  are bit-identical to Foiley 1.1.
* XFoil's inviscid CL on Kármán–Trefftz sections is within 0.3% of the exact
  conformal-map solution, and Cm within 4e-4.
* CST fits of NACA 2412 (order 8) are within 2e-4 of chord.
* One section of every family converges in a viscous polar at Re 1e6.

**3D panel kernels**

* The doublet kernel reproduces the solid angle: −1 inside a closed cube,
  0 outside, +½ just above a panel.
* The source potential matches brute-force numerical integration, and its
  analytic velocity matches the finite-difference gradient.

**3D aerodynamics** (`crates/aero3d/tests/validation.rs`)

The [wind-tunnel regression](crates/aero3d/tests/wind_tunnel.rs) compares
inviscid methods with the 6 ft chord, 36 ft span NACA 23012 wing tested at
Langley (85.5 ft/s, zero-lift Reynolds number 3.362 million). It uses five
finite-wing angles from −2.6° to 8.4° and the report's aerodynamic center as
the moment reference. The table gives the largest absolute coefficient error
at those five angles on a mesh with 12 chordwise and 18 spanwise divisions
per half-wing. [NACA Report 530, Figure 4 and Table VI](https://ntrs.nasa.gov/citations/19930091603)

| Method | Max. absolute CL error | Max. absolute Cm error |
|---|---:|---:|
| VLM2 | 0.0185 | 0.0076 |
| `PanelP1` | 0.0616 | 0.0178 |

The measured Cm values in this sample range from −0.008 to −0.005, with a
reported precision of ±0.003. Both methods predict nose-down moments,
but each exceeds that precision at some angles. This comparison covers
attached flow on one wing.

`naca_0012_wing_with_a_round_fuselage` compares the lift a fuselage adds with
tests of a rectangular NACA 0012 wing in the variable-density tunnel
([NACA Report 540, Table V](https://ntrs.nasa.gov/citations/19930091613)). The
fuselage is 11.5% of the span in diameter, on the chord line, at five positions
along the chord. Its shape between the ends is approximate here.

| Lift slope over that of the wing alone | Lowest | Highest |
|---|---:|---:|
| Tunnel | 1.01 | 1.06 |
| VLM2 | 1.08 | 1.09 |
| `PanelP1` | 1.02 | 1.05 |

Run both comparisons with
`cargo test --release -p foiley-aero3d --test wind_tunnel -- --nocapture`.

* An aspect-ratio-8 rectangular wing gives CLα ≈ 4.6/rad and span
  efficiency 0.98, consistent with lifting-surface theory. VLM1 and VLM2 agree.
* In potential flow, a 12% thick wing lifts more than a flat plate; a
  symmetric section at 0° gives exactly zero lift.
* With a fuselage, VLM2 induced drag stays positive and scales with CL²,
  because circulation is carried across the fuselage.
* Ground effect reduces induced drag and increases lift.
* Galerkin linear-doublet triangles (`crates/aero3d/tests/trilinear.rs`) pass
  thin-wing lift-slope, trailing-edge pressure, mesh and quadrature refinement,
  symmetry, camber, ground, fuselage and flap checks.
* The free wake stays within 5% of the rigid-wake lift and trails downwards.
* The sideslip response is antisymmetric.
* Different polar types give the same coefficients at the same speed and angle.
* The slender-body crossflow is that around a circular cylinder within 5%, and
  the lift a body adds to a wing in VLM2 is that of cylinder theory within 2% of
  the wing's lift.
* T2 lift equals the weight, and T3 aerodynamic force equals the weight.
* The elevator flap moves Cm the right way.
* A NURBS fuselage matches the elliptic one's wetted area. flow5's STEP and
  STL example fuselages import, the STEP file with its foot units resolved.
* STEP assemblies (nested, repeated, mirrored, mixed units) put every part
  where its placement says.

**Stability**

[Athena Vortex Lattice (AVL) 3.52](https://web.mit.edu/drela/Public/web/avl/)
is the independent comparison for aircraft damping, the state matrix A and
the elevator input column of B. Run the comparison with the Foiley CLI and
an AVL executable:

```text
python bench/compare_avl.py --foiley target/release/foiley.exe --avl path/to/avl352.exe
```

The table compares the flapped aircraft fixture at Foiley's trim, 10.535° angle
of attack and 5.322 m/s, with zero sideslip and zero elevator. AVL uses the
exported geometry and mass properties. Both calculations are inviscid.

| Stability-axis quantity | Foiley VLM1 | AVL 3.52 | Foiley's AVL port |
|---|---:|---:|---:|
| Pitching moment, Cm | 0 | −0.01536 | −0.01540 |
| Roll damping, Clp | −0.58366 | −0.57293 | −0.57293 |
| Pitch damping, Cmq | −13.48454 | −13.53411 | −13.53412 |
| Yaw damping, Cnr | −0.04601 | −0.04453 | −0.04453 |
| Yawing moment due to roll rate, Cnp | −0.10640 | −0.09980 | −0.09980 |
| Pitch acceleration per degree of symmetric elevator, rad/s²/deg | −0.39242 | −0.36030 | −0.37930 |

The static margin of this aircraft is small, so the difference in Cm is worth
about 2.7° of trim angle. AVL smooths the wing's vortices over a wider core
where they pass the tail. Foiley's own trim angle still rises, from 10.5° to
11.4° with twice the strips along the span and 11.8° with six times: refine the
mesh when the trim of such an aircraft matters.

All three count the air that moves with the surfaces: it adds to the mass and the
moments of inertia, which matters for light aircraft. On this one it slows the
roll mode by 19%. AVL takes the moments of that air about
the origin of the drawing instead of the centre of gravity, so its result changes
when the same aircraft is drawn from another origin. With the centre of gravity
at the origin AVL gives −0.3793 in the last row, as the port does for any origin.
The remaining 3.5% comes from the panels at the hinge: with twice as many along
the chord VLM1 is 1.3% above AVL. AVL does not reduce gravity by the mass of the
air; Foiley's T7 does, as the air has no weight of its own.

`foiley avl` was compared with AVL 3.52, compiled from its source, on AVL's own
sample files and on simple wings. Total forces, moments and derivatives of
plain, tapered, swept, cambered and flapped wings agree to the printed digits,
with sideslip, rates and Mach number too, and so do the modes of a glider with
its centre of gravity at the origin. `crates/aero3d/tests/avl_port.rs` keeps
these numbers. Known differences:

* Bodies: the port integrates the flow of a body along its line, AVL uses point
  sources and doublets.
* Camber of a foil file: the port keeps more points near the nose. CL differs
  by up to 0.003. Together with the body this trims AVL's `bd.avl` at CL 0.7
  with an angle of attack of 2.79° against 2.78° and an elevator of −0.59°
  against −0.54°.
* With sideslip and rates together AVL's printed CLa is not the slope of its own
  lift; the port prints the slope. The same holds for CYb with a constant drag
  (`CDp`).
* The modes, by the origin described above: for `bd.avl` the port gives a short
  period of −11.11 ± 4.31i and a Dutch roll of −1.52 ± 3.20i, AVL
  −10.92 ± 4.19i and −1.51 ± 3.20i.
* A command such as `ST` prints to the screen when the next line is not a file
  name. AVL takes any next line as the name; the port only one with a dot or a
  slash in its first word.
* A missing foil file is an error in the port; AVL continues with a flat plate.

The rates for these coefficient derivatives are normalized by b/(2V)
for roll and yaw and c/(2V) for pitch. The script also prints the eight
elevator B entries at this operating point. It gives the elevator a short
name in the temporary AVL input so AVL recognizes one continuous control.
For the full eight-by-eight A comparison it uses a second point at 10 m/s
and zero angle of attack and sideslip, where the two state axes coincide.
That case measures local derivatives off trim. The reported differences
are solver comparisons on one aircraft, without experimental error bounds.

The [Dutch-roll investigation](docs/flight-dynamics/README.md) compares
these results with flow5 v7.58, isolates the main wing's contribution to
yawing moment, and measures how each derivative changes the damping ratio.

* The default glider trims with a positive static margin and
  Cmα < 0, Cmq < 0, Clp < 0, Cnβ > 0.
* Zu = −2mg/u₀.
* The phugoid frequency matches the short-period-residualised approximation
  within 15%.
* All five modes are found: short period, phugoid, Dutch roll, roll damping
  and spiral.
* With elevator gains, the control derivative is nose-down for trailing edge
  down, and a step input pitches the aircraft nose-down.

## Performance

Measured on an i7-14650HX, release build.

| case | time |
|---|---|
| NACA 4412, 20-point viscous polar (Re 3e5, transition and stall) | < 0.1 s |
| 2D polar mesh: 2 foils × 6 Re × 57 points (684 points) | 1.4 s |
| T2 VLM2 polar of the flapped glider, 21 points (whole command) | 0.06 s |
| T7 trim, derivatives and modes (whole command) | 0.06 s |
| `PanelP1`, 7,896 unknowns, 15 operating points (single factorisation, unit-solution superposition) | 2.3 s |
| complete scripted study: XFoil polar, batch, XML import, T2, T7, T6 | 4.4 s |

**Engine speed against Fortran XFoil.** The XFoil engine keeps its own
optimisations: a cache-blocked BLSOLV, AVX2 kernels, a pipelined wake
computation and parallel sweeps. Whole-run benchmarks against the
gfortran-built Fortran XFoil are in `bench/run_bench.py`:
* exact mode is about 2.0× faster than double precision and 2.5× faster
  than single precision;
* default mode is about 4.2× and 5.1× faster.

**Parallelism controls** (environment variables, XFoil mode):

| variable | default | effect |
|---|---|---|
| `FOILEY_JOBS` | min(8, logical CPUs / 2) | parallel sweep chunks; `1` gives exact XFoil sweep semantics. Parallel chunks warm-start from other neighbours: bit-identical to the sequential sweep on 15 of 48 corpus cases, otherwise within 1.3e-4 scaled (F015 matrix). Stalled low-Re flow can have several solutions, and there a different start can give another one, or converge at other points |
| `FOILEY_STALL` | `1` | `0` lets every Newton iteration of a library analysis run to its limit instead of giving up when it stops converging. Retries of a failed point always run to the limit |
| `FOILEY_EXACT` | `0` | `1` keeps XFoil's own iteration in library analyses: no early give-up and no wake data shared between Reynolds numbers |
| `FOILEY_PIPELINE` | `1` | `0` disables the helper-thread pipelining of ASEQ (bit-identical either way, 48 of 48 corpus cases) |
| `FOILEY_FINE_PAR` | `0` | `1` enables intra-iteration parallelism |

**3D method details.** The panel method takes forces from the far field
(Kutta–Joukowski on the shed circulation) and moments from the integrated
pressures, as flow5 does. Far-field forces converge much faster with
chordwise panel count. Operating points of a polar share one LU factorisation;
polars over several speeds build one system per Prandtl–Glauert factor, in
steps of 0.005.

`PanelP1` uses three independent doublet values per triangle, linear
Galerkin test functions, and a wake tied to the actual trailing-edge values.
Select it in the GUI's method list or use `"method": "PanelP1"` in JSON jobs.
Its cost grows with three unknowns per triangle; start with fewer panels.

## Reference sources

The specs used for this work were taken from:

* **NACA families:** Abbott & von Doenhoff; NASA TM-4741; Ralph Carmichael's
  public-domain NACA456 (pdas.com), whose 6-series ε/ψ tables Foiley
  embeds, and whose NASA reference outputs are the test fixtures.

* **flow5:** github.com/techwinder/flow5, cloned into `refsrc/` (git-ignored).
* **xflr5 v6.61:** github.com/polmes/xflr5-ubuntu, a source mirror; xflr5
  itself is published only in SVN on SourceForge.
