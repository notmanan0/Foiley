# Ultra Stick junction convergence and open-loop flight replay

The revised Foiley model improves the Dutch-roll period and the predicted yaw and roll rate histories on three powered rudder doublets. Its free response decays even more slowly than before. These are distinct results. A good forced-response fit can coexist with excessive persistence after a disturbance.

The [damping investigation](damping.md) traces the regression to the trailing vortices at the fin–horizontal-tail junction and quantifies the change in load on the fin.

| At 19 m/s | Damped period (s) | Decay rate (1/s) | Damping ratio |
|---|---:|---:|---:|
| Powered flight identification | 1.342 | 1.637 | 0.330 |
| Original Foiley VLM1 | 0.985 | 0.974 | 0.151 |
| Revised Foiley VLM1, retrimmed | 1.199 | 0.642 | 0.121 |
| AVL 3.52 at the revised trim | 1.210 | 0.630 | 0.120 |
| flow5 7.58 at the revised trim | 0.992 | 1.007 | 0.157 |

## Tail junction

The finite-core regularization used when two different lifting surfaces influence one another now scales with the transverse width of the source panel. The scale of two strip widths follows the default cross-component setting in AVL 3.52 (`avl.f` and `aic.f`). Foiley retains its existing vortex velocity law. The regularization suppresses the very large velocity a filament can otherwise induce at a nearby control point of a different surface. It applies during assembly and residual checks, including assembly using a relaxed wake. It does not add physical yaw damping.

Thirty-six fixed-trim runs cover the isolated fin, fin with horizontal tail, and complete aircraft, both lattice methods, four mesh densities, and fin offsets of 1 and 5 mm. With both tails present the methods now agree closely. On the complete original mesh the horseshoe method predicts body-axis Nᵥ = 1.392 and Nᵣ = −1.036. The ring method gives 1.383 and −1.029. On the doubled mesh these become 1.417 and −1.051, and 1.395 and −1.036. Moving the fin 1 mm now changes each value by under 0.2%, preserving both signs. The ring method previously reversed both signs. No flight data were used to set the core size.

The physical geometry remains approximate. The lab describes its XML as a rough model with surrogate tail sections. An additional experiment intersected the fin root chord by chord with the reconstructed box fuselage. The resulting warped strips made horseshoe derivatives change sign under refinement. That experimental clipping rule was discarded. An as-built tail junction and a compatible lifting-surface mesh remain open work. [Lab geometry](https://github.com/UASLab/OpenFlightSim/blob/b020511223946b8642c73a35eacd17c4d5c09ddf/AeroDefinitions/XFLR5/UltraStick25e/UltraStick25e.xml)

## Fuselage

Full symmetric FLATPANELS contours now import as one ordered half contour with the appropriate centreline intersections. The surface mesh samples its linear facet boundaries, preserves mirrored face winding and orients blunt end caps outward. A closed 3 × 2 × 2 box regression checks area 32 and signed volume 12 at three resolutions. The plane test suite also includes analytic sphere pressure and potential convergence for the linear-doublet method.

The assembled Ultra Stick still fails the constant-doublet pressure check. With the fuselage off, nominal/1.5×/2× meshes give pitching moments of +2.174, −0.013 and +1.636 at a common operating point trimmed in VLM. With the body on the corresponding values are +209.6, −205.4 and +2798.7. The main wing by itself gives lift coefficients 0.289 and 0.292 at nominal and 1.5× resolution. Adding both tails produces −0.003 and 0.291. The underlying problem already appears with the body removed. The results do not support a native pressure-based correction to Nᵥ or Nᵣ. The earlier AVL body estimate remains an independent sensitivity check. [Component tests](mechanisms.md)

## Powered and unpowered evidence

The University of Minnesota archive contains actual 25e motor data and flight responses. Flight 20 includes sideslip, rates, controls and an ESC record. Among 979 ESC samples within 1.5 percentage points of 70% throttle, reported RPM has a median of 3,815 and a 10th–90th percentile range of 3,723–3,948. The ESC time field is a separate unit-step index. This summary is conditional on logged ESC throttle across the record. It does not establish maneuver-synchronized shaft speed or thrust. Flight 25 also includes motor data, but its file is labelled elevator multisine and its flight card specifies a rudder multisine. Its approximately 0.017 rad peak-to-peak airborne rudder travel does not verify the advertised 3-degree excitation. [Flight 20 and source files](https://conservancy.umn.edu/items/b083171e-ad08-4ba9-ab3f-8eae45795848) · [Flight 25 and source files](https://conservancy.umn.edu/items/36ff617e-1053-42a6-8bd4-fcea7ce1bcad)

The identification paper describes static tunnel tests on the **Ultra Stick Mini** and rate derivatives from the **Ultra Stick 120**. Its powered 25e model represents one nominal condition. The 25e glide tests measure drag. The publicly documented power-off stall sequences in Flights 34/35 involve large excursions and pilot recovery. None of those tests supplies matched, small-disturbance power-on/off yaw moments at 19 m/s. A synchronized thrust record, actual test CG and fin-inflow measurements were not located. The powered damping deficit therefore remains unassigned. [Identification paper, section III](https://dept.aem.umn.edu/~mettler/Courses/AEM%205333%20%28spring%202013%29/AEM5333%20CourseDropbox/Week%207%20Identification/Ultrastick%20Identification/2012_AIAA_JA_SYSID.pdf) · [25e glide study](https://conservancy.umn.edu/server/api/core/bitstreams/8cd1594a-82d5-449d-a5fd-ffa06c61ce59/content) · [Flights 34/35 report](https://conservancy.umn.edu/bitstreams/fb41918d-84e9-41a4-9b06-7187cecdbd04/download)

## Held-out rudder doublets

Flight 20 used a 1.5-degree open-loop rudder doublet at +8 seconds after each engagement, between elevator and aileron doublets. Three complete 3.5-second scoring windows had mean airspeed within 2 m/s of nominal and effectively constant commanded aileron. Their mean airspeeds were 18.41, 17.62 and 17.94 m/s. Every model uses the same measured initial perturbations, published rudder B column, actuator model and delay. This tests the lateral A matrix with common input authority. It is not an end-to-end validation of a Foiley-generated B matrix. The archived doublets were excluded from model selection and coefficient fitting.

| Pooled RMSE (rad/s) | Roll rate | Yaw rate |
|---|---:|---:|
| Original Foiley | 0.273 | 0.217 |
| Revised Foiley | 0.261 | 0.172 |
| Revised Foiley plus flight-identified Nᵣ | 0.264 | 0.190 |
| Full published flight matrix | 0.236 | 0.186 |

Using the single identified Nᵣ in the revised model as a diagnostic brings the decay rate to 1.635/s and the period to 1.243 s at the common trim. It also worsens yaw-rate replay error relative to the revised aerodynamic model. This aircraft-specific substitution remains outside the solver. Free sinusoid fits to the short post-release segments give periods of 1.630, 1.313 and 1.344 s and decay rates of 0.909, 2.319 and 0.735/s. Gusts, intervening aircraft motion and fewer than two cycles limit what those fits establish about damping or repeat-flight acceptance bounds. [Individual scores and fits](replay.json)

## Reproduction

Build the revised Foiley CLI and run the [three-solver comparison](README.md#sensitivity-and-reproduction) to generate a retrimmed project. With Python, NumPy and SciPy, run the following commands using the published MATLAB file and the actual paths to the executable and projects. Use the original matched project for exact fixed-trim junction numbers and the revised retrimmed project for the flight replay. `results.json` in this directory is the frozen baseline.

```text
python bench/ultrastick_junction.py --project MATCHED/run.foiley --foiley target/release/foiley.exe --work target/us-junction
python bench/ultrastick_replay.py thor_flight20_olpyr_doublet_2011_07_26.mat RETRIMMED/run.foiley
cargo test --release -p foiley-plane
```
