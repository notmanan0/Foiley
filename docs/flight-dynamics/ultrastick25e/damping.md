# Why the junction change reduces Dutch-roll damping

At the original 19 m/s trim, cross-surface vortex-core smoothing reduces the fin's resisting yaw moment during a yaw-rate perturbation. The horizontal tail and fin interact through each other's trailing vortices. Smoothing those interactions weakens the modeled increase in fin effectiveness caused by the horizontal tail. This improves numerical repeatability but also removes a contribution to aerodynamic damping.

## Switches in the aerodynamic solve

Each run uses identical aircraft geometry, mesh, mass properties, velocity, incidence, axes and moment integration. Only selected source-to-target influence coefficients change before refactoring the vortex system. Body-axis Nᵣ is the derivative of aerodynamic yaw moment divided by Izz, before solving the coupled roll–yaw equations. Positive decay rate is minus the real part of the Dutch-roll pole.

| Cross-surface influence regularized | Decay rate (1/s) | Damping ratio | Period (s) | Fin contribution to Nᵣ (1/s) |
|---|---:|---:|---:|---:|
| None (original) | 0.9744 | 0.1510 | 0.9849 | −1.5523 |
| Horizontal tail acting on fin only | 0.7046 | 0.1284 | 1.1541 | −1.1191 |
| Fin acting on horizontal tail only | 0.6622 | 0.1235 | 1.1811 | −1.0633 |
| Both directions between the tails | 0.6412 | 0.1215 | 1.1996 | −1.0292 |
| Remaining cross-surface interactions only | 0.9759 | 0.1511 | 0.9843 | −1.5523 |
| Trailing legs only, all cross-surface pairs | 0.6406 | 0.1213 | 1.1991 | −1.0281 |
| Bound segments only, all cross-surface pairs | 0.9641 | 0.1503 | 0.9904 | −1.5340 |
| All (PR version) | 0.6415 | 0.1215 | 1.1986 | −1.0292 |

The two directions interact, so the two single-direction changes cannot be added. Across all eight combinations of those two switches and the remaining pairs, the order-averaged decay changes are −0.146/s for tail-to-fin, −0.188/s for fin-to-tail and +0.001/s for the other pairs. The receiving fin accounts for 98.7% of the total change in Nᵣ. Of the fin's change, 53% is in the lowest quarter of its span and 80% in the lower half (strips assigned by their centres). With 1.5× chordwise and spanwise panel counts, trailing-leg smoothing alone gives 0.6460/s and the complete change gives 0.6466/s. The nominal result therefore persists on the finer mesh.

At cross-surface core radii of 0.25, 0.5, 1, 2 and 4 source-strip widths the nominal decay rates are 0.841, 0.758, 0.691, 0.642 and 0.609/s. Returning to the original core gives 0.974/s. Powered flight identification gives 1.637/s. Varying the core size over these cases cannot recover the missing flight damping.

## Which stability derivatives transmit the change

Transform both full lateral matrices into body axes and remove the roll–yaw inertia coupling. Substitute all 512 subsets of their nine aerodynamic entries. Averaging each entry's marginal effect over all substitution orders allocates the complete decay change without treating single-entry swaps as additive.

| Body-axis entry | Original | Revised | Contribution to decay change (1/s) |
|---|---:|---:|---:|
| Nᵣ, yaw moment from yaw rate | −1.565 | −1.036 | −0.259 |
| Yᵥ, lateral force from lateral velocity, per unit mass | −0.301 | −0.200 | −0.050 |
| Lᵥ, roll moment from lateral velocity, per roll inertia | −0.566 | −0.741 | −0.019 |
| Nᵥ, yaw moment from lateral velocity, per yaw inertia | 2.149 | 1.392 | −0.014 |
| Remaining five entries combined | | | +0.009 |
| **Total** | | | **−0.333** |

Nᵣ accounts for 78% of the lost decay and Yᵥ accounts for another 15%. The reduction in Nᵥ explains +0.228 s of the net +0.214 s period change. Replacing just the revised Nᵣ with its old value gives 0.898/s decay, damping ratio 0.170 and period 1.205 s. This separates the channels mathematically. As an aerodynamic fix it would require independent evidence for the additional rate-dependent moment.

## Physical interpretation and decision

An isolated vertical fin above an ideal infinite slip wall provides an inviscid check on the direction of the effect. A mirror vortex system enforces zero normal induced velocity at the wall. The control uses an identical fin in free space. Both keep the same body yaw axis, speed, fin dimensions and moment reference, with the undisturbed stream parallel to the wall. The aircraft has a finite, inclined horizontal tail and a fuselage, so this is an idealized reference for fin augmentation. The free and wall calculations are reproducible using the commands below.

With parallel inflow the isolated fin contributes Nᵣ = −1.019/s and the fin on the ideal wall gives −1.734/s. Repeating the full-aircraft calculation with this same inflow gives −1.629/s on the fin with the original core and −1.084/s with the revised core. Expressed as fractions of the isolated-to-wall increment, those are 85% and 9%. The finite tail's true fraction is unknown. Convergence at two strip widths does not establish the correct amount on this aircraft. Even reinstating all the original modeled augmentation leaves a substantial powered-flight decay deficit. Distinguishing actual endplate loading from an additional yaw-rate-dependent force requires an independent finite-tail reference or matched component data. The draft has demonstrated junction repeatability and improved period, but the damping result does not justify selecting the new core size for physical accuracy.

## Reproduce

Use the pre-change matched project and the revised project at the identical trim and mesh. Repeat with the corresponding fine-grid projects. The attribution script checks the reconstructed change against the native matrix entries to an absolute tolerance of 1e−6 and checks that all marginal contributions sum to the observed changes.

```text
cargo build --release -p foiley-app --example ultrastick_damping
target/release/examples/ultrastick_damping.exe OLD/run.foiley > blocks.jsonl
python bench/ultrastick_damping.py OLD/run.foiley NEW/run.foiley blocks.jsonl
target/release/examples/ultrastick_damping.exe OLD/run.foiley fin-free
target/release/examples/ultrastick_damping.exe OLD/run.foiley fin-wall
target/release/examples/ultrastick_damping.exe OLD/run.foiley aircraft-parallel
```

## AVL treatments at the matched 19 m/s trim

The VLM1 experiment crosses four independent changes on the nominal full aircraft and on the fin plus horizontal tail. It runs all 16 combinations, including the current solver, plus two controls that change moment recovery while retaining the Trefftz total force. Geometry, operating point, mass, inertia and CG come from the original matched project. No flight measurements enter the aerodynamic solve.

- **Core** uses the Leishman fourth-power velocity law on straight horseshoes interacting across different surfaces. It uses the same two-source-strip-width radius as the current solver. The original self-surface influence is retained.
- **Stations** samples the boundary condition and applies the force halfway in cosine angle across each spanwise strip. The panel edges stay fixed.
- **Incidence** lays the tilted tail's chordwise vortices and wake origins along the x direction from each section's leading edge. The incidence remains in the boundary-condition normals.
- **Loads** includes local vortex-induced velocity in the force at the bound vortex and integrates that force and its moment. The source's own bound segment is excluded at its force station and its trailing legs are included. The moments-only control uses the same moment and retains Foiley's total-force recovery.

These choices follow the released AVL 3.52 equations in `aic.f`, `amake.f` and `aero.f`. The station and incidence experiments assume the matched project's untwisted, straight section intervals and symmetric airfoils. [AVL 3.52 source](https://web.mit.edu/drela/Public/web/avl/avl3.52.tgz)

### Complete aircraft and flight replay

| Treatment | Nᵥ | Nᵣ (1/s) | Period (s) | Damping ratio | Yaw-rate RMSE (rad/s) |
|---|---:|---:|---:|---:|---:|
| Original Foiley | 2.149 | −1.565 | 0.985 | 0.1510 | 0.2167 |
| Current smoothing | 1.392 | −1.036 | 1.199 | 0.1215 | 0.1723 |
| Core only | 1.451 | −1.077 | 1.178 | 0.1246 | 0.1770 |
| Stations only | 1.255 | −0.936 | 1.260 | 0.1163 | 0.1600 |
| Incidence only | 1.394 | −1.037 | 1.198 | 0.1217 | 0.1723 |
| Loads only | 1.479 | −1.091 | 1.171 | 0.1235 | 0.1789 |
| Moments only | 1.479 | −1.091 | 1.171 | 0.1230 | 0.1790 |
| All four | 1.431 | −1.052 | 1.194 | 0.1223 | 0.1736 |
| Native AVL | 1.430 | −1.051 | 1.209 | 0.1205 | — |
| Native flow5 | 2.149 | −1.518 | 0.998 | 0.1543 | — |
| Flight identification | 1.300 | −3.090 | 1.342 | 0.3300 | — |

At fixed circulation treatment, adding induced velocity to moment recovery moves the body-axis roll-rate derivative Nₚ from −1.151 to −0.772 per second. All four changes give −0.7064 against AVL's −0.7066. Across all 18 trial configurations, damping ratios span 0.1163–0.1283. The largest value comes with a shorter 1.134 s period and a yaw-rate error of 0.1877 rad/s. The nominal AVL comparisons establish numerical agreement only. [Native solver and flight comparison](README.md)

The replay pools three equal-length, previously defined rudder-doublet windows from Flight 20. Every matrix uses the same published rudder input column, actuator, delay and measured initial state. The station change alone reduces both roll- and yaw-rate error in each window, but weakens free-mode damping and changes the isolated-fin Nᵥ from 1.299 to 1.174. The core change raises yaw-rate error in each window. These comparisons validate the lateral A matrix at this trim. [Replay protocol](validation.md)

### Tail-pair acceptance

| Nominal fin and horizontal tail | Yᵥ | Yᵣ | Nᵥ | Nᵣ | Increase in damping magnitude over fin alone |
|---|---:|---:|---:|---:|---:|
| Current smoothing | −0.1919 | 0.1398 | 1.3914 | −1.0355 | 7.1% |
| Core only | −0.1995 | 0.1451 | 1.4500 | −1.0765 | 11.3% |
| All four | −0.1825 | 0.1332 | 1.3250 | −0.9861 | 12.5% |
| Native AVL | −0.1823 | 0.1331 | 1.3233 | −0.9850 | 12.4% |
| Native flow5 | −0.2922 | 0.2098 | 2.1493 | −1.5642 | 61.8% |

With the core alone, the four nominal derivatives agree with AVL within 9.6%, and their percentage gains over the isolated fin agree with AVL's gains within 9.9% relative. The magnitudes are 30.9–32.5% below flow5. The isolated wing and fin reproduce all nine pre-junction lateral aerodynamic derivatives to 1e−12 absolute. From 1.5× to 2× panel counts in each direction, nominal Nᵥ changes 1.68% and Nᵣ changes 1.52%. Moving the fin ±1 mm preserves the signs on all three meshes.

All four AVL treatments together reproduce each nominal AVL tail-pair derivative within 0.14%, but alter the isolated wing and fin. Even at 2× resolution the native tail-pair Nᵥ values are 1.404 for AVL and 1.883 for flow5. Their 10% intervals are disjoint. The cross-surface core is available for experiments through the plane library and the example. The production default remains the existing treatment. The finite-tail evidence and the flight replays do not support promoting a replacement.

The remaining modal gap cannot be assigned to individual omitted mechanisms from these data. In the original fixed-trim sensitivity runs, prescribed 2–10 N axial wash raised the damping ratio by 0.005–0.019. Adding AVL's area-equivalent fuselage raised it by 0.006 while weakening Nᵣ. Viscous and unsteady loads have no independently measured increment here. [Component evidence](mechanisms.md)

### Reproducing the factorial trial

Use the original lifting-surfaces-only matched project and the archived Flight 20 log. The driver checks the original 4×4 body-axis A matrix against the native project, checks the current treatment against the existing block diagnostic, and writes the nine aerodynamic derivatives, modal results and individual replay errors to JSON. The 108 control runs cover nominal factorial comparisons, isolated surfaces, mesh refinement and ±1 mm fin offsets.

```text
cargo build --release -p foiley-app --example ultrastick_damping
target/release/examples/ultrastick_damping.exe target/ultrastick/matched/run.foiley avl-trial 0 tail_pair core
python bench/ultrastick_avl_trials.py --project target/ultrastick/matched/run.foiley --executable target/release/examples/ultrastick_damping.exe --log target/ultrastick/flightlogs/20_thor_flight20_olpyr_doublet_2011_07_26.mat --output target/ultrastick/avl-treatments.json
```
