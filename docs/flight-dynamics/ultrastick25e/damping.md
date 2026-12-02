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
