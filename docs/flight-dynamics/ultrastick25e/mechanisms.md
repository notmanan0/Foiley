# Why the Ultra Stick Dutch roll is too fast and too lightly damped

At 19 m/s Foiley VLM1 predicts a damping ratio of 0.151 and a damped period of 0.985 s. Powered flight identification gives 0.330 and 1.342 s. Substituting the two identified yaw-acceleration entries (response to lateral velocity and yaw rate) in the otherwise unchanged Foiley matrix gives 0.334 and 1.375 s. That accounts for most of the modal error at this condition. Substituting the yaw-rate entry alone raises the decay rate from 0.974 to 1.621 per second. Substituting the lateral-velocity entry alone lengthens the period to 1.337 s with almost unchanged decay rate. The baseline comparison also found low damping in AVL and flow5. [Matched comparison and individual matrix swaps](README.md)

## Controlled component runs

All perturbations hold speed, attitude, control geometry outside the stated change, CG, mass and inertia at the matched baseline. They isolate changes to the linearization at a common state. A modified aircraft could trim at a different state. The two moment derivatives below are in body axes, normalized by yaw inertia before solving the coupled roll–yaw equations. The input for Nᵥ is lateral velocity in m/s and the output is yaw moment divided by Izz in rad/s². Nᵣ has units of 1/s. More negative Nᵣ gives stronger aerodynamic yaw-rate damping. Period and damping ratio come from the complete lateral matrix.

| Configuration | Nᵥ | Nᵣ | Damping ratio | Damped period (s) |
|---|---:|---:|---:|---:|
| Flight identification | 1.300 | −3.090 | 0.330 | 1.342 |
| Foiley VLM1 baseline | 2.149 | −1.565 | 0.151 | 0.985 |
| Fin removed | 0.000 | −0.001 | — | — |
| Fin height ×0.8 | 1.425 | −1.028 | 0.123 | 1.197 |
| Fin height ×1.2 | 3.035 | −2.217 | 0.179 | 0.834 |
| Lowest 27 mm of fin clipped | 0.936 | −0.692 | 0.099 | 1.435 |
| Horizontal tail removed, fin retained | 1.298 | −0.967 | 0.115 | 1.230 |
| Axial slipstream, 2 N | 2.285 | −1.663 | 0.156 | 0.957 |
| Axial slipstream, 5 N | 2.474 | −1.801 | 0.162 | 0.922 |
| Axial slipstream, 10 N | 2.763 | −2.009 | 0.170 | 0.875 |
| Clipped fin plus 5 N slipstream | 1.079 | −0.797 | 0.106 | 1.346 |
| Added near-field induced-velocity moment | 2.186 | −1.588 | 0.151 | 0.979 |
| AVL, body off | 1.430 | −1.051 | 0.120 | 1.209 |
| AVL, area-equivalent body on | 0.962 | −0.966 | 0.126 | 1.436 |

The flight row uses published modal parameters and the rounded identified moment derivatives. Recomputing the mode from the rounded flight matrices gives 0.341 and 1.352 s. The fin-off run has a different, weakly unstable oscillation. The 27 mm cut is a proxy for buried area with the tip fixed. The two height changes keep sectional chords fixed. None of the three changes measures the actual exposed fin. [Flight-test paper, Eqs. 19 and 26 and Table 5](https://dept.aem.umn.edu/~mettler/Courses/AEM%205333%20%28spring%202013%29/AEM5333%20CourseDropbox/Week%207%20Identification/Ultrastick%20Identification/2012_AIAA_JA_SYSID.pdf)

### Fin and horizontal-tail junction

Removing the fin removes almost the entire modeled yaw moment in both perturbations. Weakening the fin brings the sideslip derivative down toward flight while making the damping deficit larger. The baseline ratio −Nᵣ/Nᵥ is 0.73 m, compared with 2.38 m for the flight-identified whole aircraft. A scalar multiplying fin effectiveness preserves this ratio. Contributions from different parts of the aircraft can cancel in the static derivative, so the flight ratio should not be interpreted as a physical fin moment arm.

The numerical treatment of the junction matters. With the horizontal tail removed, the horseshoe and ring methods agree to four decimal places on both derivatives. With both surfaces present, the original ring mesh gives Nᵥ = 0.665 and Nᵣ = −0.527. Increasing chordwise and spanwise counts by 50% gives 4.541 and −3.255. Raising the fin just 1 mm on the original ring mesh reverses both signs and eliminates the oscillatory pair. Raising it 5 mm yields 1.580 and −1.172. The same refinement moves the horseshoe solution by about 4% in both derivatives. This localizes a numerical sensitivity to the interacting surfaces. The specific offending panel, vortex or wake treatment remains unresolved. Matching flight with a chosen gap or mesh would hide that sensitivity.

### Fuselage

The baseline thin-surface calculation omits fuselage loads. In AVL, adding a slender body matched to the laboratory geometry's sectional areas and vertical centroids changes Nᵥ by −0.468 and Nᵣ by +0.086. Doubling the body elements from 24 to 48 changes either derivative by less than 0.003. Doubling the assumed end taper changes the static increment to −0.431. The static increments are roughly half the size of Foiley's +0.849 static error. They establish a plausible scale and direction for the omitted contribution. AVL itself crosses below the flight value, and a circular slender-body representation cannot resolve separated flow on the rectangular fuselage. Applying this delta directly to Foiley would require independent validation. In AVL the body actually slows exponential decay (0.631 to 0.554 per second) even as the damping ratio rises, because the oscillation frequency also falls.

Foiley's native thick-panel tests failed the baseline and refinement checks. At the common trim the quadrilateral method gives Cₘ = +2.17 with the body off, +109.98 with it on and +51.66 with halved longitudinal body spacing. The corresponding lift coefficients are −0.003, 0.148 and 0.301 against a trim target of 0.280. The triangular method also gives implausible pitching moments (+4.04 off, +6.86 on). These runs used explicitly closed rectangular sections and end caps. The XML importer takes absolute spanwise coordinates when constructing mirrored body frames, which also needs a regression case for the lab file's full contours. The native failures persist with the import bypass. A defensible native body increment requires a working wing-only control and converged coupled-body pressures.

### Propeller and moment recovery

The axial-wash experiment uses the lab's 12-inch prop diameter and a contracted actuator-disk far wake. It adds prescribed axial velocity to the panel boundary condition and local bound-vortex force on surfaces inside the wake. At 5 N, moving the axis from 35 mm height to zero and reducing the finite-difference step tenfold have negligible effect at the precision reported. The zero-wash reconstruction checks all 16 baseline matrix entries to 1e−7. Thrust levels are sensitivity cases. The flight paper reports 70% throttle, which does not establish thrust at 19 m/s. This experiment omits swirl, oblique inflow, direct propeller side force and moment, and wake dynamics. [Lab propulsion definition](https://github.com/UASLab/OpenFlightSim/blob/b020511223946b8642c73a35eacd17c4d5c09ddf/Simulation/aircraft/UltraStick25e/Propulsion.xml)

The 5 N case recovers 15% of the missing yaw-rate derivative magnitude and increases the sideslip error by 0.325. Even 10 N recovers only 29% while further shortening the period. The clipped-fin plus 5 N run nearly matches the flight period and gives only one third of the flight damping ratio. Adding a near-field induced-velocity contribution to the recovered moment in a separate unpowered calculation recovers about 1.5% of the yaw-rate deficit. Neither axial wash nor that moment correction explains the measured decay on its own.

## Repair and validation plan

1. **Make the tail solution repeatable.** Reconstruct the physical exposed fin and tail intersection from geometry, including incidence, root contour and body roof. Inspect control-point distances to bound and trailing vortex segments. Check per-surface loads under sideslip and imposed yaw rate. Run three successive refinements, junction-position perturbations and both lattice methods on the isolated fin, fin–tail pair and assembled aircraft. A proposed numerical gate is under 5% change in both derivatives on successive refinements with stable signs and no discontinuous load jumps. Establish mesh convergence before choosing an aerodynamic correction.
2. **Recover a credible power-off body increment.** Preserve the full FLATPANELS contour through import and test closed surface area, normals and volume. Verify pressure loads first on a simple body and on the wing-only control, then on the assembled aircraft. Require integrated forces and moments to converge with axial and circumferential refinement. Compare power-off sideslip slopes for the exposed fin and complete aircraft to independent measurements. Use AVL's body increment as a cross-check.
3. **Separate powered damping from static stability.** Obtain cruise RPM, thrust, trim and the actual test CG. Measure matched power-off and power-on side force and yaw moment in static sideslip and in forced yaw oscillation near the observed Dutch-roll frequency (4.68 rad/s). Vary frequency and use independent sideslip and rate excitation to distinguish rate damping from phase-lagged sideslip forces. Record fin inflow and propeller lateral loads if possible. Use those increments to decide whether a direct propeller-force, swirl or unsteady aerodynamic model is warranted.
4. **Validate the assembled aircraft on held-out maneuvers.** Compare yaw and roll time histories, decay rate and damped period on independent rudder/aileron doublets. Include side force and roll–yaw coupling, the identified parameter uncertainty and the tested trim range. Set flight acceptance margins from repeat-flight scatter or identification confidence bounds. A revision should improve both decay and period without retuning between runs. Until power-separated measurements exist, the residual damping has no unique physical attribution.

## Reproduction

Generate the matched case with the [flight benchmark](README.md#sensitivity-and-reproduction). With its output at MATCHED and the original laboratory XML at LAB.xml, run the following from the repository root with paths adjusted to the local binaries.

```text
python bench/ultrastick_components.py --project MATCHED/run.foiley --geometry LAB.xml --foiley target/release/foiley.exe --work target/us-components
python bench/ultrastick_avl_body.py --matched MATCHED --geometry LAB.xml --avl target/avl352.exe --work target/us-components/avlbody
cargo run --release -p foiley-app --example ultrastick_inflow -- MATCHED/run.foiley
cargo run --release -p foiley-app --example ultrastick_inflow -- target/us-components/exposed_fin/out.foiley
```

The [numerical results](components.json) include the native matrices, eigenvalues and rejected pressure-panel controls. The slipstream example prints stability-axis matrices. The Python component script's `metrics` function applies the body-axis and inertia transformations for the table.
