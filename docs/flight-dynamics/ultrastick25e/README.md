# Ultra Stick 25e Dutch roll against flight data

The [junction fix and Flight 20 replay](validation.md) give the updated
predictions. The original three-solver benchmark below records the pre-fix
baseline at commit `8433dc2`.

The [component tests and repair plan](mechanisms.md) examine the fin, tail junction,
fuselage and axial propeller slipstream at this flight condition.

AVL 3.52 was closest on damped period. flow5 v7.58 was closest on damping
ratio by 0.0033 over Foiley VLM1. All three substantially underpredicted
the flight-identified damping. The same rankings held in a finer-mesh run
and when shifting the estimated longitudinal CG by 5 mm in either direction.

| 19 m/s, original 1,309-panel mesh | Dutch-roll pole (1/s) | Damping ratio | Damped period (s) | Period error |
|---|---:|---:|---:|---:|
| Flight identification | −1.64 ± 4.68i | 0.330 | 1.342 | — |
| Foiley | −0.974 ± 6.380i | 0.151 | 0.985 | −26.6% |
| AVL | −0.631 ± 5.196i | 0.120 | 1.209 | −9.9% |
| flow5 | −0.983 ± 6.297i | 0.154 | 0.998 | −25.6% |

Dorobantu and colleagues identified the mode from powered flight-test
frequency sweeps near 19 m/s at 70% throttle and checked the model against
separate doublet maneuvers. Table 5 gives natural frequency 4.96 rad/s and
damping ratio 0.33. The corresponding oscillation period is
2π/(4.96√(1−0.33²)) = 1.342 s. The 1.27 s in the table equals 2π/4.96.
As a cross-check, using the rounded identified lateral matrix from Eq. 26
and the inertia matrix from Eq. 19 yields a damped period of 1.35 s.
[Flight-test paper, Tables 1 and 5](https://dept.aem.umn.edu/~mettler/Courses/AEM%205333%20%28spring%202013%29/AEM5333%20CourseDropbox/Week%207%20Identification/Ultrastick%20Identification/2012_AIAA_JA_SYSID.pdf)

## What was matched

All three runs use the lab's published wing and tail geometry, a mass of
1.959 kg and the paper's swing-test moments of inertia. In kg m², these are
Ixx = 0.089, Iyy = 0.144, Izz = 0.162 and Ixz = 0.014. The paper gives
S = 0.31 m², b = 1.27 m and c = 0.25 m. The lab's component mass file
supplies the CG estimate (0.22242, 0, 0.02717) m in geometry coordinates.
Its listed masses sum to 1.793 kg, so the mass file represents a different
loading from the flight article. The density assumption is 1.225 kg/m³.
[Lab geometry](https://github.com/UASLab/OpenFlightSim/blob/b020511223946b8642c73a35eacd17c4d5c09ddf/AeroDefinitions/XFLR5/UltraStick25e/UltraStick25e.xml)
· [Lab mass file](https://github.com/UASLab/OpenFlightSim/blob/b020511223946b8642c73a35eacd17c4d5c09ddf/AeroDefinitions/AVL/UltraStick25e/def/UltraStick25e.mass)

The benchmark solves lift = weight and zero pitching moment in Foiley, then
passes the same operating point and geometry to AVL and flow5. At zero
sideslip this gives α = 4.001° and an equivalent horizontal-tail incidence
of −2.409°. Tail incidence approximates the flight elevator trim. The target
lift coefficient is 0.28027. Residual pitching moment coefficients are below
0.001 in all three solvers. The model uses symmetric camber lines and omits
fuselage aerodynamic loads, landing gear, propeller slipstream and viscous
effects. Differences from flight include these shared assumptions and
flight-identification uncertainty. This case does not isolate their individual
contributions. The small difference between flow5 and Foiley is a numerical
ranking, with no established statistical significance.

## Sensitivity and reproduction

| Change from original | Foiley ζ / period (s) | AVL ζ / period (s) | flow5 ζ / period (s) |
|---|---:|---:|---:|
| 2,848 panels | 0.149 / 1.001 | 0.125 / 1.159 | 0.155 / 1.019 |
| CG 5 mm forward | 0.166 / 0.978 | 0.121 / 1.205 | 0.169 / 0.990 |
| CG 5 mm aft | 0.152 / 0.986 | 0.119 / 1.213 | 0.156 / 0.998 |

The fine mesh multiplies the lab's spanwise and chordwise panel counts
by 1.5 and rounds to the nearest integer (ties to even). Each case is
retrimmed. The 5 mm offsets probe sensitivity and have no interpretation
as confidence bounds.

Run the [comparison script](../../../bench/ultrastick_flight_test.py) with Python
and NumPy. Supply the two upstream files linked above and paths to the three
executables. The script writes native inputs and outputs into a new work directory.

```text
python bench/ultrastick_flight_test.py --geometry UltraStick25e.xml --mass UltraStick25e.mass --work target/us25e-flight --foiley target/release/foiley.exe --avl target/avl352.exe --flow5 target/flow5_v7.58_win64/flow5.exe
```

The [results](results.json) include poles, signed errors and the nominal Foiley
lateral matrix. The [AVL state matrix](avl.sys) and [flow5 run log](flow5.log)
give the independently computed native matrices.

## Which lateral matrix terms change the damping?

At 19 m/s the flight-identified yaw-rate feedback is stronger than Foiley's,
and the yaw acceleration per unit lateral velocity is weaker. Substituting
only the first term nearly matches the observed decay rate. Substituting
only the second nearly matches the observed period.

The matrices below use body axes, with rows corresponding to the derivatives
of lateral velocity v (m/s), roll rate p (rad/s), yaw rate r (rad/s), and
bank angle φ (rad). Columns use the same state order. Entries show
**Foiley → flight identification**.

| Equation | v | p | r | φ |
|---|---:|---:|---:|---:|
| dv/dt | −0.301 → −0.640 | 1.357 → 0.460 | −18.744 → −18.210 | 9.783 → 9.500 |
| dp/dt | −0.231 → −1.841 | −13.116 → −12.504 | 0.893 → 3.614 | 0 → 0 |
| dr/dt | 2.130 → 1.142 | −2.152 → −0.215 | −1.488 → −2.779 | 0 → 0 |
| dφ/dt | 0 → 0 | 1 → 1 | 0.0699 → 0.0300 | 0 → 0 |

Foiley's saved matrix uses stability axes. The similarity transformation
rotates p and r by the Foiley trim angle of attack (4.001°) and maps
φ_body = φ_stability / cos(α) for level, wings-level flight. The paper
identifies M dx/dt = A′x. Solve M A = A′ with the printed Eq. 19 inertia
matrix and Eq. 26 coefficients. Heading can be dropped because its column
is zero. The transformed Foiley pole equals the saved pole. The printed
flight matrices yield −1.6845 ± 4.6478i per second, ζ = 0.3407 and
T = 1.3519 s. The separately tabulated modal reference is ζ = 0.33 and
T = 1.3419 s. Use the reconstructed endpoint when comparing matrix swaps.

Each row below starts independently from Foiley. Only changed entries are shown.

| Entry replaced | Damping ratio | Change in damping ratio | Decay rate (1/s) | Damped period (s) |
|---|---:|---:|---:|---:|
| Foiley baseline | 0.1510 | — | 0.9744 | 0.9849 |
| dv/dt from v | 0.1759 | +0.0249 | 1.1427 | 0.9823 |
| dv/dt from p | 0.1492 | −0.0018 | 0.9633 | 0.9842 |
| dv/dt from r | 0.1534 | +0.0024 | 0.9763 | 0.9992 |
| dv/dt from φ | 0.1509 | −0.0001 | 0.9737 | 0.9850 |
| dp/dt from v | 0.1191 | −0.0319 | 0.8155 | 0.9242 |
| dp/dt from p | 0.1509 | <0.0001 in magnitude | 0.9749 | 0.9841 |
| dp/dt from r | 0.1885 | +0.0376 | 1.2396 | 0.9731 |
| dr/dt from v | 0.2031 | +0.0521 | 0.9747 | 1.3369 |
| dr/dt from p | 0.1470 | −0.0040 | 0.9382 | 0.9953 |
| dr/dt from r | 0.2497 | +0.0987 | 1.6210 | 0.9995 |
| dφ/dt from r | 0.1495 | −0.0015 | 0.9642 | 0.9852 |
| Joint check, dr/dt from v and r | 0.3342 | +0.1832 | 1.6200 | 1.3751 |
| Full flight matrix | 0.3407 | +0.1898 | 1.6845 | 1.3519 |

The explicit A entries already include roll–yaw inertia coupling. A second
check swaps entries in A′ one at a time using the same M on both sides.
Replacing the dimensional yaw-moment term Nr alone changes ζ from 0.1510
to 0.2657. Replacing Np alone gives 0.1471. The result identifies which
linear-model terms drive the discrepancy on this aircraft. It does not assign
the missing yaw damping to a particular surface or to propeller slipstream.
Single-entry changes depend on the baseline and interact when combined.

Reproduce both tables with `python bench/ultrastick_matrix_swaps.py`.
