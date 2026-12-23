# Yaw damping and Dutch roll on the flapped aircraft

All three runs used the 634-element inviscid horseshoe lattice, the same
reference dimensions, CG and rigid-body inertia, 9.323718° angle of attack,
5.637940 m/s, zero sideslip, and neutral controls. This is Foiley's trim.
At this point AVL gives Cm = −0.00848 and flow5 gives Cm = −0.000213.
AVL body elevation was set equal to angle of attack for level flight.
The reported period is the damped period, 2π divided by the imaginary
part of the eigenvalue. The half-life is ln(2) divided by the decay rate.

The Foiley numbers on this page, and its trim, are those of the investigation.
Foiley 2.1 has the induced velocity it recommended, the inertia of the air that
moves with the surfaces, and the camber's slope at the control points. At this
point its VLM1 gives Cnp = −0.09606, Cnr = −0.04392 and a Dutch roll of
−1.2205 ± 2.1012i (damping ratio 0.502, half-life 0.568 s).

| Solver | Cnp | Cnr | Dutch-roll eigenvalue (1/s) | Damping ratio | Period (s) | Amplitude half-life (s) |
|---|---:|---:|---:|---:|---:|---:|
| Foiley VLM1 | −0.14731 | −0.03192 | −1.3305 ± 2.0640i | 0.542 | 3.04 | 0.521 |
| AVL 3.52 | −0.08976 | −0.04241 | −1.1475 ± 2.0346i | 0.491 | 3.09 | 0.604 |
| flow5 v7.58 VLM1 | −0.00839 | −0.03196 | −0.7496 ± 1.9866i | 0.353 | 3.16 | 0.925 |

## Where the yaw moment comes from

The [moment diagnostic](../../crates/app/examples/yaw_moments.rs) keeps the Foiley mesh,
CG, circulation solution and rate perturbations identical. It recomputes
each panel's contribution to yawing moment three ways, then sums by surface.
Rates are applied about stability axes and the coefficients use pb/(2V)
and rb/(2V). With ±0.01 rad/s the baseline reproduces the production
derivatives to the displayed precision.

* Foiley uses freestream plus the local air velocity from rigid-body rotation
  in the bound-vortex force. Its far-field induced-force calculation contributes
  to total force, while the yaw moment comes from the panel forces.
* The second integration adds the velocity induced by the horseshoes at
  each bound-vortex midpoint. AVL includes this velocity when computing the
  force that contributes to moment. This experiment uses Foiley's vortex
  geometry and core model throughout. [AVL source distribution](https://web.mit.edu/drela/Public/web/avl/)
* The third uses the local speed with the unperturbed wind direction in the
  force cross product, matching the force law in flow5's VLM1 on-body moment
  integration. Circulation still responds to the imposed rotation.
  [flow5 quad analysis source](https://github.com/techwinder/flow5/blob/v7.58/flow5-lib/analysis3d/p4analysis.cpp)

| Quantity and receiving surface | Foiley | With induced velocity | Fixed wind direction |
|---|---:|---:|---:|
| Cnp, main wing | −0.13830 | −0.08583 | +0.00027 |
| Cnp, horizontal tail | −0.00044 | −0.00007 | −0.00010 |
| Cnp, fin | −0.00857 | −0.00897 | −0.00857 |
| **Cnp, total** | **−0.14731** | **−0.09488** | **−0.00839** |
| Cnr, main wing | −0.00004 | −0.01045 | −0.00009 |
| Cnr, horizontal tail | −0.00009 | −0.00005 | −0.00008 |
| Cnr, fin | −0.03179 | −0.03317 | −0.03179 |
| **Cnr, total** | **−0.03192** | **−0.04367** | **−0.03196** |

The main wing produces almost all the change in both derivatives. In roll,
the local air velocity tilts in opposite directions on the two semispans.
The resulting fore-and-aft force difference acts through a long spanwise
lever arm. Holding wind direction fixed removes almost the entire main-wing
Cnp. Adding induced velocity instead closes 91% of the Foiley–AVL Cnp gap.
In yaw, the fin supplies nearly all of Foiley's damping. Induction adds
−0.01041 to the main-wing Cnr alone, close to the entire −0.01049 difference
between solvers. The all-surface calculation overshoots AVL's Cnr by 0.00126.
The residual differences have not been assigned to a specific model term.

## Effect of the two derivatives on the mode

Starting with Foiley's lateral matrix in [v, p, r, φ], replace one or both
yawing-moment derivatives and recompute the complex eigenpair. For a change
ΔCn, the dimensional moment-derivative increment is ρVSb²ΔCn/4.
Apply the inverse roll–yaw inertia tensor in stability axes to [0, ΔN]
and add the resulting accelerations to the p or r column. All other
derivatives, dimensional scales and kinematic terms stay at their Foiley values.

| Derivatives substituted in Foiley | Damping ratio | Damped period (s) |
|---|---:|---:|
| Baseline | 0.542 | 3.044 |
| AVL Cnp only | 0.462 | 3.034 |
| AVL Cnr only | 0.576 | 3.095 |
| AVL Cnp and Cnr | 0.496 | 3.063 |
| flow5 Cnp and Cnr | 0.351 | 3.091 |

AVL's stronger direct yaw damping partly offsets its weaker yaw response to
roll rate. Together those changes account for about 91% of the damping-ratio
difference on this aircraft. flow5's two values reproduce its native damping
ratio within 0.003. These are cross-solver sensitivities at one flight condition.
No measured Dutch-roll decay was used.

## Reproduction

Run `cargo run --release -p foiley-app --example yaw_moments` from the repo
root for the surface decomposition. The [AVL benchmark](../../bench/compare_avl.py)
generates the reference operating point. The [native AVL matrix](avl-3.52.sys)
contains the lateral block in zero-based rows and columns 4 through 7.

For flow5, copy the three XML files here into a working directory. Export the
three foil coordinate sets in [flapped.foiley](../../tests/data/projects/flapped.foiley)
as named DAT files, using each foil's name as the filename stem and first line
and its x,y coordinate pairs on subsequent lines. From that directory run
`flow5 -s flow5-script.xml`. The supplied plane uses −90° about x for the
one-sided fin because flow5 constructs it from the left semispan. Its tip
therefore extends upward as in Foiley. The polar supplies explicit mass
properties and reference dimensions. The [native flow5 log](flow5-v7.58.log)
includes the matrix size, coefficients, state matrices and eigenvalues.
