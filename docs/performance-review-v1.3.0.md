# Foiley 1.3.0 performance review

20 November 2026 · Intel Core i7-14650HX · Windows x64 · release commit `8433dc2`

**The shipping build measured 2.25× default and 1.59× exact against the benchmark’s DP Fortran.** A script-only executable using the same interpreter and allocator reached 4.00× and 2.35×. The largest remaining opportunity for single polars is cutting the cost and number of boundary-layer Newton iterations. For meshes, 45 failed solve attempts consumed 5,300 of 8,837 Newton iterations. Those failures cost more iterations than all 760 successful attempts combined.

**Neither the 10× default target nor the 4× exact target was demonstrated.** The original harness also fails one coverage gate on the release itself. An additional same-version MIT 6.99 run passes all eight cases. The choice of reference changes both the numerator and which points count as correct.

## Part 1. Comparative review

Line numbers below refer to the release. Foiley engine files are under `src/`. Fortran files in the table are the extracted MIT 6.99 sources under `work/xfoil-version-comparison/6.99/Xfoil/src/`. The benchmark’s `xfoil-ref/src/xfoil.f:37` declares **6.97**. The two C++ columns refer to `refsrc/flow5/XFoil-lib/xfoil.cpp` and `refsrc/xflr5/xflr5/XFoil-lib/xfoil.cpp`.

| Phase | Foiley | MIT Fortran 6.99 | flow5 | xflr5 |
|---|---|---|---|---|
| Inviscid panel system and specified alpha | Geometry LU plus two unit-vorticity solutions. SPECAL superposes them. Parallel script chunks build the factors before cloning. AIJ is row-major and BIJ columns are contiguous. `panel.rs:20,495,573`, `xfoil.rs:740`, `sweep.rs:243` | Already factors once per valid geometry and back-substitutes two RHS. Fixed column-major COMMON matrices. `xpanel.f:988,1107,1111`, `xoper.f:2732`, `XFOIL.INC:65` | Same two unit solutions and validity flags. Fixed in-object AIJ. `xfoil.cpp:3505,7784`, `xfoil.h:451` | Same factor reuse. `xfoil.cpp:3519,7793`, `xfoil.h:452` |
| Wake trajectory, QWCALC and DIJ | Fuses normal and tangential velocity evaluations. Keeps the surface-source block across angles, rebuilds wake strips for new angles. Wake packets clone the full DIJ, including the invariant block. `panel.rs:592,610,771,887`, `xfoil.rs:1078,1098` | Separate XYWAKE and QWCALC. LADIJ guards surface back-substitution. Wake sources still require solves with the same LU. `xpanel.f:1127,1158,1198,1270` | Same split. Copies each strided BIJ column through a temporary buffer. `xfoil.cpp:6459,6470,6651,9982` | Same split and column-copy pattern. `xfoil.cpp:6465,6657,9986` |
| SETBL, marching and closures | MRCHUE on cold BL, MRCHDU each Newton step. Station fields such as Ue and θ are **already separate arrays**. The current and previous closure stations are structs. Turbulent skin friction is evaluated once and reused. `bl.rs:255,443,669`, `blsys.rs:45,708,744,1424,1740`, `xfoil.rs:293` | Same cold and per-iteration marches. Two-station COMMON state, local interval Jacobian and small pivoted solves. Calls CFT twice with the same arguments. `xbl.f:86,93,875`, `xblsys.f:784,910,948,1552`, `xsolve.f:22` | Same local closure and pivoted Gauss structure, including duplicate CFT. `xfoil.cpp:1041,1890,2026,2065,2870,4451,7065` | Same structure. `xfoil.cpp:1051,1903,2884,4465,7071` |
| Global Newton solve and update | SETBL records per-station coefficients, fills contiguous VM rows. BLSOLV groups 16 pivots, carries both RHS in VM and uses ordered SIMD updates. UPDATE flattens mass and deltas, with fresh scratch vectors. UEM survives an iteration if stagnation stays on the same panel. `bl.rs:611,913,1174,1186`, `blsolv.rs:20,246,300`, `simd.rs:55`, `xfoil.rs:902` | Scalar sweep over remaining rows for each pivot, VACC threshold, separate RHS, then relaxed UPDATE. Fixed work arrays avoid per-iteration heap allocation. `xsolve.f:283,307,311`, `xbl.f:1253`, `XFOIL.INC:183` | Unblocked global elimination and fixed VM/VDEL arrays. `xfoil.cpp:1626,9349,9773`, `xfoil.h:494` | Same elimination and fixed arrays. `xfoil.cpp:1636,9358,9780`, `xfoil.h:495` |
| Sweep, Re and recovery | Exact ASEQ overlaps a helper with serial Newton. Default chunks cold-start and repair from the preceding chunk. Library batches distribute foil/Re pairs and call `analyze`, which starts a fresh marcher per branch and rebuilds on recovery. Fixed-alpha Re sweeps already reuse one engine. `sweep.rs:106,214,225,324`, `crates/foil/src/batch.rs:45`, `crates/foil/src/analysis.rs:429,515,606,687` | A single continuation history, with the consecutive-failure stop. `xoper.f:660,680,740` | One XFoil instance can serve multiple alpha ranges, resetting only BL flags between ranges. Fixed-alpha Re loop nevertheless explicitly invalidates its wake each time. Bounded Qt task pool per foil/polar. `flow5-lib/objects2d/analysis2d/xfoiltask.cpp:399,408,451,804`, `flow5-app/modules/xdirect/analysis/batchdlg.cpp:465,501` | Both directions of a from-zero sweep share an instance and can just reset BL. One QtConcurrent task per foil/polar. Fixed-alpha Re also clears the wake. `xflr5v6/xdirect/analysis/xfoiltask.cpp:107,183,221,373`, `batchthreaddlg.cpp:243,265` |

The C++ ports offer a concrete reuse opportunity. Both directions of a polar can share a prepared foil while keeping distinct BL histories. Foiley’s library constructs nodes once for provenance, then again for each marcher. Its multipoint optimiser already factors the panel system once per candidate. Generalising that existing path to batch and recovery would avoid rebuilding geometry without sharing path-dependent BL state. The short profile recorded two factorisations on one worker. The mesh recorded 52 for two foils. `crates/foil/src/analysis.rs:329,584,687,768,784`

### Cold-process benchmark

Both columns were measured from a fresh build with the release defaults, native AVX2, fat LTO, one codegen unit, rustc 1.96.0 and 24 visible logical processors. The comparator binaries were the repository’s static gfortran `-O2` SP and `-O2 -fdefault-real-8` DP builds. No numerical or threading environment overrides were inherited. Exact sets `FOILEY_JOBS=1` and leaves the wake pipeline enabled. Default selects eight jobs where the script permits chunking. Timings are milliseconds. Parentheses give the inclusive IQR width from five runs. DP and SP were retimed for each mode. Ratios use their own run’s DP median.

| Case | DP exact / default | SP exact / default | Foiley exact | Foiley default | DP ratio exact / default | Matched / requested |
|---|---|---|---:|---:|---:|---:|
| N0012, Re 1e6 | 237.5 (19.7) / 224.7 (6.3) | 315.9 (27.4) / 308.3 (4.6) | 165.2 (8.1) | 111.4 (2.0) | 1.44× / 2.02× | 33/33 |
| N2412, Re 3e5 | 730.9 (11.2) / 734.7 (13.9) | 1036.5 (45.0) / 1003.9 (5.6) | 382.3 (22.0) | 187.2 (5.5) | 1.91× / 3.92× | 75/77 |
| N4415, Re 6e6, M 0.3 | 403.0 (9.4) / 396.6 (15.5) | 374.8 (9.1) / 380.5 (9.3) | 246.8 (6.2) | 163.4 (2.9) | 1.63× / 2.43× | 32/33 |
| N23012 CSEQ | 315.1 (10.5) / 319.5 (15.0) | 383.1 (4.4) / 405.2 (2.8) | 231.2 (9.4) | 213.7 (10.8) | 1.36× / 1.50× | 11/13 |
| N0012, forced trip | 99.8 (3.8) / 112.5 (2.3) | 130.2 (3.5) / 150.0 (11.5) | 122.1 (3.3) | 112.5 (12.7) | 0.82× / 1.00× | 11/11 |
| E387, Re 2e5 | 235.4 (1.5) / 269.4 (18.6) | 476.6 (6.0) / 469.8 (16.9) | 173.4 (0.1) | 126.1 (9.2) | 1.36× / 2.14× | 29/29 |
| DAE11, Re 5e5 | 512.9 (3.0) / 527.8 (31.7) | 302.9 (8.7) / 299.0 (3.5) | 209.1 (7.8) | 159.1 (7.9) | 2.45× / 3.32× | 2/21 |
| N0012, inviscid | 36.1 (2.0) / 34.9 (5.0) | 34.4 (2.2) / 32.6 (3.3) | 88.3 (3.9) | 89.0 (10.7) | 0.41× / 0.39× | 21/21 |
| **Sum of case medians** | **2570.7 / 2619.9** | **3054.3 / 3049.4** | **1618.4** | **1162.4** | **1.59× / 2.25×** | **214/238** |

Against SP the ratios were **1.89× exact and 2.62× default**. The four README ratios of 2.0×, 4.2×, 2.5× and 5.1× did not reproduce for the shipping executable on this machine. Both original benchmark invocations returned 1. On CSEQ, DP 6.97 stores CL 0.1 and Foiley 6.99 misses it. Both miss 0.2. Coverage is 11/12, below the 95% gate. On DAE11, DP 6.97 stores two points and Foiley stores 20. The harness reports 100% coverage of those two. Its coefficient maxima are diagnostics with no enforced magnitude threshold. `README.md:405`, `bench/run_bench.py:128,164,217,264`

A separate five-run default comparison changed only the DP reference path to the instrumented MIT **6.99** executable. It passed all eight cases, with **232/238** requested points shared, 100% reference coverage per case, **2452.3 / 1135.0 ms = 2.16×**. CSEQ shared 11/11 converged points and DAE11 shared 20/20. The SP executable in that control was still 6.97. All original-harness results above stand.

### Where the wall time goes

A piped `QUIT` alone took **76.61 ms** (IQR 3.37, 21 fresh processes). Eight such launches account for **612.9 ms**, about **53% of default** and **38% of exact**. Even a zero-cost engine behind that measured launch floor would top out near **4.27× default**. Removing PACC from otherwise identical scripts saved a sum of **75.3 ms** in paired per-case median differences on the shipping build. That figure includes polar bookkeeping, formatting and appending. The input foil copy happens before the harness timer and polar parsing after it. The short inviscid case spends nearly all its elapsed time outside the inviscid solve. `bench/run_bench.py:217,233,243`, `src/opextra.rs:1578`

Keep these cold-process numbers as a shipping metric. Publish a second, warmed study in which **both** MIT 6.99 and Foiley process the same sequence of independent polar scripts in one process, explicitly resetting geometry and BL state between cases. Report kernel time, PACC-on end-to-end time, requested points, converged points and failed-attempt iterations. Use a real `run_batch` mesh for the application throughput metric and run the cold test alongside it.

## Part 2. Ranked plan

### Phase budget

These profiles time the production `analyze`, `run_batch` and VISCAL calls. SETBL, MRCHUE, MRCHDU, UEM construction and UESET are exclusive. The original `examples/prof.rs:15,39,55` hardcodes a 77-point sweep, calls public `setbl()` each iteration and includes post-run microbenchmarks in its wall denominator. Production reuses UEM when the stagnation index stays fixed. Using that example unchanged would misprice both SETBL and MRCHDU.

| Exclusive phase | 20-point NACA 4412, Re 300,000 | 696 requested mesh points |
|---|---:|---:|
| GGCALC + SPECAL/SPECCL | 5.1 ms · 4.8% | 173.5 ms · 2.7% |
| XYWAKE + QWCALC | 2.8 ms · 2.6% | 119.0 ms · 1.8% |
| QDCALC | 24.2 ms · 22.5% | 949.2 ms · 14.5% |
| MRCHUE, cold initialisation | 0.7 ms · 0.6% | 27.7 ms · 0.4% |
| MRCHDU | 25.2 ms · 23.4% | 1604.1 ms · 24.5% |
| Remaining SETBL, including station closure and matrix fill | 12.5 ms · 11.6% | 1009.6 ms · 15.4% |
| Build UEM + UESET matrix-vector product | 2.8 ms · 2.6% | 142.1 ms · 2.2% |
| BLSOLV | 27.1 ms · 25.2% | 2150.4 ms · 32.9% |
| UPDATE | 3.7 ms · 3.4% | 278.5 ms · 4.3% |
| Remaining VISCAL, point and caller work | 3.6 ms · 3.4% | 87.8 ms · 1.3% |
| **Serial wall, median (IQR)** | **107.6 (2.6) ms** | **6541.8 (206.3) ms** |
| **Application-default wall, median (IQR)** | **40.4 (3.9) ms** | **1333.5 (55.2) ms** |

The phase columns use `RAYON_NUM_THREADS=1` so percentages add to elapsed wall. The last row uses normal application parallelism. The short case requested −4° through +15° by 1°, stored all 20 and used 132 Newton iterations serially. Its from-zero branches both visit the anchor. Default chunking used 143 iterations. The mesh used NACA 0012 and 4412, six Re values of 200k, 276k, 381k, 525k, 725k and 1M, and 58 angles from −4° to +10.25° by 0.25°. It stored 693 and reported three failed requests. Recovery and duplicate anchors raised 696 requests to 805 attempts. These grids are explicit review choices. The README’s `2 × 6 × 57` gives 684. Its 2.7 s cannot be compared to an unspecified 696-point grid as a like-for-like measurement. `README.md:399`, `crates/foil/src/analysis.rs:437,515`

The CLI has a different bottleneck. In the eight instrumented scripts the sum of median in-process times was **480.3 ms default / 955.5 ms exact**. On the elapsed path, BLSOLV occupied **143.5 / 338.7 ms**, MRCHDU **119.2 / 268.6 ms**, and remaining SETBL **70.7 / 161.7 ms**. QDCALC consumed **336.7 / 220.2 ms** summed across workers but only **17.5 / 17.9 ms** on the elapsed path. Waiting for the next wake took **0.05 / 0.56 ms**. The timer follows the last finishing chunk worker, includes serial repairs and charges exposed helper time to the receiver. Thread start-up, joins, output and uninstrumented caller work stay in the residual. Instrumentation uses a separate executable with the system allocator, so the roadmap uses these times as estimates of removable work.

### Correctness gates

- **A — identical calculations.** Compare candidate sequential against the release sequential raw dumps. Require all seven scalar fields, four BL arrays, point and station sets and ordering to match bit for bit. Require pipeline, fine-parallel, portable scalar and runtime AVX2 to match candidate sequential on 48/48. Compare default chunks to release default on their available fields. The existing jobs=4 test replays coefficients only. Keep every printed field of all six MIT 6.99 polars, including CDp and transition indices, and run the workspace suite. Add direct all-Re comparisons for any cache that F015 does not invoke.
- **B — alternative Newton path, opt-in pending approval.** Proposed acceptance is the original `RMSBL < 1e-4` stopping rule and a final full-f64 check of the original equations. Require identical requested/converged sets and BL structure against the chosen release-mode baseline, finite outputs, and at most **1.3e−4 scaled** for every aligned F015 quantity against sequential using the repository’s scaling. Keep the six printed polars exact and the three 6.99 control cases within **1e−7 scaled**. Require the original harness’s ≥95% coverage and per-case printed CL/CD/CM deltas no worse than release, plus the same-version control. The original CSEQ gate needs a reference decision before any candidate can be promoted. Exact mode retains gate A. `src/xfoil.rs:834,936`, `tests/f015.rs:170,390,486`, `tests/xfoil699.rs:36`
- **C — changed requested work.** Keep direct solves at A or approved B accuracy. Verify every cached result’s inputs, convergence metadata, detail level and solver revision. For interpolation and screening, publish errors against withheld full viscous solves, stall/transition locations, feasibility and missed Pareto candidates. Continue to run the fixed corpus in full. Only the separate mesh or optimisation workload can receive credit for omitted points.

### Experiments in priority order

For unbuilt proposals the numeric columns give **what a specified phase reduction would buy**. They are test budgets. Rows that touch the same phase compete for the same milliseconds. Effort is S, M or L. Risk includes numerical, memory or delivery risk as applicable.

| Rank, tier | Change and measured budget | Smallest experiment and decision |
|---|---|---|
| **1 · A** | **Separate script start-up from Studio loading.** The measured script entry removed 528.3 ms from default and 546.2 ms from exact. Same interpreter and allocator. | **M, low numerical / medium packaging risk.** Measure `QUIT` and the eight whole scripts, then test double-click, redirected stdin, explicit subcommands and Studio routing on a packaged build. Gate A plus CLI routing. Part 3 gives the prototype. |
| **2 · A first, B for new seeds** | **Stop paying repeatedly for failed continuations.** On the mesh 45 failed attempts used 5,300 iterations, 60.0% of all iterations. First reuse the *identical* cold initial state shared by the two- and four-substep retry paths. Then test a safeguarded secant predictor for Ue, θ, δ*, shear and transition location. Saving one quarter of failed iterations buys about **0.78 s serial / 1.13×** at the measured average 0.587 ms of Newton work per iteration. Cold-prefix hits and failure-specific timings determine the actual saving. | **M, low risk for identical prefix / high for prediction.** Log start-state hash, target, station map, failed iterations and wall for each retry. Restore an exact checkpoint for identical prefixes. Try secant first on smooth alpha/CL ranges, remap by surface coordinate, fall back at a moving transition, stall or poor residual. Keep point order and recovery labels under A. Test changed chunk seeds under B against the 15/48 identity and descending-CSEQ mismatch. `crates/foil/src/analysis.rs:437,473`, `src/sweep.rs:324` |
| **3 · A** | **Share geometry and fixed-alpha wake work across Re.** Measured wake reuse delivered **1.14× serial / 1.05× parallel mesh**. A separate immutable LU and surface-DIJ object could reduce 52 geometry builds towards two. GGCALC alone occupied 168 ms of the serial mesh, so credit at most about 161 ms for those 50 builds. First surface back-solves live in QDCALC. | **M, low numerical / medium memory risk.** Part 3 exercises the real batch caller. Next use a bounded per-foil cache, suppress concurrent duplicate builds, store only wake-dependent strips, measure bytes and peak residency. Key actual node bits, version, wake length, freestream and actual alpha. Preserve wake-validity hysteresis and stagnation mapping. CSEQ’s requested lift does not determine its final alpha. Gate A and complete batch dumps. |
| **4 · A** | **Change how the Newton matrix moves through cache.** Construct VM rows immediately before the tile consuming them, or retain station coefficients and materialise tiles into BLSOLV’s row order. Remove per-iteration vector construction in the same experiment. Halving BLSOLV alone buys **1.14× short / 1.20× mesh**, or about **72 ms** on the default script path. | **L, medium.** Extend `examples/solvbench.rs` to replay captured matrices at multiple sizes, VACC settings and stagnation positions. Compare VDEL bitwise to `blsolv_ref`, then retime SETBL **plus** BLSOLV, including tile construction. Preserve pivot, threshold and subtraction order and run gate A. Require allocation counts or assembly evidence before introducing more unchecked indexing. |
| **5 · B** | **Reuse a Newton factorisation and refine in f64.** A chord/Shamanskii step can avoid a fresh Jacobian and elimination on smooth iterations. Saving half of remaining SETBL and BLSOLV at baseline is a **1.23× short / 1.32× mesh** upper scenario before residuals, refactorisations or extra iterations. Mixed-f32 elimination with f64 refinement competes for the BLSOLV part. | **L, high.** On saved successive SETBL systems, replay one frozen-Jacobian step. Independently replay an f32 solve with f64 residual and correction against the original operator, including VACC effects. Count total builds, Newton steps, refinement and fallback time. Refresh on transition, stagnation movement or poor residual reduction. Advance whichever strategy passes B with lower end-to-end wall. |
| **6 · A/B** | **Reduce closure evaluations per station, then vectorise across independent Re.** MRCHDU plus remaining SETBL cost **35.0% short / 39.9% mesh**. Halving this entire bucket would yield **1.21× / 1.25×**. Ideal four-lane execution of the entire mesh bucket tops out at **1.43×**. Transition divergence and scalar work reduce that return. | **M for exact reuse, L for lanes, medium/high risk.** Count identical DAMPL inputs in TRCHEK/BLDIF, benchmark a previous-station cache keyed by exact inputs and damping law in `examples/mrchprof.rs`. For lanes, group four Re at matching station/regime, record occupancy and scalar tails. Preserve every lane’s operation order for A, otherwise require B. Whole-array SoA conversion has no measured justification. `src/blsys.rs:343,484,925,1424` |
| **7 · A** | **Reduce per-row polar-output cost.** The script-only PACC on/off control found **39.7 ms** total paired difference. Reclaiming 20 ms would save **3.2%** of its 634.1 ms default time. | **S/M, low numerical / medium file-semantics risk.** Hold the handle for a regular newly created polar, retain per-point visibility, and test append, switching polars, partial runs and write errors. Keep byte-identical files. Retime on the same filesystem with PACC enabled. `src/opextra.rs:1322,1578` |
| **8 · A/B, low priority on CLI** | **More wake lookahead, or approximate neighbouring-alpha DIJ.** Completely removing measured receiver waits saves under **0.6 ms** for either mode. Halving exposed QDCALC saves about **9 ms** default. On the serial mesh even perfect elimination of the original QDCALC has a **1.17×** ceiling, before exact cross-Re reuse consumes much of it. | **S for lookahead, L/high for low rank.** Use `examples/pipecheck.rs` and count receive stalls. Only pursue low rank after measuring singular-value decay of the *wake-dependent blocks* and charging full validation or fallback. Use an approximate update as a predictor/preconditioner and verify the true discrete wake residual under B. |
| **9 · A, tooling** | **PGO, blocking and bounds checks.** A 10% reduction of measured BLSOLV plus MRCHDU would remove **26 ms** on the default script path. No PGO or BOLT uplift was demonstrated. Native target flags reported AVX2 and no AVX-512, so AVX-512 earns zero credit on this machine. | **S/M, low numerical risk.** Train PGO on disjoint polars, then measure the untouched corpus, full matrix and code size. Check BOLT availability and Windows image support before budgeting it. Compare safe, pre-sliced loops and PB choices with hardware counters/disassembly and A. The current solver already uses unchecked rows and SIMD. `src/xfoil.rs:46`, `src/blsolv.rs:20,246`, `src/simd.rs:14` |
| **10 · C, batch scheduler and adaptive grid** | **Order the foil/Re/alpha work and refine only where the polar bends.** Order complete, independent polar chains for load balance first. A scheduler that changes a point’s predecessor needs B checks. If adaptive sampling removes a quarter of **measured solve time**, the serial profile’s 79.3% Newton share alone implies **1.25×** before interpolation cost. Equal point counts can have very different costs. | **M, medium/high.** Replay the 696 requests, preserve anchors and parallelism, then withhold alternate interior angles. Refine using CL, CD, Cm and both transitions, bracket stall, and record requested/solved/interpolated states, 3D envelope coverage and wall. Validate grid ordering under A when histories stay fixed, and withheld points under C. `crates/foil/src/batch.rs:45`, `crates/app/src/auto.rs:347,403` |
| **11 · C, optimiser and auto mesh** | **Memoise exact requests, then screen expensive candidates.** The optimiser already performs geometric/spar rejection, shares one LU across multipoint objectives and reuses a neutral baseline. Auto-mesh already skips covered Re stations. For an identical repeat of this mesh the measured solve budget is **1.33 s** before lookup and deserialisation. The remaining cache hit rate in actual design searches is unknown. A further 5× from screening requires avoiding at least 80% of total remaining cost even with free screening. | **M for memoisation, L/high for surrogate selection.** Shadow-log exact geometry/settings hits on fixed-seed GA and MOPSO, then replay the same cached job. Include solver version, exact nodes, Re/Mach, trips, Ncrit, wake, paneling, iteration/recovery policy, sweep history and requested detail. The existing floating hash rounds to 1e−9. Use byte-level identity or verify the key on a hit. For screening, solve every finalist and a random reject sample in full, compare feasibility and Pareto recall across seeds. Gate A for exact replay, C for omitted candidates. `crates/core/src/hash.rs:82,95`, `crates/foil/src/optim.rs:921,982,1301,1397`, `crates/foil/src/analysis.rs:768` |

### Stacked roadmap

For comparison across runs the default column below holds the first DP time fixed at **2619.9 ms**. A 10× score requires **261.99 ms** for the eight scripts. The prototype’s own contemporaneous DP comparison was 4.00×. Subsequent rows are **engineering hurdles**, not measured or promised improvements. Subtractions use exclusive time and each iteration reduction applies only to work still present.

| Ordered milestone | Default ms remaining | Cumulative ratio to fixed DP |
|---|---:|---:|
| Shipping baseline | 1162.4 | 2.25× measured |
| Script-only entry, same solver | 634.1 | 4.13× normalised measurement |
| Cut 143.45 ms of exposed BLSOLV in half | 562.4 | 4.66× conditional |
| Cut 189.83 ms of MRCHDU and remaining SETBL in half | 467.5 | 5.60× conditional |
| Reclaim 20 ms of the script-entry PACC differential | 447.5 | 5.86× conditional |
| Under approved B semantics, halve the **remaining** 196.53 ms of Newton work | 349.2 | 7.50× conditional |
| Additional time that must be eliminated on the **same eight scripts** | **87.2 ms**, down to **262.0** | **10.00× required** |

The two measured prototypes give no basis to credit those final 87.2 ms on the fixed corpus. Cross-Re reuse earns zero there. Even after the aggressive preceding milestones, the changed-workload alternative would have to remove **35.3% of the remaining variable cost** if eight 12.70 ms starts remain. Adaptive sampling or candidate screening can do that only on a separately scored workload and gives up direct solutions at omitted points or exhaustive high-fidelity candidate evaluation. Neither can deliver a passing 10× on the specified benchmark by dropping requested points.

For **4× exact**, the fixed DP budget is **642.7 ms**. The script entry takes **1072.2 ms**. Halving exact BLSOLV saves 169.4 ms, and halving exact MRCHDU plus remaining SETBL saves 215.1 ms, leaving **687.7 ms, or 3.74×**. A further **45.0 ms** of bit-identical savings is required. Equivalently, with BLSOLV halved the station bucket would have to fall by **60.5%**. An altered predictor or Jacobian cannot be entered in the exact column.

## Part 3. Prototype results and validation

Two experiments ran on local branch `codex/engine-cost-review` off `release/v1.3.0`. The prototypes and report are uncommitted. The measurement patch and logs are in the ignored `work/perf-10x` directory for reproduction. Nothing was pushed.

**1. Launch the script interpreter directly.** The 1.67 MB experimental program calls the same `Session::new(Input::stdin())`, `run(None)` and `flush_out()` with the same mimalloc allocator as the 23.66 MB shipping CLI. It bypasses GUI linkage and CLI dispatch together. The experiment measures their combined effect and does not establish which Windows DLL or dispatch routine accounts for the gap. A production launcher still needs all existing command and Studio routes.

| Five-run medians, IQR width in parentheses, ms | Script entry exact | Script entry default |
|---|---:|---:|
| N0012 Re 1e6 | 105.8 (1.3) | 57.6 (6.2) |
| N2412 Re 3e5 | 307.5 (3.4) | 125.1 (7.1) |
| N4415 M 0.3 | 173.8 (4.9) | 95.9 (4.7) |
| N23012 CSEQ | 167.7 (2.6) | 132.6 (0.8) |
| N0012 trip | 56.0 (5.0) | 46.1 (2.5) |
| E387 | 110.4 (3.9) | 60.1 (1.7) |
| DAE11 | 132.0 (0.7) | 90.8 (3.3) |
| N0012 inviscid | 19.0 (0.6) | 25.9 (0.9) |
| **Total, DP / SP speedup** | **1072.2, 2.35× / 2.78×** | **634.1, 4.00× / 4.75×** |

The `QUIT` median fell from 76.61 (3.37) to **12.70 (0.58) ms**. The candidate produced byte-identical polar files to the shipping executable for all eight cases at both one and eight jobs. All nine numerical columns of the six committed MIT polars matched their printed values. The candidate inherited the original CSEQ coverage failure.

**2. Reuse the exact wake across Re in the actual batch caller.** The experimental cache registers each fixed geometry by exact node/geometry bits, solver version and wake controls, and indexes packets by actual alpha bits. Each fresh engine first builds its own surface influence block. An already-valid wake retains the release’s tolerance behaviour. The prototype copies complete wake packets, permits concurrent duplicate builds, and retains them for one benchmark process. These choices make the timing conservative and leave a memory-bound implementation question for production.

| 696-point mesh, five alternating A/B pairs | Fresh wakes, median (IQR) | Shared wakes, median (IQR) | Ratio | QDCALC calls in median runs |
|---|---:|---:|---:|---:|
| One Rayon worker | 5773.8 (1137.3) ms | 5048.7 (35.8) ms | **1.14×** | 788 → 181 |
| Normal batch parallelism | 1395.4 (112.2) ms | 1330.4 (53.8) ms | **1.05×** | 788 → 320 |

All five paired differences favoured reuse. Median paired savings were **758.0 ms serial and 71.3 ms parallel**. The parallel run shared 468 wakes and stored 131 distinct packets. Each configuration returned the same 693 rows, three failed requests and 8,837 Newton iterations. Serial dumps taken after **all 805 attempts**, including failed and intermediate ones, were byte-identical across seven scalar fields and four BL station arrays (12,359,970 bytes per dump). They had SHA-256 `0ad87628d563bd75108fd8a4f5b962c79adadafcaf744f12ce88ab47ad94a9c6`. Concurrent signatures over the six reported polar quantities also matched. This prototype is confined to the library fixed-speed mesh path. Its effect on `run_bench` is zero by construction. The larger serial IQR and the variation between profiling and paired sessions are reasons to retain paired timings.

**Ideas the measurements rule out as the main route.** A deeper wake queue cannot recover substantial current consumer wait. Reusing wake packets produced just a 4.9% parallel throughput improvement despite avoiding 59% of QDCALC calls. BLSOLV alone cannot supply the missing engine speed. On the serial mesh, making it free would buy at most 1.49×. No A or B proposal has yet passed both the 10× time requirement and the unchanged legacy coverage gate.

### Reproduction and test results

The first two benchmark runs used the unchanged harness. `review_cost.py corpus` calls that same harness with an executable path override and private output directory. The companion patch restores the profiling example, direct-entry example and runner on the release for anyone repeating the experiments. Commands below are PowerShell in the repository root.

```powershell
cargo build --release -p foiley-cli --bin foiley
python bench/run_bench.py --jobs 1 --reps 5
python bench/run_bench.py --reps 5

# Restore the throwaway probes in a clean checkout for the following commands.
git apply work/perf-10x/measurement.patch
cargo build --release -p foiley-foil --example cost_profile --features phase-timing
$env:RAYON_NUM_THREADS='1'
python bench/review_cost.py profile short
python bench/review_cost.py profile mesh
python bench/review_cost.py profile mesh --paired-wakes
Remove-Item Env:RAYON_NUM_THREADS
python bench/review_cost.py profile short
python bench/review_cost.py profile mesh
python bench/review_cost.py profile mesh --paired-wakes
python bench/review_cost.py profile script
python bench/review_cost.py control
$env:FOILEY_JOBS='1'
python bench/review_cost.py profile script
Remove-Item Env:FOILEY_JOBS

cargo build --release -p foiley --example script_entry
python bench/review_cost.py corpus --exe target/release/examples/script_entry.exe
$env:FOILEY_JOBS='1'
python bench/review_cost.py corpus --exe target/release/examples/script_entry.exe
Remove-Item Env:FOILEY_JOBS
python bench/review_cost.py control --exe target/release/examples/script_entry.exe
python bench/review_cost.py identity --exe target/release/examples/script_entry.exe
python bench/review_cost.py corpus --dp work/ref699/xfoil.exe --exe work/perf-10x/release-base.exe

$env:RUSTFLAGS='-C target-cpu=x86-64-v2'
cargo test --release -p foiley --test f015 --no-run --target-dir target/x86-64-v2
Remove-Item Env:RUSTFLAGS
$env:FOILEY_REQUIRE_REF='1'
$env:FOILEY_REF_699=(Resolve-Path work/ref699/xfoil.exe).Path
cargo test --release --test f015 -- --nocapture
cargo test --workspace --release
```

F015 passed all five tests with both reference binaries present. Pipeline, fine-parallel, v2 scalar and v2 runtime AVX2 each matched sequential on **48/48**. The jobs=4 coefficient path matched **15/48**, had a maximum **1.3e−4 scaled** difference in upper transition and one point-set difference on descending N2412 CSEQ. Sequential matched Fortran 6.97 bitwise on **0/48**, with a maximum **1.5e−5 scaled** difference and two cases with structural differences. The independent 51-case 6.99 audit reproduced the **4.9e−5** lower-transition difference and the low-Re DAE11 convergence-set discrepancy. Reading the matrix output matters because the test asserts structure on the exact axes and reports numerical identity separately. `tests/f015.rs:149,390,458,486`

Two standard workspace runs failed the same local 1.5 s cancellation deadline in `batch::tests::low_re_batch_cancels_promptly`, at 1.80 s and 1.59 s. An isolated rerun passed at 0.44 s. A full run with `--test-threads=1` was still in progress at this status update. The parallel workspace gate remains open. `crates/foil/src/batch.rs:116`

## Open questions for Manan

1. Should a version-matched MIT 6.99 DP run become the release acceptance and performance comparator, with the current 6.97 job retained as a separate compatibility result? That resolves how to judge CL 0.1 without quietly moving the goalposts.
2. Is a lightweight script entry acceptable in the distribution if launching Studio, opening files and existing script invocations continue to work? This is the largest demonstrated improvement to the fixed corpus.
3. For an opt-in fast mesh or optimiser mode, what errors in stall angle, transition and CD, and what missed-Pareto rate, would you accept? Those limits determine how much adaptive sampling or screening can legitimately save.

