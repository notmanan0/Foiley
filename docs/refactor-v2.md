# Foiley v2 refactor log

Branch `refactor/foiley-v2`. Each phase is one commit; its gate is run on a
clean checkout of that commit before the next phase starts.

**LOC metric.** Production Rust lines: every `.rs` file under the root `src/`
and each core crate's `src/`, with `#[cfg(test)]` items removed (brace-accurate
scanner) and every remaining physical line counted. On `master` (`ee7f888`)
this gives **63,598** lines in 102 files (largest `src/opextra.rs`, 2,974).
Companion binaries under `companions/` are outside the core workspace and are
not counted.

**Pre-existing failures on `master`** (`cargo test --release --workspace`):
`foiley-plane --test f004` (`f004_single_body_bit_identical`: two consecutive
constant-doublet panel solves differ in the last 1–3 ulps of CL/CDi/Cm) and,
under load, `foiley-foil` `batch::tests::low_re_batch_cancels_promptly`
(1.64 s against a 1.5 s cancellation deadline; passes in isolation).

| Phase | Commit | Prod LOC | Δ | Largest file | Gate |
|---|---|---:|---:|---|---|
| master | `ee7f888` | 63,598 | | `src/opextra.rs` 2,974 | 2 pre-existing failures |
| 0 dead code, fixture | | 62,183 | −1,415 | `src/opextra.rs` 2,974 | 300 tests pass with `FOILEY_REQUIRE_REF=1`; only the pre-existing `f004` repeatability failure remains |
| 1 `foiley-studio` companion | `575f582`, `ac9dc6c` | 51,297 | −10,886 | `src/opextra.rs` 2,974 | core 307 pass (f009 path fixed in `ac9dc6c`); studio `--features snap` all pass; `foiley < QUIT` 21-run median 7.11 ms (master 7.63 ms, same machine); no GUI/GL/winit imports or symbols |
| 2 `foiley-import` companion | `0bd3a96` | 46,121 | −5,176 | `src/opextra.rs` 2,974 | core 310 pass (only pre-existing `f004` fails); `cargo tree` and `Cargo.lock` have no `spade`; import companion all pass (incl. new binary-vs-library wire test, bit-identical); studio all pass |
| 3 `foil2d`, script runner, splits | | 38,698 | −7,423 | `crates/cli/src/main.rs` 2,665 | |

**Phase 1 note.** The review's 76.6 ms `QUIT` figure predates the
delay-loaded GUI DLLs already on `master` (`crates/cli/build.rs`): `master`
measures 7.63 ms here, so moving Studio out saves about 0.5 ms per start, not
64 ms. The ≤ 15 ms gate holds; the 6× claim does not apply to `master`.

**Phase 3 equivalence checks.** Before any Phase 3 edit, the raw-bit dumps
and polar files of all 48 F015 cases under the sequential, pipelined,
fine-parallel and 4-job configurations (192 runs) were saved from the Phase 2
build, and every design and inverse operation (`with_flap`, `with_te_gap`,
`with_le_radius`, `with_tc`, `with_high_points`, `derotated`, QDES/MDES speed
distributions and solutions) was dumped bit for bit on five NACA sections.
After the script runner replaced the menus, the design operations became
functions and the solver files were split, all 192 runs and the whole design
dump are byte-identical.
