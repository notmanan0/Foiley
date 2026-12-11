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
