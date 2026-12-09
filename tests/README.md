# Tests

## Running

```
tests/run_all.sh bin/qpgentools                     # every tests/*.py and tests/*.R
tests/run_all.sh bin/qpgentools mvsusie             # only files whose name contains 'mvsusie'
tests/run_all.sh bin/qpgentools --reference \
    --rlib /path/Rlib_pub:/path/Rlib --fmmr-ref /path/finemappingMR
```

Each test prints PASS, SKIP or FAIL. A test exits 0 (pass), 1 (fail) or 77 (skip:
`bgzip`, `tabix`, `Rscript`, `python3` or an R package is missing). With `--reference`
a skip counts as a failure, so a machine that is meant to have the reference packages
cannot pass silently. `run_all.sh` exits 1 if a test failed and 2 if a NAME filter
matched no test. Tests run one at a time; logs go to a temporary directory
printed at the end.

From a CMake build directory: `ctest -L core` (Python, no inputs), `ctest -LE reference`
(adds the R tests, which need Rscript, bgzip and tabix but no packages) or `ctest`.
Cache variables: `QPGEN_TEST_EXE` (binary under test, default the built one),
`QPGEN_TEST_RLIB` (R libraries for the reference tests), `QPGEN_FMMR_REF`
(finemappingMR checkout).

Single tests: `Rscript --vanilla tests/<name>.R bin/qpgentools [--reference]`,
`python3 tests/output_open.py bin/qpgentools`. `tests/fmmr_overlap.R` still accepts
the finemappingMR checkout as its second argument.

## Expected failures

Checks for known defects are written before the fix and listed in the `XFAIL`
vector at the top of the R test. A listed check that fails prints `XFAIL <id>` and
does not fail the test; a listed check that passes prints `XPASS <id>` and fails the
test. The change that fixes a defect removes its id from the list (one line).

## Files

| File | What it checks | R packages for `--reference` |
|---|---|---|
| `output_open.py` | every command fails cleanly on an unwritable output file | none |
| `fmmr_overlap.R` | FinemappingMR end to end: scores, slope, ELBO, sets, LBF, counts, variance summaries, `--fmmr-se` and `se_type`, descriptive columns and flags | matrixStats + finemappingMR checkout |
| `fmmr_residual.R` | FinemappingMR with `--fmmr-residual estimate`: package-free R reference (`testlib/fmmr_ref.R`), secondary exposure signal found behind a strong lead, forced conservative SE, monotone ELBO, positive-definiteness guard, option checks | none |
| `fmmr_start.R` | FinemappingMR start-up on null fixtures known to defeat the cold start; `fit_status` `starts_disagree` and `--fmmr-keep-disagree` when the two default starts disagree (pleiotropy null PL); `wald_ratio`, `max_abs_ld_direct_exposure_cs`, `n_cs_variants_shared` and `flags` | none |
| `mvsusie.R` | mvSuSiE end to end; package-free R reference (`testlib/mvsusie_ref.R`) for the published model (`--mvsusie-residual total --mvsusie-pip-min-lbf 0 --mvsusie-start default`), the defaults (estimated residual covariance, PIP filter), fixed residual values, `--mvsusie-prior coloc`, the second start (`--mvsusie-start`), `lbf_trait*` and the lfsr columns; p > n (matrix-free) fixture; option checks | mvsusieR 0.0.3.0518 (exact, published model) or >= 0.3 (credible sets, signal LBF, estimated residual covariance) |
| `mvsusie_scenarios.R` | mvSuSiE fixed-seed scenarios: two causal variants in LD merged by the default start and separated by the SuSiE start (a), shared control (b), secondary signal found with the estimated residual covariance and lost with `total` (c), custom prior in other units (d), null region with leftover signals out of `pip_any` (e) | none |
| `susie_coloc.R` | SuSiE scale invariance (T1), monotone ELBO (T2), fixed residual variance and the per-effect file (T3), coloc formulas for susie / mixed / abf rows (T4), LBF width and schema (T5), LOCO projection (T6), coloc options (T7), single-trait `region-assoc --susie` invariance (R1) | susieR >= 0.16 (ELBO, sweep count, sigma2, credible sets, PIP, LBF, per-effect file; also with `--susie-residual total`), coloc (`coloc.abf`, `coloc.bf_bf`) |

`testlib/fixture.R` is the shared library (source it before `setwd()`):
`test_args`, `test_workdir`, `need`, `need_tool`, `skip_test`, `write_plink1`
(PLINK1 .bed with missing genotypes, .psam, tabix-indexed pivar), `sim_geno`
(AR(1) copula genotypes, optional near-perfect proxies), `run_twotraits`,
`read_out`, `field_counts`, `near`, `near_rel`, `has_option`, and the named checks
`check` / `expect_fail` / `skip_check` / `finish_checks`.

`testlib/large_fixture.R` writes a large region (n 20000-40000, p 1000-3000; causal
pair inside one LD block) for validation runs outside the test suite.

## Numerical checks

Numbers are checked against R references (installed packages or the package-free
implementations in `testlib/`), against simulated truth with fixed seeds, or by
invariance (trait swap, unit scaling, standardization). There are no byte-level
numeric golden files: results differ in the last digits between Accelerate,
OpenBLAS and plain Eigen builds. Output files print `%.6g` or `%.12g`, so
tolerances are relative (`near_rel`) where values can be large.
