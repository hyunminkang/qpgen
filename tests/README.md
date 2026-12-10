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
`python3 tests/output_open.py bin/qpgentools`, `python3 tests/validation.py bin/qpgentools`,
`python3 tests/docs_options.py bin/qpgentools`. `tests/fmmr_overlap.R` still accepts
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
| `validation.py` | `region-assoc-twotraits` option validation: every invalid value is rejected with the option named before an output file is opened; an input file that cannot be read is an error naming its option, also before an output file is opened; options given without their method warn (error with `--strict`), `--fmmr-robust` without `--fmmr` among them; options that are used do not warn | none |
| `docs_options.py` | `docs/tools/region_assoc_twotraits.md` against the binary: every option of `region-assoc-twotraits --help` has a row in the option table with the default `--help` prints, and the table lists no option `--help` does not; the defaults and values restated in the `--fmmr-robust` and `--compare-preset harmonised` tables agree with `--help` (defaults and the lists in the two options' help texts); every column of every golden header is in the column table of its file, and the tables list no column that is not in a header; the columns of the shared variant block are in the headers of the four files that end with it; the default of every `--*-suffix` option has a column table and a golden header; no option or column row has an empty description. Not checked: the wording of descriptions and defaults quoted in running text | none |
| `isolation.R` | batch-run behaviour: status file (one row per method unit); skips with header-only files and exit status 0 (collinear traits, no usable variant, empty region, `--max-finemap-vars`), exit status 2 with `--strict`; a failing method leaves the other methods' files complete and gives exit status 2 (test hook and the degenerate FinemappingMR fixture); a trait without variance after the covariate adjustment is skipped (`zero_trait_variance`); a failure of the SuSiE fits run for the mvSuSiE start has status rows and exit status 2; an unreadable input file leaves the files of an earlier run; a rerun that fails while opening its outputs leaves no status file; no partial or temporary file after a fatal error, SIGTERM, SIGINT or SIGHUP, and the process ends by the signal (needs `perl` for SIGINT / SIGHUP) | none |
| `schema.R` | output schema: the header of every output file against its golden line in `golden/headers/` (a header change fails until the line is rewritten with `QPGEN_UPDATE_GOLDEN=1`); constant field counts and headers in a full, a 3-usable-variant and an empty region; the mvSuSiE pattern file against the signals and prior files (one row per signal and pattern, same digits); LBF files with the requested number of columns and `NA` padding; numeric columns; the locus file against the method files (same digits); the shared variant block, `geno_sd`, `signal_id` / `post_beta` / `post_sd` and one per-allele effect scale across methods | none |
| `invariance.R` | exchanging the traits (coloc, mvSuSiE 1e-9, FinemappingMR 5e-6); `--susie-no-standardize` leaves mvSuSiE (1e-9, 1e-8 for p > n; also fixed residual covariance, coloc prior) and FinemappingMR (5e-6) unchanged; trait units x1000 / x0.001 (mvSuSiE 1e-8, FinemappingMR 5e-6); `--compare-preset harmonised` equals its options written out and explicit options win; FinemappingMR under the preset alone and with `--fmmr-robust` (explicit option, then `--fmmr-robust`, then the preset); `--residual-variance` equals the three per-method options | none |
| `fmmr_overlap.R` | FinemappingMR end to end: scores, slope, ELBO, sets, LBF, counts, variance summaries, `--fmmr-se` and `se_type`, descriptive columns and flags. The runs use the defaults (the R package's settings), so the `--reference` comparison with `finemappingMR_sampleOverlap` gives no option that restates them; the default equals those settings written out; `--fmmr-robust` equals its five options and an explicit `--fmmr-se` wins | matrixStats + finemappingMR checkout |
| `fmmr_residual.R` | FinemappingMR with `--fmmr-residual estimate`: package-free R reference (`testlib/fmmr_ref.R`), secondary exposure signal found behind a strong lead, forced conservative SE, monotone ELBO, positive-definiteness guard, option checks | none |
| `fmmr_start.R` | FinemappingMR start-up on null fixtures known to defeat the defaults (the R package's: cold start `--fmmr-start reference`, ELBO rule alone) and fitted by `--fmmr-robust`; the defaults equal the R package's settings written out (`settings` string included); `--fmmr-robust` equals `--fmmr-start both --fmmr-gamma-tol 1e-3 --fmmr-max-iter 10000 --fmmr-se auto --fmmr-min-exposure-z 6` and each of the five given explicitly overrides it; `fit_status` `starts_disagree` with `--fmmr-both-on-disagree mask` and `resolve` when the two starts of `both` disagree (pleiotropy null PL); the default equals an explicit `--fmmr-start reference` and a single start never reports `starts_disagree`; `wald_ratio`, `max_abs_ld_direct_exposure_cs`, `n_cs_variants_shared` and `flags` | none |
| `mvsusie.R` | mvSuSiE end to end; package-free R reference (`testlib/mvsusie_ref.R`) for the published model (`--mvsusie-residual total --mvsusie-pip-min-lbf 0 --mvsusie-start default`), the defaults (estimated residual covariance, PIP filter), fixed residual values, `--mvsusie-prior coloc`, the second start (`--mvsusie-start`), `lbf_trait*` and the lfsr columns; the pattern file (`.mvsusie.patterns`: log-sum-exp of log weight + `pattern_lbf` equals `component_lbf` and weight × exp(`pattern_lbf` − `component_lbf`) equals `p_pattern.*` to 1e-8 for the canonical, coloc and custom priors, `pattern_lbf` against the reference, a pattern of weight 0, `--mvsusie-patterns-suffix`); p > n (matrix-free) fixture; option checks | mvsusieR 0.0.3.0518 (exact, published model) or >= 0.3 (credible sets, signal LBF, estimated residual covariance) |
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

## Golden headers

`tests/golden/headers/<name>.txt` holds the header line of every output file of
`region-assoc-twotraits` (plus `assoc.score` and `mvsusie.signals.coloc-prior`, whose
headers depend on an option). `schema.R` compares them exactly. After an intended
change of columns, rewrite them with
`QPGEN_UPDATE_GOLDEN=1 Rscript --vanilla tests/schema.R bin/qpgentools`, review the
diff, bump the schema string of the status or locus file if that file changed, and
update the column tables of `docs/tools/region_assoc_twotraits.md` (`docs_options.py`
fails until they match).

## Failure hook

`QPGEN_DEBUG_FAIL=<method>` (susie, coloc, mvsusie or fmmr) makes that method of
`region-assoc-twotraits` fail before it starts; `<method>:late` after it has
written its rows. The method's files are then header-only, its status rows are
`failed` with reason `debug_injected`, and the exit status is 2. Used by
`isolation.R` only.

## Numerical checks

Numbers are checked against R references (installed packages or the package-free
implementations in `testlib/`), against simulated truth with fixed seeds, or by
invariance (trait swap, unit scaling, standardization). There are no byte-level
numeric golden files: results differ in the last digits between Accelerate,
OpenBLAS and plain Eigen builds. Output files print `%.6g` or `%.12g`, so
tolerances are relative (`near_rel`) where values can be large.
