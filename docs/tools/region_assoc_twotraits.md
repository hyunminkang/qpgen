# Two-trait association and fine-mapping

`region-assoc-twotraits` analyses two quantitative traits measured on the same participants at one genomic region. It always writes the marginal association of every variant with both traits. On request it adds three fine-mapping analyses of the pair:

| Option | Method | What it answers |
|---|---|---|
| `--susie --coloc` | SuSiE on each trait separately, then coloc on every pair of credible sets | `PP.H4`: the posterior probability that a credible set of trait 1 and one of trait 2 share one causal variant |
| `--mvsusie` | One joint mvSuSiE fit of the two traits | For each joint signal, `p_shared` (it affects both traits), `p_trait1_only`, `p_trait2_only`, and a local false sign rate per trait |
| `--fmmr` | FinemappingMR (single-locus Mendelian randomisation with sample overlap), in both directions | A causal slope of one trait on the other with an interval, plus the split of the outcome's local genetic variance into mediated and direct parts |

The three answers are not on a common scale, and each method has its own conditions for producing output (a credible set per trait for `coloc.susie`, an active joint signal for mvSuSiE, an exposure signal for FinemappingMR). The methods run in the order SuSiE, coloc, mvSuSiE, FinemappingMR, on the same samples, genotypes and adjusted traits.

```bash
bin/qpgentools region-assoc-twotraits \
  --pgen-list genotypes.list --pheno phenotypes.tsv --cov covariates.tsv \
  --trait1 protein --trait2 outcome --region chr1:1000000-1200000 \
  --susie --coloc --mvsusie --fmmr --out protein_outcome
```

This writes `protein_outcome.assoc.tsv.gz`, the SuSiE, coloc, mvSuSiE and FinemappingMR files listed under [Output columns](#output-columns), one summary row per run in `protein_outcome.locus.tsv`, and `protein_outcome.status.tsv`, which is written last and records the outcome of every method. Use `--pgen`, `--psam` and `--pivar` for one genotype file set. The default phenotype and covariate formats are REGENIE's. Add `--output-lbf` for the per-variant log Bayes factor files and `--compare-preset harmonised` for common settings across the methods (see [Comparing the methods](#comparing-the-methods-locus-file-preset-and-residual-variance)).

## Shared inputs and preprocessing

* **Samples.** The analysis uses the participants with a non-missing value of both traits (complete cases; `--missing-str` sets the missing-value strings). Every method uses the same samples in the same order.
* **Covariates.** The covariates (`--cov`, `--cov-names`, `--cat-cov-names`) are projected out of the traits and out of the genotypes, so the genotype columns are covariate-adjusted. After LOCO subtraction (`--loco1`/`--loco2` or `--pred`) or `--rint-after-adj`, which can bring a covariate component back, the traits are projected off the covariates again; SuSiE is fitted on this projected trait, and mvSuSiE and FinemappingMR take the trait norms and correlation from it.
* **Usable variants.** A variant whose adjusted genotype has zero variance (monomorphic, or explained by the covariates) is unusable. It stays in the association file but has no evidence in any fine-mapping method: SuSiE gives it prior weight 0, coloc's `nsnps`, mvSuSiE's `n_variants` and FinemappingMR's `nsnps` count usable variants only.
* **Units.** The fine-mapping results do not depend on the units of the traits: multiplying a trait by a constant changes only the columns that are in trait units (`tests/invariance.R`, check `units`, multiplies the traits by 1000 and 0.001).
* **Marginal test.** The association file uses the Wald t-test, or the REGENIE-style score test with `--score`. The variant block of the fine-mapping files repeats the marginal statistics of the selected test. coloc's single-signal Bayes factors always use the Wald statistics.

## Independent SuSiE and coloc

### SuSiE

`--susie` fits SuSiE ("sum of single effects", individual-level IBSS) to each adjusted trait. The genotypes are standardized unless `--susie-no-standardize` is given. Each single effect's prior variance is estimated by maximising its likelihood over a search interval derived from the data, so the fit does not depend on the trait's units. An effect is inactive when its prior variance is at most 1e-9 × var(y) (per unit of the typical genotype column scale); inactive effects contribute to no PIP and no credible set. Credible sets are formed at `--susie-coverage` (0.95) and reported when their purity (minimum absolute correlation between members) is at least `--susie-min-abs-corr` (0.5); a set with the same members as an earlier one is a duplicate.

Convergence is an absolute change of the evidence lower bound (ELBO) below `--susie-tol` (default 1e-4) between sweeps, within `--susie-max-iter` sweeps (default 1000). The `elbo` column of `.susie.effects.tsv.gz` is the ELBO at the parameters of the last sweep. `--susie-residual estimate` (the default) updates the residual variance after every sweep; `total` fixes it at the sample variance of the adjusted trait (as `susie(estimate_residual_variance = FALSE)`), which puts SuSiE on the same noise level as methods that use the total trait variance. ELBO values are not comparable between the two modes.

Identifiers: `signal_id` is the single effect (1 to `--susie-L`) and is the `idx1` / `idx2` of the coloc file and the `lbf.L` column of the LBF file. `cs_id` numbers the reported sets of a trait in ascending `signal_id`. susieR orders credible sets by purity, so match rows to susieR or `coloc.susie` output on `idx1` / `idx2`, not on `cs1` / `cs2` or row order.

Effects: `mu` and `mu2` are the posterior mean and second moment given the variant, per unit of the SuSiE design column (per genotype SD by default, per allele with `--susie-no-standardize`). `post_beta` and `post_sd` are the same mean and its SD per ALT allele in the units of the adjusted trait, whatever the option.

### coloc

`--coloc` (requires `--susie`) follows `coloc.susie` / `coloc.bf_bf` of the R package coloc. For a pair of credible sets it combines the per-variant log Bayes factors of the two single effects that define the sets into the posterior probabilities of H0 (no association) to H4 (one shared causal variant). Every run with usable variants writes at least one coloc row; the `method` column says what was compared:

| `method` | Compared | Written when |
|---|---|---|
| `susie` | One credible set of each trait (`coloc.susie`) | Both traits have a credible set; one row per pair |
| `mixed` | A credible set of one trait against the single-signal Bayes factors of the other (`coloc.bf_bf`) | Exactly one trait has no credible set, unless `--coloc-abf never` |
| `abf` | The single-signal Bayes factors of both traits (`coloc.abf`) | `--coloc-abf always`, or `fallback` (the default) when a trait has no credible set |
| `none` | Nothing; the probabilities are `NA` | `--coloc-abf never` and a trait has no credible set |

For one answer per locus use the `susie` rows if there are any, otherwise the `mixed` rows, otherwise the `abf` row; the locus file applies this rule (`coloc_method`, `coloc_max_pp_h4`). An `abf` row with a high `PP.H1` means "trait 2 has no signal here"; a `none` row means "not tested". `status` is `ok`, `susie_not_converged` (a SuSiE fit used by the row did not converge) or `no_credible_set` (the `none` row).

The single-signal Bayes factor is that of `coloc.abf` for a quantitative trait with known SD: `r = W² / (W² + se²)`, `lABF = (log(1 − r) + r z²) / 2`, with `W = --coloc-abf-prior-sd × sdY` (0.15 × sdY by default). `beta` and `se` are the Wald statistics of the adjusted trait and `sdY` is its sample SD; `--score` changes the association file but not these Bayes factors.

**Priors.** `--coloc-p1`, `--coloc-p2` and `--coloc-p12` (1e-4, 1e-4, 5e-6) are per-variant priors, used as given on every row. Unlike `coloc.abf`, they are never rescaled when `nsnps × p ≥ 1`, and `p12` is 5e-6 for every row (`coloc.abf`'s own default is 1e-5). The prior odds of H4 against H3 are `p12 / ((nsnps − 1) p1 p2)`, so the prior probability of one shared variant given that both traits have a signal, P(H4 | H3 or H4), falls with the number of variants: 0.556 at 400 usable variants, 0.334 at 1000, 0.091 at 5000 and 0.048 at 10000 with the default priors. The prior masses of H1 to H4 sum to more than 1 over the region from 4071 variants at the defaults; the log then prints a notice with the implied P(H4 | H3 or H4). `prior_odds.H4_H3` and `prior_odds.H4_H1 = p12 / p1` (0.05 at the defaults) are written on every row.

`lsum.H1` to `lsum.H4` are the log sums of the Bayes factors before any prior, so the probabilities can be recomputed for other priors without a rerun:

```r
a <- c(0, log(p1) + lsum.H1, log(p2) + lsum.H2, log(p1) + log(p2) + lsum.H3, log(p12) + lsum.H4)
pp <- exp(a - max(a)) / sum(exp(a - max(a)))   # PP.H0 .. PP.H4
```

`SNP.PP.H4` in `.coloc.snp.tsv.gz` is the probability that the variant is the shared one **given H4**; it is not a colocalisation probability by itself.

Both traits come from the same samples, but coloc multiplies the two traits' Bayes factors as if they came from independent samples: it does not use the correlation of the traits that mvSuSiE and FinemappingMR model (see [Limits and cautions](#limits-and-cautions)).

## Joint fine-mapping with mvSuSiE

```bash
bin/qpgentools region-assoc-twotraits \
  --pgen-list genotypes.list --pheno phenotypes.tsv --cov covariates.tsv \
  --trait1 c1226 --trait2 c283 --region 13:27729870-28329870 \
  --mvsusie --output-lbf --out c1226_c283
```

mvSuSiE fits both adjusted traits together with up to `--susie-L` joint single effects ("signals"). Each signal sits at one variant (with location probabilities over the variants) and has a 2 × 2 prior covariance of its effects on the two traits, drawn from a fixed mixture of covariance patterns. The fit uses centered, standardized genotypes and adjusted traits scaled to unit sample SD on the complete cases. [Published methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12900646/) · [Reference implementation](https://github.com/stephenslab/mvsusieR/tree/9f28916)

### Prior

* **`canonical`** (the default when `--mvsusie-prior` is not set) reproduces the prior of the authors' two-trait simulations: seven patterns with fixed weight 1/7 each. Two allow an effect on one trait only (`trait1_only`, `trait2_only`); five allow both traits to be affected, with equal prior variance and genetic-effect correlation 0, 0.25, 0.5, 0.75 or 1 (`shared_r0` … `shared_r1`). The prior probability that a signal is shared is therefore 5/7. A weakly informed signal can have `p_shared` near 5/7.
* **`coloc`** gives the single-trait and shared classes coloc's per-variant weights: with s = p1 + p2 + p12 from `--coloc-p1`, `--coloc-p2` and `--coloc-p12` (validated also without `--coloc`), `trait1_only` has weight p1/s, `trait2_only` p2/s, and nine shared patterns have weight p12/(9s) each (0.4878, 0.4878 and 9 × 0.00271 with the defaults). The shared patterns `shared_ratio1e-4` … `shared_ratio1e4` are uncorrelated, with the larger prior variance 1 and the ratio var_trait2 / var_trait1 from 1e-4 to 1e4, so a shared call does not depend on the two traits having effects of similar size or on the sign coding of a trait. Only the odds of a shared against a single-trait effect are matched to coloc: `p_shared` is conditional on the signal existing (unlike `PP.H4`), and the prior odds of two distinct variants against one shared variant are about 9.8 at any region size, against 0.002 × (number of variants − 1) in coloc with the default priors.
* **A file** of patterns replaces the mixture; see [Custom prior](#custom-prior).

One overall variance scale per signal (`prior_variance`) is estimated by EM and shared by the two traits; the pattern shapes and weights are fixed. A zero scale switches the signal off (`status` `inactive`). [Reference prior constructor](https://github.com/stephenslab/mvsusieR/blob/9f28916/R/mash.R#L38-L74) · [Reference scale update](https://github.com/stephenslab/mvsusieR/blob/9f28916/R/single_effect_model.R#L37-L57)

### Residual covariance

The residual covariance is the 2 × 2 covariance of the noise of the two standardized traits. `--mvsusie-residual estimate` (the default) starts from the sample correlation matrix of the adjusted traits and replaces the covariance after every sweep by the expected residual cross-product divided by the sample size (as mvsusieR 0.3 with `estimate_residual_variance = TRUE`). `total` keeps the sample correlation matrix fixed, as the reference individual-data fit of commit `9f28916`; a large local effect then counts as noise, which hides secondary signals behind a strong one. `--mvsusie-residual-var V1,V2` (each in (0,1]) or `--mvsusie-residual-corr R` (strictly between −1 and 1) fix the covariance (`residual_mode` `fixed`; the value not given is 1 for a variance and the sample correlation for the correlation). They are an error together with an explicit `--mvsusie-residual estimate`, and `--mvsusie-residual-var` also with `total`. ELBO values are not comparable between modes. [Reference residual covariance](https://github.com/stephenslab/mvsusieR/blob/9f28916/R/dense_data.R#L46-L82)

Convergence is an absolute ELBO change below `--susie-tol` within `--mvsusie-max-iter` sweeps (1000). The fit uses the shared `X'X` when it is available and the region has fewer than twice as many variants as samples, or when it has no more variants than samples and at most 10,000 variants. `--mvsusie-residual total --mvsusie-pip-min-lbf 0 --mvsusie-start default` reproduces the results of mvsusieR commit `9f28916` and of earlier versions of this command.

### Second start

From the null start, two causal variants in LD, one per trait, are often fitted as one signal on both traits (`p_shared` near 1), a local optimum the sweeps do not leave. With `--mvsusie-start both` (the default) or `susie`, a second fit starts from the credible sets of the two independent SuSiE fits: one signal per set, where a trait-1 set and a trait-2 set that share a variant start as one signal on both traits (trait-1 sets in descending log BF, each taking the unmerged trait-2 set with the largest log BF among those sharing a variant with it), at most `--susie-L` signals, those with the largest log BF. The SuSiE start is reported when its ELBO is higher than that of the null start by more than `--susie-tol`. The SuSiE fits use the `--susie-*` settings (including `--susie-no-standardize`) and are also run without `--susie`; no SuSiE file is written then. Cost: the two SuSiE fits and one more joint fit.

If neither trait has a SuSiE credible set (`start_status` `no_susie_cs`), the SuSiE fits cannot be used (`susie_unavailable`) or the fit from the SuSiE start fails numerically (`susie_start_failed`), the null start is reported with a note in the log. `start_status` is `ok` when the requested starts were run and `default_only` with `--mvsusie-start default`.

This is a partial fix (see [Limits and cautions](#limits-and-cautions)). Flag loci where a shared call may be two distinct variants with `susie_cs_disjoint` = 1 on a signal with high `p_shared` (the per-trait SuSiE sets linked to the signal share no variant) and with a clearly positive `elbo_diff_starts`.

### Reading the joint fit

Check `converged` and `status`, then `p_trait1_only`, `p_trait2_only` and `p_shared` of each signal. These probabilities describe which traits the signal affects under the supplied prior; the `p_pattern.*` columns show how the probability is distributed among the patterns. Read `p_shared` together with `lbf_trait1/2` and `lfsr_trait1/2`:

* `lbf_trait1/2` is the natural-log Bayes factor of that trait alone at the variants where the joint signal sits (mvsusieR's `lbf_outcome`). A negative value means that trait alone shows no evidence there.
* `lfsr_trait1/2` is the signal's local false sign rate: the posterior probability of a zero or wrongly signed effect on that trait, averaged over the signal's candidate locations. A working convention: the signal affects trait t when `lfsr_trait`t < 0.05 at a reported signal (the mvSuSiE paper used 0.01), and is shared when that holds for both. Both `lfsr` and `p_shared` depend on the prior, so state the prior with any threshold.
* A high sharing probability does not establish that one trait mediates the effect on the other.

The signal and SNP tables answer different questions. A signal can have `p_shared` near one while two SNPs in perfect LD each have `pip_both_traits` near 0.5: the fit supports an effect on both traits and cannot resolve which SNP carries it. The SNP-level PIPs combine the signals with `in_pip` = 1 (a reported or duplicate credible set, or `component_lbf` ≥ `--mvsusie-pip-min-lbf`, default 2), which leaves out diffuse leftover signals that spread a probability near 1 thinly over the region; `pip_any_all` uses every active signal.

With `--susie-no-standardize` the joint fit still works on standardized genotypes (it applies the column SDs inside its matrix products); its results equal those of a run without the option up to rounding.

### Custom prior

`--mvsusie-prior FILE` replaces the mixture. This tab-separated file expects smaller effects in trait 2 for shared signals and gives more weight to opposite signs:

```text
name	weight	var_trait1	cov_12	var_trait2
trait1_only	0.30	1	0	0
trait2_only	0.30	0	0	1
shared_opposite	0.30	1	-0.15	0.04
shared_same_sign	0.10	1	0.15	0.04
```

The entries are covariance **shapes** in command-line trait order, for standardized traits and genotypes. In the example, trait 2's prior SD for a shared effect is one-fifth of trait 1's, and the two shared genetic-effect correlations are −0.75 and +0.75. Supply positive-semidefinite matrices with nonnegative weights summing to one and positive weight on at least one nonzero shape. Only the relative sizes matter: the fit divides all matrices by the largest variance among the patterns with positive weight, so multiplying the file by a constant changes `prior_variance` by the inverse factor and nothing else. `prior_variance` times a matrix of the file is the signal's prior covariance under that pattern. A file named `canonical` or `coloc` is given as `./canonical` or `./coloc`. The `.mvsusie.prior.tsv.gz` file of a run can be used as `--mvsusie-prior` in another run with the same trait order.

An all-zero matrix adds an explicit point-null class. Its weight enters the joint likelihood; for a signal with a positive scale, `p_null` is its posterior mass on that class and the four class probabilities sum to one. With the built-in priors `p_null` is zero for every active signal.

### Pattern log Bayes factors

`<out>.mvsusie.patterns.tsv.gz` gives, for every signal and prior pattern, the evidence for the signal under that pattern alone, so that prior weights can be estimated across many loci without refitting. `pattern_lbf` is the natural-log Bayes factor of the single effect when its covariance is that pattern times the signal's scale: the Bayes factors of the usable variants averaged with equal weights, computed in the signal's last update as `component_lbf` is (partial residuals after the other joint signals; the scale and residual covariance in use at that update, which equal the reported ones at convergence), without the pattern's weight. With w the prior weights, for every active signal

* `component_lbf` = log Σ_k w_k exp(`pattern_lbf`_k), and
* `p_pattern`_k = w_k exp(`pattern_lbf`_k − `component_lbf`).

An all-zero pattern has `pattern_lbf` 0. An inactive signal has `NA` in `pattern_lbf` and `p_pattern`. A pattern of weight 0 is not part of the fit: `pattern_lbf` is `NA` and `p_pattern` 0 (give it a small positive weight to obtain its Bayes factor). The values are conditional on the fit that was run (scales, other signals and residual covariance fitted with this run's weights), so weights estimated from these files by EM (r_lk ∝ w_k exp(`pattern_lbf`_lk), w_k = mean over signals of r_lk) are a one-step empirical-Bayes estimate, and they describe the signals detected at the chosen loci.

## FinemappingMR

```bash
bin/qpgentools region-assoc-twotraits \
  --pgen-list genotypes.list --pheno phenotypes.tsv --cov covariates.tsv \
  --trait1 protein --trait2 outcome --region chr1:1000000-1200000 \
  --fmmr --output-lbf --out protein_outcome
```

`--fmmr` fits the sample-overlap model of FinemappingMR in both directions: trait 1 as exposure and trait 2 as outcome (forward), then the reverse with a new slope. `--fmmr-direction forward` or `reverse` runs one. In every FinemappingMR file, `x` is the row's exposure and `y` its outcome.

### Model

A variant's standardized effect on the exposure is `b`; its outcome effect is `gamma × b + a`, where `a` is its direct (horizontally pleiotropic) effect. Exposure effects and direct effects each have a sum-of-single-effects prior (`--fmmr-Lx`, `--fmmr-Ly`, 10 each); the slope `gamma` has prior variance 1e6. Both directions use the same variants, samples, LD matrix and overlap correlation, including when neither trait has a SuSiE credible set.

* **Scores.** For each trait the signed score of variant j is `sqrt(n) × cor(G_j, trait)` on the adjusted data (the individual-data cross-product of manuscript §8.2.3); the likelihood uses these scores and the in-sample LD matrix. `z_x` and `z_y` in `.fmmr.snp.tsv.gz` are these scores; use them to reproduce a fit in R.
* **Overlap correlation.** With full sample overlap the overlap factor `n_overlap / sqrt(n_x n_y)` is 1, and the default `rho` is the Pearson correlation of the two adjusted traits. `--fmmr-rho` supplies an external estimate (for example a cross-trait LD score intercept). The phenotypic correlation includes any local genetic covariance, which matters at a large-effect locus. `|rho|` must be below 1.
* **Updates** run in the order direct effects, exposure effects, slope, with every single-effect variance estimated (starting at 0.2).
* **Scale.** `gamma` is in adjusted outcome SDs per adjusted exposure SD. The SNP effects are in adjusted trait SDs per SD of the adjusted ALT genotype.

The model, overlap derivation and one-step variance correction are in sections 5.2 and 8.3 of the manuscript. [Reference implementation](https://github.com/balr411/finemappingMR/blob/6c8be9cb6facb1d8e548cb72c5da10215aee0e11/R/finemappingMR_sampleOverlap.R) · [Manuscript overlap simulations](https://github.com/balr411/FinemappingMR_manuscript/blob/823446ddb0dbf3de83762a51588f0e8ee4e6c4f9/scripts/02_01.sim_randomCausal_sampleOverlap.R)

### Defaults and `--fmmr-robust`

The defaults are those of the R package `finemappingMR_sampleOverlap`, so `--fmmr` with no other FinemappingMR option reproduces the package:

| Setting | Default (R package) | `--fmmr-robust` sets |
|---|---|---|
| Start, `--fmmr-start` | `reference` | `both` |
| Slope stopping rule, `--fmmr-gamma-tol` | 0 (ELBO rule alone) | 1e-3 |
| Sweep limit, `--fmmr-max-iter` | 1000 | 10000 |
| SE of the slope, `--fmmr-se` | `standard` | `auto` |
| Exposure-strength gate, `--fmmr-min-exposure-z` | 0 (off) | 6 |

The sweep limit differs by one: the R loop starts its counter at 1 and stops before `max_iter`, so `max_iter = 1000` allows 999 sweeps where `--fmmr-max-iter 1000` allows 1000 (`tests/fmmr_overlap.R` compares `--fmmr-max-iter 3` with `max_iter = 4`). A fit that converges within 999 sweeps is the same in both; a fit that has not converged by then gets one more sweep here, so its raw `gamma` columns are those of sweep 1000, and a fit that converges exactly at sweep 1000 is `converged` here and not in the package. `--fmmr-max-iter 999` gives the package's limit exactly.

`--fmmr-robust` sets each of the five only where that option is not given on the command line, so an explicit option wins. It does not change `--fmmr-both-on-disagree` (default `mask`), `--fmmr-residual` (default `total`) or any other option. The log lists what it set and what it kept; the option table of the log and the settings strings of the status and locus files show the effective values, and the last key of the FinemappingMR settings string, `robust=yes|no`, records whether the switch was given. Without `--fmmr` the switch is an ignored option (a warning; an error under `--strict`).

The safer settings are not the default: their benefit has so far been shown only on the small fixed fixtures of `tests/fmmr_start.R` (see [Limits and cautions](#limits-and-cautions)).

### Starts

* `reference` (default): the slope and all effect means start at zero and the direct effects are updated first, as in the R package.
* `ratio`: the exposure effects come from an exposure-only pass, and the slope from the model's own slope update with no direct effects.
* `zero`: the same exposure effects, slope 0.
* `both`: `ratio` and `zero`; the fit with the higher ELBO is reported and the other is described by `gamma_alt`, `elbo_alt` and `converged_alt` (`NA` with one start).

`both` compares only its two starts, and both use the exposure effects of one exposure-only pass, so the reported `elbo_shifted` is not a global optimum: where that pass misses exposure signals (for example nearby signals with opposite signs), `reference` can reach a higher objective with more exposure components. Objectives from different `--fmmr-start` runs on the same data, `rho` and residual mode are comparable.

**Two starts that disagree.** Only `--fmmr-start both` fits twice. When both starts converge and `gamma` and `gamma_alt` differ by more than `sqrt(gamma_total_var)`, the data support two explanations about equally, typically a slope with one set of direct effects against a slope near 0 with another. Such a row gets `fit_status` `starts_disagree` and the flag `starts_disagree`, the log carries a warning, and `gamma`, `gamma_alt`, `elbo_shifted` and `elbo_alt` keep both fits. `--fmmr-both-on-disagree` sets the reporting columns: `mask` (default) leaves `mr_slope`, the SE, the interval, the variance decomposition and the two slope-dependent columns of `.fmmr.snp.tsv.gz` `NA`; `resolve` fills them from the fit with the higher ELBO (the one in `gamma`) and keeps `fit_status` `starts_disagree`. The option applies only with `--fmmr-start both`; with another start, including the default, it is ignored with a warning (an error under `--strict`).

### Convergence, status and the reported slope

A fit has converged when the ELBO changes by less than `--fmmr-tol` (1e-4) between sweeps. With `--fmmr-gamma-tol` above 0 the slope must also change by at most that many posterior SDs in a sweep, with an extrapolated remaining change of at most 0.05 SD. `fit_status` is the first that applies of:

| `fit_status` | Condition |
|---|---|
| `failed` | The objective became non-finite, or the estimated residual covariance was not positive definite |
| `no_exposure_signal` | No exposure effect was fitted (`gamma` 0, `gamma_var` 1e6) |
| `max_iter` | Not converged within `--fmmr-max-iter` sweeps |
| `weak_exposure` | The largest exposure \|z\| is below `--fmmr-min-exposure-z` (never with the default 0) |
| `starts_disagree` | `--fmmr-start both` only, see above |
| `converged` | Otherwise |

Unless `fit_status` is `converged`, or `starts_disagree` with `--fmmr-both-on-disagree resolve`, `mr_slope`, `corrected_se`, the interval, the variance decomposition, `mediated_outcome_effect` and `total_outcome_effect` are `NA`; `gamma`, its variances and the SNP effects keep their values.

**Standard errors.** `corrected_se` is the square root of the one-step corrected variance `gamma_total_var` (`se_type` `standard`) or of the conservative `gamma_total_var_conservative`, which inflates the expected conditional variance by 1/(1 − rho²) (`conservative`). `--fmmr-se standard` (default, as the R package) and `conservative` fix the choice; `auto` uses the conservative variance when \|rho\| ≥ 0.5, so the SE steps up (by about 15% at 0.5) where \|rho\| crosses 0.5. The interval is `gamma ± 1.96 × corrected_se`. `gamma_var` is **not** a standard error: it is the variance of the slope's mean-field factor, which treats the exposure effects as known; it equals the R package's `gamma_var` and is written for that comparison.

**Residual covariance.** `--fmmr-residual total` (default) is the R package's model: unit noise variances and correlation `rho`. `estimate` re-estimates the 2 × 2 residual covariance after every sweep from the expected residuals, starting from unit variances and the sample correlation (the exposure-only pass of a start estimates the exposure's residual variance the same way). The slope stays on the scale of the total trait SDs; the gain is in the exposure components, since a secondary exposure signal behind a strong lead is tested against the residual rather than the total variance. In this mode `--fmmr-rho` is an error, the conservative variance (with the estimated residual correlation) is always the SE, `resid_var_x`, `resid_var_y` and `resid_corr` report the estimate, and `elbo_shifted` is not comparable with `total` mode. If the estimate leaves the positive-definite region (a variance below 1e-6 or a squared correlation within 1e-8 of 1) the fit ends with `fit_status` `failed`. This mode has no counterpart in the R package.

### Reading a result

* `wald_ratio` (`lead_z_y / lead_z_x` at the lead exposure variant) is the single-variant ratio estimate on the scale of `gamma`; compare the two when there is one exposure set and no direct set.
* With one exposure signal (`n_cs_b` ≤ 1, flag `single_instrument`) a slope carries much the same information as colocalisation and cannot separate mediation from a direct effect of the same variant.
* `direct_near_exposure` (a reported direct set within \|r\| ≥ 0.9 of a reported exposure set) is how a slope absorbed by a proxy of the exposure variant looks.
* `outcome_stronger` (\|`lead_z_y`\| > \|`lead_z_x`\|) is typical of the reverse fit of a forward effect. A reverse slope is not evidence of reverse causation.
* With `n_active_b` 0 the slope is prior-dominated; with `converged` 0, inspect a longer fit.

### How much of the outcome signal goes through the exposure?

The variance columns of `.fmmr.tsv.gz` split the fitted local genetic variance of the outcome. They are on the scale of the standardized adjusted phenotype: `outcome_direct_var` 0.02 means the direct genetic score from this locus has 2% of the adjusted outcome's variance. With R the in-sample LD matrix, b the exposure effects and a the direct effects, for one posterior draw:

| Column | Definition | Interpretation |
|---|---|---|
| `exposure_local_var` | B = bᵀRb | Local genetic variance of the exposure |
| `outcome_mediated_var` | M = γ²B | Outcome variance from local effects through the exposure |
| `outcome_direct_var` | D = aᵀRa | Outcome variance from local effects outside the exposure pathway |
| `outcome_cross_term` | C = 2γ bᵀRa | Twice the covariance of the mediated and direct scores; negative means cancellation |
| `outcome_local_var` | T = M + D + C | Total fitted local genetic variance of the outcome |
| `direct_pathway_share` | D / (D + M) | Share of the direct pathway before the covariance, averaged over draws where it is defined |
| `prob_direct_gt_mediated` | P(D > M) | Probability that direct effects account for more variance than mediated ones (strict comparison) |

The point estimates are approximate posterior means over `--fmmr-samples` joint draws (seed `--fmmr-seed`); each has `_ci95_low` / `_ci95_high` columns with the 2.5th and 97.5th percentiles. For each pair of drawn SNP effects the slope is taken from its distribution conditional on those effects, so the summaries account for the dependence between slope and effects and can differ from `gamma²` × `exposure_local_var`. They use every fitted effect, including effects whose credible sets were filtered.

### Components and credible sets

`signal_type` is `exposure_effect` or `direct_outcome_effect`; `signal_id` is the component number within that family. A component is `reported` (its set reached the coverage and purity thresholds), `low_purity`, `duplicate` (same members as an earlier reported set of the family, `duplicate_of`) or `inactive` (prior variance at most 1e-9; set fields `NA`). Purity is the minimum absolute correlation between members, estimated on a sample of 100 variants for larger sets. `--susie-coverage` and `--susie-min-abs-corr` apply to FinemappingMR even when it runs alone. `conditional_effect` and `conditional_sd` are the posterior mean and SD **given that the variant carries the component's effect**.

## Effect scales across methods

| Method | Columns | Units |
|---|---|---|
| SuSiE | `mu`, `mu2` | per unit of the SuSiE design column (genotype SD, or allele with `--susie-no-standardize`), adjusted trait units |
| SuSiE | `post_beta`, `post_sd` | per ALT allele, adjusted trait units |
| mvSuSiE | `beta_trait*`, `sd_trait*`, `mean_beta_trait*` | per ALT allele, adjusted trait units |
| FinemappingMR | `exposure_effect`, `direct_outcome_effect`, `conditional_effect`, … | adjusted trait SDs per SD of the adjusted ALT genotype |
| FinemappingMR | `gamma`, `mr_slope` | adjusted outcome SDs per adjusted exposure SD |
| All | `marginal_beta_*`, `beta`, `BETA.*` | per ALT allele, adjusted trait units |

To convert a FinemappingMR effect, `per allele = (effect per SD) × trait_sd / geno_sd`, with `trait_sd1` / `trait_sd2` from the locus file and `geno_sd` from the variant block; multiply a slope by `trait_sd(outcome) / trait_sd(exposure)` for trait units.

## Comparing the methods: locus file, preset and residual variance

### Locus file

`<out>.locus.tsv` (plain text, `--locus-suffix`) has one header line and one row for the run, whatever was requested, so the files of many loci concatenate into one table (drop the repeated headers). It is written after the method files and before the status file. A method's columns repeat what its own files report, with the same digits; they are `NA` when the method was not requested or its files are header-only. The columns are listed under [`.locus.tsv`](#locustsv). Stratifications they support: FinemappingMR rows with and without an instrument (`fmmr_*_n_cs_b`, `fmmr_*_flags`); loci where the outcome has a SuSiE credible set or not (`susie_n_cs2`, `coloc_method`); bins of `lead_pve1`; \|`trait_corr`\| below or above 0.5 (where `--fmmr-se auto` switches); bins of `lead_r2_12`; `mvsusie_n_susie_cs_disjoint` > 0, where a shared call may be two distinct variants. A method that wrote no answer (a header-only file, no credible set, a masked slope) should be counted as a negative call, not dropped.

### `--residual-variance`

| Value | SuSiE (`--susie-residual`) | mvSuSiE (`--mvsusie-residual`) | FinemappingMR (`--fmmr-residual`) |
|---|---|---|---|
| `method` (default) | `estimate` | `estimate` | `total` |
| `estimate` | `estimate` | `estimate` | `estimate` |
| `total` | `total` | `total` | `total` |

`--residual-variance estimate` or `total` sets the three per-method options where they were not given; a per-method option on the command line keeps its value. `total` fixes the noise (co)variance at that of the adjusted traits, so a strong signal elsewhere in the region inflates the noise of all three methods alike; `estimate` lets each method estimate it inside its own model. In both modes FinemappingMR's slope is in total trait SDs. `--mvsusie-residual-var` and `--mvsusie-residual-corr` still fix mvSuSiE's covariance. With `estimate`, `--fmmr-rho` is an error and FinemappingMR uses the conservative SE. ELBO values are not comparable between modes.

### `--compare-preset harmonised`

The preset sets common values for a comparison of the methods. It only fills in options that were not given, so an option on the command line wins, and it does not switch a method on. The log lists what it set and what was kept, and the locus file records `preset`, `preset_overrides` and the effective settings of every method.

| Option | Preset value | Default |
|---|---|---|
| `--susie-L`, `--fmmr-Lx`, `--fmmr-Ly` | 10 | same |
| `--susie-max-iter`, `--mvsusie-max-iter` | 1000 | same |
| `--fmmr-max-iter` | 10000 | 1000 |
| `--susie-tol` (SuSiE and mvSuSiE), `--fmmr-tol` | 1e-4 | same |
| `--susie-coverage`, `--susie-min-abs-corr` | 0.95, 0.5 | same |
| `--residual-variance` | `total` | `method` |
| `--mvsusie-prior` | `coloc` | `canonical` |
| `--fmmr-samples`, `--fmmr-seed` | 1000, 1 | same |

With today's defaults the preset is therefore `--residual-variance total --mvsusie-prior coloc --fmmr-max-iter 10000`. `preset` is `harmonised+custom` when an option of the preset was given with another value (a per-method residual option other than `total`, `--mvsusie-residual-var` and `--mvsusie-residual-corr` count); this includes an explicit `--fmmr-max-iter 1000`.

The preset does not set the FinemappingMR start, stopping rule, gate or SE (`--fmmr-start`, `--fmmr-both-on-disagree`, `--fmmr-gamma-tol`, `--fmmr-min-exposure-z`, `--fmmr-se`). A preset run without them fits FinemappingMR with the R package's settings except for the sweep limit (`settings_fmmr` shows `max_iter=10000;tol=0.0001;gamma_tol=0;min_exposure_z=0;start=reference;both_on_disagree=NA;se=standard`); it differs from a default run only for a fit not converged after 1000 sweeps. With `--fmmr-robust` the order is: an option on the command line, then `--fmmr-robust`, then the preset (the two agree on `--fmmr-max-iter 10000`); an option set by `--fmmr-robust` does not make `preset` `harmonised+custom`. The preset uses `total` because the estimated residual covariance of FinemappingMR has not been calibrated on large regions; `--compare-preset harmonised --residual-variance estimate` runs the other arm.

What the preset matches and what it cannot:

* The coloc-matched mvSuSiE prior gives the single-trait and shared classes the weights p1 : p2 : p12. This matches coloc's prior odds of H4 against H1 (p12 / p1). It does not match the odds of a shared against two distinct causal variants, which in coloc depend on the number of variants (`prior_odds.H4_H3`) and in mvSuSiE do not.
* FinemappingMR has no discrete sharing prior.
* The L budgets differ in meaning: 10 effects per trait (SuSiE), 10 joint effects (mvSuSiE), 10 exposure plus 10 direct effects (FinemappingMR).
* `--susie-no-standardize` and `--coloc-abf` are not part of the preset.

## Batch runs: files, status and exit codes

These rules apply to every method and are meant for runs over many loci under a workflow manager.

**Complete files only.** Every output is written as `<name>.tmp.<pid>` in the output directory and renamed to its final name when its method has finished: the association file after the marginal tests, then the SuSiE, coloc, mvSuSiE and FinemappingMR files, then the locus file and the status file. A file under its final name is therefore complete. A file of an earlier run under the same name is removed when the run opens its outputs, the status and locus files first. After a fatal error (exit status 1) or one of the signals SIGTERM, SIGINT, SIGHUP, SIGQUIT and SIGXCPU the temporaries are removed; files of methods that had already finished stay. After removing the temporaries the process ends by the signal itself, so a shell loop over loci stops at Ctrl-C and a shell reports 128 + signal. A signal that was ignored when the program started (`nohup`, a background job of a non-interactive shell) stays ignored. SIGKILL or a crash can leave `*.tmp.<pid>` files, never a truncated file under a final name.

**Status file.** `<out>.status.tsv` (plain text, `--status-suffix`) is written last, and the status file of an earlier run is the first file removed when the outputs are opened, so its presence means that the last run that opened its outputs reached its end. A run that stops before that (an invalid option, an input file that cannot be read) leaves the files of an earlier run as they were, the status file included: read the status file together with the exit status of the run. It has one row per requested unit: `assoc`, `susie` per trait, `coloc`, `mvsusie`, `fmmr` per direction (`exposure>outcome`). The SuSiE fits that run only for the mvSuSiE start have no row unless they failed: then there is a `failed` `susie` row per trait (message `SuSiE fit for the mvSuSiE start: ...`), the exit status is 2, and the joint fit used its null start (`start_status` `susie_unavailable`). The columns are listed under [`.status.tsv`](#statustsv).

`status` is `ok`, `skipped` (a condition of the data does not allow the method; exit status 0 unless `--strict`) or `failed` (a numerical failure inside the method; exit status 2). Reasons for `skipped`: `no_variants`, `no_usable_variants`, `too_few_samples`, `zero_trait_variance` (all fine-mapping methods; a trait that is constant or a linear combination of the covariates: its sum of squares after the covariate adjustment is at most 1e-20 of the uncentered sum of squares before it, or exactly 0 or not finite after LOCO or `--rint-after-adj`; the trait SDs, correlation and lead variants of the locus file are then `NA`), `too_many_variants` (more than `--max-finemap-vars` variants loaded; all fine-mapping methods), `singular_trait_correlation` (mvSuSiE and FinemappingMR when the two adjusted traits are collinear; SuSiE and coloc still run) and `dependency_skipped` (coloc when the SuSiE fits failed). Reasons for `failed`: `nonfinite_objective`, `nonfinite_posterior`, `singular_residual_covariance` (a numerical failure inside a fit), `out_of_memory` and `exception`. With status `ok` the reason is `.`, except `no_cs_trait1`, `no_cs_trait2` or `no_cs_both` for a coloc run that had no pair to test (`--coloc-abf never`), and `singular_traits_explicit_corr` when the traits are collinear but `--mvsusie-residual-corr` or `--fmmr-rho` supplied the correlation: the fit then runs with a warning and its results are not meaningful.

**Skipped and failed methods.** A skipped method writes all of its files with the header only (the mvSuSiE prior file keeps its rows), with the same header as a complete run (the LBF files included: their number of `lbf` columns is the requested one). A FinemappingMR direction whose fit fails keeps its row in `.fmmr.tsv.gz` with `fit_status` `failed` and `NA` rows per variant; the other direction is still fitted. A failed mvSuSiE fit leaves header-only mvSuSiE files. In both cases the files of the other methods are complete and unchanged.

| Exit status | Meaning |
|---:|---|
| 0 | Every requested unit is `ok` or `skipped`. |
| 2 | At least one unit `failed`, or, with `--strict`, was `skipped`. All files, including the status file, are complete. |
| 1 | Fatal error (invalid option, unreadable input, I/O error). No status file of this run; outputs that were not finished are absent. |
| 255 | Fatal error raised inside the genotype reader (for example a `.pgen` / `.bed` file that is not a valid genotype file). As for 1. |
| 128 + signal | The process was ended by a signal: 143 SIGTERM, 130 SIGINT, 129 SIGHUP, as reported by the shell. |

Still fatal (exit status 1) after the outputs were opened: errors reading the inputs, a failed marginal test, an I/O error, an error raised inside an independent SuSiE fit, and a custom mvSuSiE prior that cannot be represented with the residual covariance of the data.

**Option checks.** All option values are checked before any output file is opened; the error names the option. `--region` must be `CHROM:BEG-END` with `1 <= BEG <= END`; it is split at the first colon, so `CHROM` cannot contain a colon or white space. `--pheno-format` and `--cov-format` must be one of their listed values. An integer option outside the 32-bit range is an error. The input files named on the command line (`--pgen`, `--psam`, `--pivar` or `--pgen-list`, `--pheno`, `--cov`, `--sample`, `--loco1`, `--loco2`, `--pred`) must exist and be readable, also before any output file is opened, so a mistyped path leaves the files of an earlier run in place (the files listed inside `--pgen-list` and `--pred` are not checked at this point). Two outputs with the same name (through the `--*-suffix` options) are an error. An option given without the method that uses it is reported with a warning and ignored, whatever its value: the `--fmmr-*` options without `--fmmr`; `--mvsusie-residual`, `--mvsusie-residual-var`, `--mvsusie-pip-min-lbf`, `--mvsusie-start`, `--mvsusie-max-iter` and `--mvsusie-patterns-suffix` without `--mvsusie` (`--mvsusie-prior` and `--mvsusie-residual-corr` without `--mvsusie` are errors); `--coloc-abf`, `--coloc-abf-prior-sd` and the coloc suffixes without `--coloc`; `--coloc-p1`, `--coloc-p2`, `--coloc-p12` without `--coloc` or `--mvsusie-prior coloc`; `--susie-max-iter`, `--susie-residual` and `--susie-no-standardize` when no independent SuSiE fit runs (they are used by `--susie` and by the SuSiE fits of the mvSuSiE start); `--susie-L` and `--susie-tol` without `--susie` or `--mvsusie`; `--susie-coverage`, `--susie-min-abs-corr`, `--max-finemap-vars`, `--output-lbf`, `--compare-preset` and `--residual-variance` without any fine-mapping method; the SuSiE suffixes without `--susie`. `--fmmr-both-on-disagree` without `--fmmr-start both` (which includes the default start, `reference`; its value must still be `mask` or `resolve`) and an explicit `--fmmr-se standard` with `--fmmr-residual estimate` count as ignored options as well. With `--strict` every ignored option is an error.

**Memory.** Before the fine-mapping methods start, the log gives a rough estimate of the peak memory: 0.2 GB plus 8 bytes for each entry of the genotype matrix (n × p), of `X'X` (p × p, when it is built), and of FinemappingMR's LD matrix (usable variants squared). `X'X` is built once and shared by the methods: 3.2 GB at 20000 variants, the default `--max-finemap-vars`. A warning is printed above 16 GB.

## Limits and cautions

The numbers below were measured on small simulated loci (at most 400 variants; the FinemappingMR fixtures and simulated loci have 16 to 150 variants and 600 to 20000 samples). None of the methods has been validated at 1000 or more variants per region; in particular the null calibration of mvSuSiE's default residual estimation and PIP threshold at p ≥ 1000 has not been run.

**FinemappingMR, `reference` start (the default) on a null.** With no causal effect, the reference start can stop at a slope near `rho` with a small SE and report it as converged. On two fixed null fixtures of `tests/fmmr_start.R` (`T9001`, `T9010`: n 3000, 60 variants, noise correlation 0.8) the default forward fit reported `mr_slope` 0.675 and 0.658 (SE 0.034 and 0.035) with `rho` 0.676 and 0.659 and `fit_status` `converged`; `--fmmr-robust` reported 0.016 and 0.002. On the nine other null fixtures of that test the reference start stopped at slopes of 0.17 to 0.54, each with one direct-effect credible set (two `converged`; seven `max_iter` at 1000 sweeps, which the default reports as `NA`). The flag `direct_near_exposure` and a `gamma` far from `wald_ratio` mark such rows.

**FinemappingMR, `ratio` start and `--fmmr-start both` under pleiotropy.** On the pleiotropy null fixture `PL` of `tests/fmmr_start.R` (true slope 0; a variant with effects on both traits plus an exposure-only and an outcome-only variant) the `ratio` start converges at `gamma` 0.714 (SE 0.059), within 0.4 ELBO units of a fit at 0.08 from the `zero` and `reference` starts; with `--fmmr-residual estimate` the ratio start reaches the same false slope. `--fmmr-start both` reports `starts_disagree` there. The disagreement rule also masks true effects: on fixture `PT` (true slope 0.3, an instrument with its own direct effect on the outcome) the two starts converge at 0.72 and 0.19, `fit_status` is `starts_disagree` and the slope is `NA` under `mask`; the start with the lower ELBO is the one nearer the truth, and the default `reference` start reports 0.72 (SE 0.061) as converged. With a similar generator and two starts, a reviewer found `starts_disagree` in 13 of 14 forward fits of a true effect. `--fmmr-both-on-disagree resolve` reports the higher-ELBO fit, which is not necessarily the nearer one.

**FinemappingMR, reverse direction.** The reverse fit of a real forward effect is not evidence of reverse causation. Its two starts often land at about 0 and about 1/`gamma` of the forward fit; in 23 small simulated loci with a true forward effect (11 from the generator of `tests/fmmr_overlap.R`: n 600, 24 variants, slope 0.4; 12 from that of `tests/fmmr_residual.R`: n 2000, 80 variants, slope 0.15), the reverse row with two starts and the exposure gate at 6 (settings that `--fmmr-robust` now sets, then the defaults) was `starts_disagree` in 12 and `weak_exposure` in 6 more, while no forward fit was affected. The reverse rows under the current defaults were not counted. Read the flag `outcome_stronger`.

**FinemappingMR, `gamma_var`.** `gamma_var` is not a standard error (see [Standard errors](#convergence-status-and-the-reported-slope)); use `corrected_se`. The SE switch of `--fmmr-se auto` and the conservative SE of `--fmmr-residual estimate` have not been re-validated for coverage with this binary.

**mvSuSiE, second start.** The SuSiE start is a partial fix for two causal variants in LD being merged into one shared signal. Each extra signal costs about log(number of variants) in the ELBO, so in large regions the merged solution can still win. In a planning prototype (not this binary) with two distinct causal variants at r about 0.8 (z about 9 each) and 400 variants, a shared signal was still reported in 17% of regions with `--mvsusie-prior coloc` and in 43% with the canonical prior (100% from the null start alone, 30 regions, n 20000), so at 400 variants the second start removed about five in six of these calls with the coloc prior and somewhat more than half with the canonical prior. For larger regions there is only an extrapolation of that prototype by the log(number of variants) cost, not a measurement: it predicts that with the canonical prior 60 to 70% of such regions still report a shared signal at 1000 variants and about 72% at 5000 (10 to 25% at 1000 with the coloc prior), and it was optimistic at 400 variants, where it predicted 5% for the coloc prior against the 17% observed. None of these rates has been measured with this binary or at p ≥ 1000.

**coloc and the mvSuSiE prior.** coloc treats the two traits as if they came from independent samples: the Bayes factors are multiplied and the trait correlation of the shared samples is not used. Its prior odds also differ from those of the canonical mvSuSiE prior: coloc puts prior odds p12/p1 = 0.05 on a shared against a single-trait variant and odds of H4 against H3 that fall with the number of variants, while the canonical prior puts 5/7 on a shared signal at any region size. The two methods' sharing calls are therefore not comparable without `--mvsusie-prior coloc`, and even then only the H4:H1 odds match.

## Option reference

Defaults are those printed by `region-assoc-twotraits --help`. "not set" means the option has no value unless given. Options of a method given without that method are ignored with a warning (see [Option checks](#batch-runs-files-status-and-exit-codes)).

### Input

| Option | Default | Meaning |
|---|---|---|
| `--pgen` | not set | PLINK2 genotype file (or PLINK1 `.bed`); with `--psam` and `--pivar` |
| `--psam` | not set | PLINK2 sample file |
| `--pivar` | not set | Bgzipped, tabix-indexed pvar file |
| `--pgen-list` | not set | File with lines `CHROM BEG END PGEN PSAM PIVAR`, in place of the three options above |
| `--pheno` | not set | Phenotype matrix containing both traits |
| `--sample` | not set | File mapping sample IDs of the phenotype file to those of the genotype file (columns `--colname-pheno-sample`, `--colname-geno-sample`) |
| `--cov` | not set | Covariate matrix (optional) |
| `--loco1` | not set | REGENIE step-1 LOCO predictions of trait 1; must be given with `--loco2`; same adjustment as `--pred` |
| `--loco2` | not set | REGENIE step-1 LOCO predictions of trait 2 |
| `--pred` | not set | REGENIE step-1 `*_pred.list` listing both traits; the adjusted phenotype is scaled to unit SD, the LOCO prediction of the region's chromosome is subtracted, and (unless `--rint-after-adj`) the result is rescaled to the original SD |
| `--pheno-format` | `regenie` | `regenie`, `tensorqtl`, `tsv-sample-col` or `tsv-sample-row` |
| `--missing-str` | `NA` | Comma-separated missing-value strings; samples missing either trait are excluded |
| `--cov-format` | `regenie` | `regenie`, `tsv-sample-col` or `tsv-sample-row` |
| `--cov-names` | not set | Covariates to use (all columns when not set); ranges such as `PC{1:10}` are expanded; as REGENIE's `--covarColList` |
| `--cat-cov-names` | not set | Categorical covariates, replaced by L − 1 indicator columns (first level in sorted order is the reference); as REGENIE's `--catCovarList` |
| `--max-cat-levels` | 10 | Maximum number of levels of a categorical covariate |
| `--trait1` | not set | Trait ID of the first trait (required); the exposure of the forward FinemappingMR fit |
| `--trait2` | not set | Trait ID of the second trait (required) |
| `--region` | not set | `CHROM:BEG-END` (required) |
| `--min-af` | 0 | Minimum allele frequency of a variant |
| `--max-af` | 1 | Maximum allele frequency of a variant |
| `--min-ac` | 0 | Minimum allele count of a variant |
| `--max-ac` | 1e9 | Maximum allele count of a variant |
| `--threads` | 0 | BLAS/LAPACK threads for the linear algebra (0 = library default) |

### Output

| Option | Default | Meaning |
|---|---|---|
| `--out` | not set | Output prefix |
| `--assoc-suffix` | `.assoc.tsv.gz` | Association file |
| `--susie-cs-suffix` | `.susie.cs.tsv.gz` | SuSiE credible sets |
| `--susie-lbf-suffix` | `.susie.lbf.tsv.gz` | SuSiE per-variant log Bayes factors (`--output-lbf`) |
| `--susie-effects-suffix` | `.susie.effects.tsv.gz` | SuSiE per-effect summary |
| `--coloc-suffix` | `.coloc.tsv.gz` | coloc summary, one row per tested pair |
| `--coloc-snp-suffix` | `.coloc.snp.tsv.gz` | Per-variant coloc output |
| `--status-suffix` | `.status.tsv` | Status file, written last |
| `--locus-suffix` | `.locus.tsv` | Locus file, one row per run |
| `--mvsusie-patterns-suffix` | `.mvsusie.patterns.tsv.gz` | mvSuSiE pattern file (the other mvSuSiE and FinemappingMR files have fixed suffixes) |

### Cross-method

| Option | Default | Meaning |
|---|---|---|
| `--compare-preset` | `none` | `none` or `harmonised` (see the preset table) |
| `--residual-variance` | `method` | `method`, `estimate` or `total`; sets `--susie-residual`, `--mvsusie-residual` and `--fmmr-residual` where not given |

### Auxiliary

| Option | Default | Meaning |
|---|---|---|
| `--jump-thres-bp` | 1000000 | Jump threshold in base pairs for the variant index |
| `--max-allowed-vars` | 1000000 | Maximum number of variants held in memory at once |
| `--max-finemap-vars` | 20000 | With more variants loaded in the region every fine-mapping method is skipped (`too_many_variants`); the association file is still written |
| `--strict` | off | Ignored options are errors, and a skipped method gives exit status 2 |
| `--icol-pivar-idx` | 9 | 1-based column of the variant ID in the pvar file |
| `--colname-pheno-sample` | `pheno` | With `--sample`: column of the phenotype-file sample IDs |
| `--colname-geno-sample` | `geno` | With `--sample`: column of the genotype-file sample IDs |
| `--rint-before-adj` | off | Rank-based inverse normal transformation before covariate adjustment |
| `--rint-after-adj` | off | Rank-based inverse normal transformation after covariate adjustment |
| `--score` | off | REGENIE-style score test in the association file (`ZSTAT` in place of `TSTAT`) |
| `--space-delim` | off | Input tables are delimited by single spaces instead of tabs |

### SuSiE

| Option | Default | Meaning |
|---|---|---|
| `--susie` | off | SuSiE fine-mapping of each trait |
| `--susie-L` | 10 | Maximum number of single effects per SuSiE fit and per joint mvSuSiE fit |
| `--susie-max-iter` | 1000 | Maximum IBSS sweeps of the SuSiE fits |
| `--susie-coverage` | 0.95 | Credible-set coverage (SuSiE, mvSuSiE, FinemappingMR) |
| `--susie-min-abs-corr` | 0.5 | Minimum purity of a reported credible set (SuSiE, mvSuSiE, FinemappingMR) |
| `--susie-tol` | 1e-4 | Absolute ELBO change for convergence (SuSiE and mvSuSiE) |
| `--susie-no-standardize` | off | Original genotype units in the SuSiE fits; mvSuSiE still uses standardized genotypes |
| `--susie-residual` | `estimate` | `estimate` or `total` (fixed at the sample variance of the adjusted trait) |
| `--output-lbf` | off | Per-variant log Bayes factor files for SuSiE, mvSuSiE and FinemappingMR |

### mvSuSiE

| Option | Default | Meaning |
|---|---|---|
| `--mvsusie` | off | Joint fit of the two traits |
| `--mvsusie-prior` | not set (`canonical`) | `canonical`, `coloc` or a pattern file |
| `--mvsusie-residual` | `estimate` | `estimate` (re-estimated every sweep) or `total` (fixed at the covariance of the adjusted traits) |
| `--mvsusie-residual-var` | not set | `V1,V2`: fixed residual variances of the standardized traits, each in (0,1] |
| `--mvsusie-residual-corr` | not set | Fixed residual correlation, strictly between −1 and 1 (default when only `--mvsusie-residual-var` is given: the sample correlation) |
| `--mvsusie-pip-min-lbf` | 2 | SNP-level PIPs and mean effects use signals with a credible set or `component_lbf` at least this value; 0 uses all active signals |
| `--mvsusie-start` | `both` | `both` (null start and SuSiE start, higher ELBO reported), `default` (null start) or `susie` |
| `--mvsusie-max-iter` | 1000 | Maximum joint sweeps |

### coloc

| Option | Default | Meaning |
|---|---|---|
| `--coloc` | off | coloc of the two traits (requires `--susie`) |
| `--coloc-p1` | 1e-4 | Prior probability that a variant is causal for trait 1 only |
| `--coloc-p2` | 1e-4 | Prior probability that a variant is causal for trait 2 only |
| `--coloc-p12` | 5e-6 | Prior probability that a variant is causal for both traits |
| `--coloc-abf` | `fallback` | Single-signal ABF rows: `fallback` (only when a trait has no credible set), `always` or `never` |
| `--coloc-abf-prior-sd` | 0.15 | Prior SD of the per-allele effect for the ABF, in units of the adjusted trait SD |

### FinemappingMR

| Option | Default | Meaning |
|---|---|---|
| `--fmmr` | off | Sample-overlap FinemappingMR |
| `--fmmr-direction` | `both` | `both`, `forward` (trait 1 to trait 2) or `reverse` |
| `--fmmr-rho` | not set | Overlap correlation (default: Pearson correlation of the two adjusted traits) |
| `--fmmr-Lx` | 10 | Maximum exposure effects |
| `--fmmr-Ly` | 10 | Maximum direct outcome effects |
| `--fmmr-robust` | off | Sets `--fmmr-start both`, `--fmmr-gamma-tol 1e-3`, `--fmmr-max-iter 10000`, `--fmmr-se auto` and `--fmmr-min-exposure-z 6` where not given |
| `--fmmr-start` | `reference` | `reference`, `ratio`, `zero` or `both` |
| `--fmmr-max-iter` | 1000 | Maximum full sweeps. 1000 is the value of the R package's `max_iter`, whose loop stops after `max_iter − 1` = 999 sweeps; `--fmmr-max-iter 999` is the package's exact limit |
| `--fmmr-tol` | 1e-4 | Absolute ELBO change for convergence |
| `--fmmr-gamma-tol` | 0 | Also require the slope to change by at most this many posterior SDs per sweep; 0 = ELBO rule alone |
| `--fmmr-min-exposure-z` | 0 | Slope reported as `NA` (`weak_exposure`) below this largest exposure \|z\|; 0 disables |
| `--fmmr-both-on-disagree` | `mask` | With `--fmmr-start both` only: `mask` or `resolve` |
| `--fmmr-se` | `standard` | `standard`, `auto` (conservative when \|rho\| ≥ 0.5) or `conservative` |
| `--fmmr-residual` | `total` | `total` (unit variances, correlation `rho`) or `estimate` |
| `--fmmr-samples` | 1000 | Posterior draws for the slope uncertainty and variance summaries |
| `--fmmr-seed` | 1 | Non-negative seed of the draws |

## Output columns

The first column name of every header starts with `#`, which is left out below. `NA` marks a value that does not apply. Rows of the fine-mapping files carry the trait IDs (or `exposure` and `outcome`) and `region` (`CHROM_BEG_END`) so that files of many loci can be concatenated, with two exceptions: `.coloc.snp.tsv.gz` and `.mvsusie.prior.tsv.gz` have no trait or region column. Join `.coloc.snp.tsv.gz` to `.coloc.tsv.gz` within one run on `method`, `cs1`, `cs2`, `idx1`, `idx2`, and add the trait and region keys yourself before concatenating either file across runs. Which files are written: the association, locus and status files always; the SuSiE files with `--susie`; the coloc files with `--coloc`; the mvSuSiE files with `--mvsusie`; the FinemappingMR files with `--fmmr`; the three LBF files only with `--output-lbf`.

### Variant block (shared columns)

`.fmmr.snp.tsv.gz`, `.fmmr.cs.tsv.gz`, `.mvsusie.snp.tsv.gz` and `.mvsusie.cs.tsv.gz` end with this block, with suffixes `_x` / `_y` (exposure, outcome) in the FinemappingMR files and `_trait1` / `_trait2` in the mvSuSiE files.

| Column | Meaning |
|---|---|
| `REF`, `ALT` | Reference and effect allele; signed effects always follow ALT |
| `ALT_AF`, `MAF` | `ALT_AC / AN`, and `min(ALT_AF, 1 − ALT_AF)` |
| `ALT_AC`, `AN` | Sum of observed ALT allele counts or dosages, and number of observed allele copies before mean imputation (two per non-missing genotype) |
| `n_genotyped`, `n_fit` | Samples with an observed genotype (`AN / 2`), and samples in the fit |
| `marginal_beta_*`, `marginal_se_*`, `marginal_log10p_*` | Marginal effect per ALT allele, its SE and −log10 p of the selected marginal test, for each trait |
| `geno_sd` | SD (n − 1) of the covariate-adjusted ALT genotype on the fitted samples |

### `.assoc.tsv.gz`

One row per variant loaded in the region, as in `region-assoc`. A variant that is unusable after the covariate adjustment prints `nan` in its statistics.

| Column | Meaning |
|---|---|
| `CHROM`, `GENPOS` | Chromosome and position |
| `ID` | Variant ID `CHROM:POS:REF:ALT` |
| `ALLELE0`, `ALLELE1` | Reference and alternative (effect) allele |
| `A1FREQ` | ALT allele frequency (AC / AN) |
| `N`, `N_RR`, `N_RA`, `N_AA` | Number of genotype calls and counts of REF/REF, REF/ALT and ALT/ALT genotypes |
| `TEST` | Always `Linear` |
| `BETA.<trait>`, `SE.<trait>` | Marginal effect per ALT allele and its SE, for each trait ID |
| `TSTAT.<trait>` | Wald t-statistic (without `--score`) |
| `ZSTAT.<trait>` | Score z-statistic (with `--score`, in place of `TSTAT`) |
| `LOG10P.<trait>` | −log10 p of the selected test |

### `.susie.cs.tsv.gz`

One row per trait, reported credible set and member variant.

| Column | Meaning |
|---|---|
| `trait`, `variant` | Trait ID and variant ID |
| `pip` | Posterior inclusion probability of the variant over the active effects |
| `cs_id` | Rank of the set within the trait, in ascending `signal_id` |
| `alpha` | Probability that this variant carries the set's single effect |
| `region`, `n_region_vars` | Region and number of variants loaded in it |
| `cs_size`, `cs_lbf` | Number of variants in the set, and the natural-log Bayes factor of its single effect |
| `var_lbf` | Natural-log Bayes factor of this variant under that effect |
| `mu`, `mu2` | Posterior mean and second moment given the variant, per unit of the SuSiE design column |
| `af`, `n` | ALT allele frequency, and sample size of the marginal test |
| `beta`, `se`, `log10p` | Marginal statistics of the selected test, as in the association file |
| `signal_id` | Single effect behind the set (`idx1` / `idx2` in coloc, `lbf.L` column) |
| `post_beta`, `post_sd` | Posterior mean and SD given the variant, per ALT allele in adjusted trait units |
| `REF`, `ALT`, `MAF`, `ALT_AC`, `AN`, `n_genotyped`, `geno_sd` | As in the [variant block](#variant-block-shared-columns) |

### `.susie.effects.tsv.gz`

One row per trait and single effect, with or without a credible set; the fit-level values are repeated on each row.

| Column | Meaning |
|---|---|
| `trait`, `region` | Trait ID and region |
| `n`, `n_region_vars`, `n_usable` | Samples, variants loaded, usable variants |
| `signal_id` | Single effect, 1 to `--susie-L` |
| `status` | `reported`, `low_purity`, `duplicate` or `inactive` |
| `cs_id` | `cs_id` of its reported set, `NA` if none |
| `prior_variance`, `effect_lbf` | Estimated prior variance (on the scale of the SuSiE design) and natural-log Bayes factor of the effect |
| `lead_variant`, `lead_alpha` | Variant with the largest `alpha`, and that `alpha` (`NA` when inactive) |
| `candidate_set_size`, `coverage`, `min_abs_ld` | Size, coverage and purity of the candidate set before filtering |
| `duplicate_of` | `signal_id` of the earlier set with the same members |
| `niter`, `converged`, `elbo` | Sweeps, convergence flag and final ELBO of the trait's fit |
| `sigma2`, `var_y` | Residual variance, and sample variance (n − 1) of the adjusted trait |
| `residual_mode` | `estimate` or `total` |
| `n_active`, `n_cs` | Number of active effects and of reported sets of the trait |

### `.susie.lbf.tsv.gz`

With `--output-lbf`: one row per trait and loaded variant.

| Column | Meaning |
|---|---|
| `trait`, `variant`, `region`, `n_region_vars` | Keys and number of variants loaded |
| `af` | ALT allele frequency |
| `pip` | Posterior inclusion probability; `NA` for an unusable variant |
| `lbf.L<k>` | Natural-log Bayes factor of the variant under effect k; always `--susie-L` columns; `NA` for an effect not fitted (fewer variants than `--susie-L`) and for an unusable variant; 0 for an effect with prior variance 0 |

### `.coloc.tsv.gz`

One row per tested pair (see [coloc](#coloc)).

| Column | Meaning |
|---|---|
| `trait1`, `trait2`, `region` | Keys |
| `nsnps` | Usable variants used |
| `cs1`, `cs2` | `cs_id` of the trait-1 and trait-2 credible sets (`NA` for an ABF side) |
| `idx1`, `idx2` | Their `signal_id`, susieR's `cs_index` |
| `hit1`, `hit2` | Variant with the largest log Bayes factor on each side of the row |
| `cs1_size`, `cs2_size`, `n_shared` | Sizes of the two sets and number of variants in both |
| `PP.H0`, `PP.H1`, `PP.H2`, `PP.H3`, `PP.H4` | Posterior probabilities of the five hypotheses |
| `method` | `susie`, `mixed`, `abf` or `none` |
| `status` | `ok`, `susie_not_converged` or `no_credible_set` |
| `n_cs1`, `n_cs2` | Number of credible sets of each trait |
| `p1`, `p2`, `p12` | Priors used |
| `lsum.H1`, `lsum.H2`, `lsum.H3`, `lsum.H4` | Log sums of the Bayes factors before the priors |
| `prior_odds.H4_H3`, `prior_odds.H4_H1` | `p12 / ((nsnps − 1) p1 p2)` and `p12 / p1` |

### `.coloc.snp.tsv.gz`

One row per coloc row and usable variant. The file has no trait or region column: it joins to `.coloc.tsv.gz` of the same run on `method`, `cs1`, `cs2`, `idx1`, `idx2`.

| Column | Meaning |
|---|---|
| `variant` | Variant ID |
| `method`, `cs1`, `cs2`, `idx1`, `idx2` | The coloc row |
| `lbf1`, `lbf2` | The two log Bayes factors of the variant used by the row |
| `SNP.PP.H4` | Probability that this variant is the shared one, given H4 |

### `.mvsusie.signals.tsv.gz`

One row per candidate joint signal (1 to min(`--susie-L`, usable variants)), including inactive signals and those whose sets failed purity or duplicated another. For an inactive signal the columns from `p_null` on are `NA`.

| Column | Meaning |
|---|---|
| `trait1`, `trait2`, `region`, `signal_id` | Keys |
| `status` | `reported`, `low_purity`, `duplicate` or `inactive` |
| `n_fit`, `n_variants` | Samples and usable variants of the fit |
| `niter`, `converged`, `elbo` | Sweeps, convergence flag and final ELBO of the reported fit |
| `start` | `default` (null start) or `susie`: the start of the reported fit |
| `start_status` | `ok`, `default_only`, `no_susie_cs`, `susie_unavailable` or `susie_start_failed` |
| `elbo_default_start`, `elbo_susie_start` | Final ELBO of each start; `NA` when not run |
| `elbo_diff_starts` | `elbo_susie_start` − `elbo_default_start`; clearly positive: the data favour the separate signals of the SuSiE fits |
| `n_susie_cs_trait1`, `n_susie_cs_trait2` | Number of SuSiE credible sets of each trait (`NA` when the SuSiE fits were not available) |
| `residual_mode` | `estimate`, `total` or `fixed` |
| `residual_var_trait1`, `residual_var_trait2`, `residual_corr` | Residual covariance of the standardized traits after the last sweep |
| `prior_variance` | Fitted scale; times a matrix of the prior file it is the signal's prior covariance under that pattern |
| `component_lbf` | Natural-log Bayes factor of the signal |
| `in_pip` | 1 when the signal counts in the SNP-level PIPs |
| `p_null` | Posterior mass on an all-zero pattern (0 with the built-in priors) |
| `p_trait1_only`, `p_trait2_only`, `p_shared` | Posterior probability that the signal affects trait 1 only, trait 2 only, or both |
| `lfsr_trait1`, `lfsr_trait2` | Signal-level local false sign rate per trait |
| `lbf_trait1`, `lbf_trait2` | Log Bayes factor of each trait alone at the signal's locations (mvsusieR's `lbf_outcome`) |
| `lead_variant`, `lead_prob_given_active` | Variant with the largest location probability, and that probability |
| `candidate_set_size`, `coverage`, `min_abs_ld` | Size, coverage and purity of the candidate set before filtering |
| `duplicate_of` | `signal_id` of the earlier set with the same members |
| `susie_cs_trait1`, `susie_cs_trait2` | `cs_id` values of the SuSiE sets of that trait linked to the signal (sharing a variant with its credible set, or with its lead variant when it has none, or with lead variants at \|r\| ≥ `--susie-min-abs-corr`); `.` = none, `NA` = SuSiE fits not available |
| `susie_cs_disjoint` | 1 when both traits have linked SuSiE sets and no linked trait-1 set shares a variant with a linked trait-2 set |
| `p_pattern.<name>` | Posterior probability of each prior pattern, one column per pattern of the prior in use (for example `p_pattern.shared_r0.5` with `canonical`, `p_pattern.shared_ratio1e2` with `coloc`); 0 for a pattern of weight 0 |

### `.mvsusie.cs.tsv.gz`

One row per member of a reported joint credible set.

| Column | Meaning |
|---|---|
| `trait1`, `trait2`, `region`, `signal_id`, `variant` | Keys |
| `prob_given_active` | Posterior probability of the signal's location at this variant, given that the signal is active |
| `cs_size`, `coverage`, `min_abs_ld` | Size, coverage and purity of the set |
| `beta_trait1`, `sd_trait1`, `beta_trait2`, `sd_trait2` | Posterior mean and SD of the effect on each trait, given the location and activity, per ALT allele in adjusted trait units |
| `clfsr_trait1`, `clfsr_trait2` | Conditional local false sign rate: the probability that the trait's effect is zero or of the other sign, given that the signal is at this variant |
| `REF`, `ALT`, `ALT_AF`, `MAF`, `ALT_AC`, `AN`, `n_genotyped`, `n_fit`, `marginal_beta_trait1`, `marginal_se_trait1`, `marginal_log10p_trait1`, `marginal_beta_trait2`, `marginal_se_trait2`, `marginal_log10p_trait2`, `geno_sd` | [Variant block](#variant-block-shared-columns) |

### `.mvsusie.snp.tsv.gz`

One row per usable variant.

| Column | Meaning |
|---|---|
| `trait1`, `trait2`, `region`, `variant` | Keys |
| `pip_any` | Probability that at least one signal with `in_pip` = 1 sits at the variant |
| `pip_trait1`, `pip_trait2` | The same for signals affecting trait 1 (trait 2) |
| `pip_both_traits` | max(0, min(`pip_trait1`, `pip_trait2`, `pip_trait1` + `pip_trait2` − `pip_any`)) |
| `pip_any_all` | `pip_any` over every active signal |
| `lfsr_trait1`, `lfsr_trait2` | mvsusieR's per-variant local false sign rate, 1 − max over the `in_pip` signals of P(signal at this variant) × (1 − `clfsr`), floor 1e-20; near 1 for a variant no signal places with confidence |
| `mean_beta_trait1`, `mean_beta_trait2` | Posterior mean effect averaged over location and activity of the `in_pip` signals, per ALT allele in adjusted trait units |
| `cs_ids` | `signal_id` of every reported set containing the variant, `NA` if none |
| `REF`, `ALT`, `ALT_AF`, `MAF`, `ALT_AC`, `AN`, `n_genotyped`, `n_fit`, `marginal_beta_trait1`, `marginal_se_trait1`, `marginal_log10p_trait1`, `marginal_beta_trait2`, `marginal_se_trait2`, `marginal_log10p_trait2`, `geno_sd` | [Variant block](#variant-block-shared-columns) |

### `.mvsusie.lbf.tsv.gz`

With `--output-lbf`: one row per usable variant.

| Column | Meaning |
|---|---|
| `trait1`, `trait2`, `region`, `variant` | Keys |
| `pip_any` | As in the SNP file |
| `lbf.L<k>` | Natural-log Bayes factor of the variant under joint signal k; always `--susie-L` columns; 0 in every row for an inactive signal (one the fit removed); `NA` for a signal not fitted (fewer usable variants than `--susie-L`) |

### `.mvsusie.patterns.tsv.gz`

One row per candidate signal and prior pattern, signals in the order of the signals file and patterns in the order of the prior file (see [Pattern log Bayes factors](#pattern-log-bayes-factors)). Header-only when mvSuSiE is skipped or failed.

| Column | Meaning |
|---|---|
| `trait1`, `trait2`, `region`, `signal_id` | Keys, as in the signals file |
| `status`, `prior_variance`, `component_lbf` | As in the signals file |
| `pattern`, `prior_weight` | Pattern name and its weight in the fit |
| `pattern_lbf` | Natural-log Bayes factor of the signal under this pattern alone, without its weight |
| `p_pattern` | Posterior probability of the pattern (`p_pattern.<name>` of the signals file) |

### `.mvsusie.prior.tsv.gz`

One row per prior pattern; usable as `--mvsusie-prior` in another run with the same trait order. Written also when mvSuSiE is skipped. The file has no trait or region column.

| Column | Meaning |
|---|---|
| `name`, `weight` | Pattern name and fixed weight |
| `var_trait1`, `cov_12`, `var_trait2` | Covariance shape (standardized traits and genotypes) |

### `.fmmr.tsv.gz`

One row per fitted direction.

| Column | Meaning |
|---|---|
| `exposure`, `outcome`, `region` | Keys |
| `n`, `nsnps` | Samples and usable variants |
| `rho`, `overlap_score_correlation` | The overlap correlation, the same for both directions and written twice: `--fmmr-rho`, or without it the sample correlation of the adjusted traits. With `--fmmr-residual total` it is the noise correlation of the model; with `estimate` the noise covariance is re-estimated every sweep and `resid_corr` (last columns) is the correlation of the fitted model, which can differ from `rho` |
| `gamma` | Fitted slope (posterior mean), always written unless `failed` |
| `gamma_var` | Variance of the slope's mean-field factor; not a standard error; 1e6 with no exposure signal |
| `gamma_total_var`, `gamma_total_var_conservative` | One-step corrected variance, and its conservative version (expected conditional variance inflated by 1/(1 − rho²)) |
| `niter`, `converged`, `elbo_shifted` | Completed sweeps, convergence flag, final objective (the ELBO without an additive data-only term) |
| `n_active_b`, `n_active_a` | Components with prior variance above 1e-9, exposure (`_b`) and direct (`_a`) |
| `mr_slope`, `corrected_se`, `ci95_low`, `ci95_high` | Reported slope, its SE (see `se_type`) and `gamma ± 1.96 × corrected_se`; `NA` unless `converged` (or `starts_disagree` with `resolve`) |
| `fit_status` | `converged`, `max_iter`, `weak_exposure`, `no_exposure_signal`, `starts_disagree` or `failed` |
| `n_fitted_b`, `n_fitted_a` | Fitted components per family |
| `n_cs_b`, `n_cs_a` | Reported credible sets per family |
| `n_cs_variants_b`, `n_cs_variants_a` | Distinct variants across those sets |
| `exposure_local_var`, `outcome_mediated_var`, `outcome_direct_var`, `outcome_cross_term`, `outcome_local_var`, `direct_pathway_share`, `prob_direct_gt_mediated` | Variance decomposition (see [How much of the outcome signal goes through the exposure?](#how-much-of-the-outcome-signal-goes-through-the-exposure)); `NA` when `mr_slope` is `NA` |
| `exposure_local_var_ci95_low`, `exposure_local_var_ci95_high`, `outcome_mediated_var_ci95_low`, `outcome_mediated_var_ci95_high`, `outcome_direct_var_ci95_low`, `outcome_direct_var_ci95_high`, `outcome_cross_term_ci95_low`, `outcome_cross_term_ci95_high`, `outcome_local_var_ci95_low`, `outcome_local_var_ci95_high`, `direct_pathway_share_ci95_low`, `direct_pathway_share_ci95_high` | 2.5th and 97.5th percentiles of the draws |
| `start` | Start of the reported fit (`NA` for `failed`) |
| `niter_start`, `start_converged` | Sweeps and convergence of the exposure-only pass (0 and `NA` for `reference`) |
| `gamma_alt`, `elbo_alt`, `converged_alt` | Slope, objective and convergence of the other start of `both` (`NA` with one start) |
| `lead_variant_x`, `lead_z_x`, `lead_z_y` | Usable variant with the largest exposure \|z\|, and its exposure and outcome scores |
| `wald_ratio`, `wald_ratio_se` | `w = lead_z_y / lead_z_x`, and its delta-method SE `sqrt(1 − 2 rho w + w²) / |lead_z_x|` with `w` the Wald ratio and `rho` the column above; `NA` when `lead_z_x` is 0 |
| `max_abs_ld_direct_exposure_cs` | Largest \|r\| between a variant of a reported direct set and one of a reported exposure set (`NA` if either family has none) |
| `n_cs_variants_shared` | Variants in a reported set of both families |
| `flags` | Comma-separated, `NA` if none: `single_instrument` (`n_cs_b` ≤ 1), `direct_near_exposure` (`max_abs_ld_direct_exposure_cs` ≥ 0.9), `outcome_stronger`, `starts_disagree` |
| `se_type` | `standard` or `conservative`: the variance behind `corrected_se` |
| `residual_mode`, `resid_var_x`, `resid_var_y`, `resid_corr` | `total` or `estimate`, and the noise covariance on the scale of unit total trait variances (1, 1 and `rho` in `total` mode) |

### `.fmmr.components.tsv.gz`

One row per fitted component of each family and direction; no rows for a `failed` direction.

| Column | Meaning |
|---|---|
| `exposure`, `outcome`, `region` | Keys |
| `signal_type`, `signal_id` | `exposure_effect` or `direct_outcome_effect`, and the component number |
| `status` | `reported`, `low_purity`, `duplicate` or `inactive` |
| `duplicate_of` | Component with the same set members |
| `candidate_set_size`, `coverage`, `min_abs_ld` | Size, coverage (sum of member probabilities) and purity of the candidate set before filtering |
| `prior_variance`, `component_lbf` | Fitted prior variance and natural-log Bayes factor of the component |
| `lead_variant`, `lead_prob` | Variant with the highest assignment probability, and that probability |
| `lead_conditional_effect`, `lead_conditional_sd` | Posterior mean and SD of the effect given that the lead variant carries it |

### `.fmmr.cs.tsv.gz`

One row per variant in a reported credible set (a variant in two sets has two rows); no rows for a `failed` direction.

| Column | Meaning |
|---|---|
| `component`, `effect` | `b` (exposure) or `a` (direct), and the component number (original names of `signal_type`, `signal_id`) |
| `variant` | Variant ID |
| `alpha` | Same as `variant_prob_given_signal` |
| `cs_size`, `coverage`, `purity` | Size, coverage and purity of the set |
| `exposure`, `outcome`, `region` | Keys |
| `signal_type`, `signal_id` | Family and component number |
| `variant_prob_given_signal` | Probability that this variant carries the component's effect |
| `conditional_effect`, `conditional_sd` | Posterior mean and SD given that this variant carries the effect, in adjusted trait SDs per genotype SD |
| `REF`, `ALT`, `ALT_AF`, `MAF`, `ALT_AC`, `AN`, `n_genotyped`, `n_fit`, `marginal_beta_x`, `marginal_se_x`, `marginal_log10p_x`, `marginal_beta_y`, `marginal_se_y`, `marginal_log10p_y`, `geno_sd` | [Variant block](#variant-block-shared-columns) |

### `.fmmr.snp.tsv.gz`

One row per usable variant and direction, including variants outside every set; a `failed` direction has `NA` in the fitted columns.

| Column | Meaning |
|---|---|
| `variant` | Variant ID |
| `z_x`, `z_y` | Scores of the exposure and outcome used by the fit |
| `pip_b`, `pip_a`, `mean_b`, `mean_a` | Original names, with the same values, of `exposure_effect_pip`, `direct_outcome_effect_pip`, `exposure_effect` and `direct_outcome_effect` (in that order) |
| `exposure`, `outcome`, `region` | Keys |
| `exposure_effect`, `direct_outcome_effect` | Posterior mean effects summed over the components of each family, in adjusted trait SDs per genotype SD |
| `mediated_outcome_effect`, `total_outcome_effect` | `gamma × exposure_effect`, and that plus `direct_outcome_effect`; `NA` when `mr_slope` is `NA` |
| `exposure_effect_pip`, `direct_outcome_effect_pip` | Probability that the variant is in at least one active component of the family |
| `exposure_cs_ids`, `direct_outcome_cs_ids` | Components of every reported set of the family containing the variant, `NA` if none |
| `REF`, `ALT`, `ALT_AF`, `MAF`, `ALT_AC`, `AN`, `n_genotyped`, `n_fit`, `marginal_beta_x`, `marginal_se_x`, `marginal_log10p_x`, `marginal_beta_y`, `marginal_se_y`, `marginal_log10p_y`, `geno_sd` | [Variant block](#variant-block-shared-columns) |

### `.fmmr.lbf.tsv.gz`

With `--output-lbf`: one row per usable variant, direction and family.

| Column | Meaning |
|---|---|
| `exposure`, `outcome`, `region` | Keys |
| `signal_type`, `variant` | Family and variant |
| `pip` | Inclusion probability in that family |
| `lbf.L<k>` | Natural-log Bayes factor under component k; always max(`--fmmr-Lx`, `--fmmr-Ly`) columns; `NA` for a component the family did not fit, and in every column of a `failed` direction; 0 for prior variance 0 |

### `.locus.tsv`

One row per run (see [Locus file](#locus-file)). Status columns take `ok`, `skipped`, `failed` or `NA` (not requested).

| Column | Meaning |
|---|---|
| `schema` | `twotraits-locus-1`; changes with any change of the columns |
| `trait1`, `trait2`, `region` | Keys |
| `n`, `n_cov_df`, `n_variants`, `n_usable` | Samples, covariate degrees of freedom, variants loaded, usable variants |
| `trait_sd1`, `trait_sd2`, `trait_corr` | SD (n − 1) and correlation of the adjusted traits; `trait_corr` is FinemappingMR's default `rho` and the start of mvSuSiE's residual correlation |
| `lead_variant1`, `lead_log10p1`, `lead_pve1`, `lead_variant2`, `lead_log10p2`, `lead_pve2` | For each trait: the usable variant with the largest squared correlation with the adjusted trait (first on ties; FinemappingMR's `lead_variant_x`), its `LOG10P` in the association file, and that squared correlation |
| `lead_r2_12` | Squared correlation between the two lead variants (1 when they are the same) |
| `susie_status`, `susie_n_cs1`, `susie_n_cs2`, `susie_converged1`, `susie_converged2`, `susie_resid_var_ratio1`, `susie_resid_var_ratio2` | Status, credible sets and convergence of each SuSiE fit, and `sigma2 / var_y` (about 1 minus the variance explained; 1 with `--susie-residual total`); filled also when the fits ran only for the mvSuSiE start |
| `coloc_status`, `coloc_method`, `coloc_n_pairs` | Status; the kind of rows that give the locus answer (`susie`, else `mixed`, else `abf`; `none` when there is nothing to test); the number of rows of that kind |
| `coloc_max_pp_h4`, `coloc_pp_h3_at_max`, `coloc_cs1_at_max`, `coloc_cs2_at_max` | Largest `PP.H4` among those rows, with `PP.H3`, `cs1` and `cs2` of that row |
| `coloc_abf_pp_h4`, `coloc_abf_pp_h3` | `PP.H4` and `PP.H3` of the `abf` row when one was written |
| `mvsusie_status`, `mvsusie_n_cs`, `mvsusie_niter`, `mvsusie_converged` | Status, reported sets, sweeps and convergence of the reported joint fit |
| `mvsusie_start`, `mvsusie_start_status`, `mvsusie_elbo_diff_starts` | `start`, `start_status` and `elbo_diff_starts` of the signals file |
| `mvsusie_n_susie_cs_disjoint` | Reported joint sets with `susie_cs_disjoint` = 1 (`NA` without SuSiE fits) |
| `mvsusie_residual_mode`, `mvsusie_resid_var1`, `mvsusie_resid_var2`, `mvsusie_resid_corr` | Residual columns of the signals file |
| `mvsusie_max_p_shared`, `mvsusie_signal_at_max` | Largest `p_shared` over the reported sets, and its `signal_id` |
| `fmmr_rho`, `fmmr_residual_mode` | `rho` and `residual_mode` of `.fmmr.tsv.gz` |
| `fmmr_fwd_status`, `fmmr_fwd_fit_status`, `fmmr_fwd_gamma`, `fmmr_fwd_mr_slope`, `fmmr_fwd_corrected_se`, `fmmr_fwd_n_cs_b`, `fmmr_fwd_n_cs_a`, `fmmr_fwd_niter`, `fmmr_fwd_converged`, `fmmr_fwd_flags`, `fmmr_fwd_se_type`, `fmmr_fwd_resid_var_x`, `fmmr_fwd_resid_var_y`, `fmmr_fwd_resid_corr` | Forward direction (trait 1 → trait 2): unit status as in the status file, then the columns of that name in its `.fmmr.tsv.gz` row |
| `fmmr_rev_status`, `fmmr_rev_fit_status`, `fmmr_rev_gamma`, `fmmr_rev_mr_slope`, `fmmr_rev_corrected_se`, `fmmr_rev_n_cs_b`, `fmmr_rev_n_cs_a`, `fmmr_rev_niter`, `fmmr_rev_converged`, `fmmr_rev_flags`, `fmmr_rev_se_type`, `fmmr_rev_resid_var_x`, `fmmr_rev_resid_var_y`, `fmmr_rev_resid_corr` | The same for the reverse direction (trait 2 → trait 1) |
| `preset`, `preset_overrides`, `residual_variance` | `none`, `harmonised` or `harmonised+custom`; the preset options given with another value (`NA` if none); the value of `--residual-variance`; `NA` without a fine-mapping method |
| `settings_susie`, `settings_coloc`, `settings_mvsusie`, `settings_fmmr` | Effective settings of each requested method, as `settings` in the status file |

### `.status.tsv`

One row per requested unit (see [Batch runs](#batch-runs-files-status-and-exit-codes)).

| Column | Meaning |
|---|---|
| `schema`, `version`, `git` | `twotraits-status-1` (changes with any change of these columns), program version and commit |
| `region`, `trait1`, `trait2` | Keys |
| `method`, `unit` | `assoc` `.`; `susie` and the trait; `coloc` `pair`; `mvsusie` `joint`; `fmmr` and `exposure>outcome` |
| `status` | `ok`, `skipped` or `failed` |
| `reason` | `.` or a code (see [Batch runs](#batch-runs-files-status-and-exit-codes)) |
| `message` | One line of detail; for an `fmmr` unit that ran, its `fit_status` |
| `n`, `n_variants`, `n_usable` | Samples, variants loaded, usable variants |
| `niter`, `converged`, `n_cs` | Sweeps, convergence flag and reported sets of the fit (`fmmr`: exposure plus direct sets; `coloc`: rows tested); `NA` when not applicable |
| `seconds` | Wall time of the unit (`fmmr`: both directions together); leave it out when comparing files |
| `peak_gb_est` | The memory estimate of the log (`NA` when no fine-mapping method ran) |
| `settings` | Effective settings as `key=value;…`; for `fmmr`, `se` is `conservative` with `--fmmr-residual estimate` and the last key is `robust=yes|no`; for `mvsusie` the last key is `prior_weights=w1/w2/w12` (trait 1 only, trait 2 only, both) |

## Reproducing the checks

`tests/run_all.sh bin/qpgentools` runs every test against a binary (see `tests/README.md`); `--reference` adds the comparisons with the R packages. The tests relevant here:

* `tests/susie_coloc.R`: SuSiE and coloc outputs; with `--reference` against susieR (0.16 or later) and coloc.
* `tests/mvsusie.R` and `tests/mvsusie_scenarios.R`: the joint fit against a package-free R implementation (`tests/testlib/mvsusie_ref.R`) in every mode, fixed-seed scenarios (merged signals and the second start, shared control, secondary signal, prior units, null region), the point-null extension against direct integration, and the pattern file; with `--reference` against mvsusieR 0.0.3.0518 (commit `9f28916`), loosely against mvsusieR 0.3 or later.
* `tests/fmmr_overlap.R bin/qpgentools /path/to/finemappingMR`: scores, slope, ELBO and uncertainty against the R package run with the defaults (no option restating the package's settings), the reverse fit against a swapped-trait run, component and membership reports, LBFs, allele and sample counts, and the variance summaries against an independent posterior simulation.
* `tests/fmmr_start.R`: the null and pleiotropy fixtures quoted under [Limits and cautions](#limits-and-cautions), the starts, the defaults, `--fmmr-robust` against its five options, `starts_disagree` and `--fmmr-both-on-disagree`.
* `tests/fmmr_residual.R`: `--fmmr-residual estimate` against a package-free R implementation (`tests/testlib/fmmr_ref.R`).
* `tests/schema.R`, `tests/invariance.R`, `tests/isolation.R`, `tests/validation.py`, `tests/output_open.py`: golden headers, invariances (trait swap, units, standardization, preset), batch-run behaviour, option checks.
* `tests/docs_options.py`: this page's option table against `--help` and its column tables against the golden headers.
