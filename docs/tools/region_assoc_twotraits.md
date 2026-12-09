# Two-trait association and fine-mapping

`region-assoc-twotraits` tests both quantitative traits on the same participants. Add `--mvsusie` for joint fine-mapping, `--susie --coloc` for independent fine-mapping with pairwise colocalization, or `--fmmr` for a directional MR analysis. You can request these together.

## Joint fine-mapping with mvSuSiE

```bash
bin/qpgentools region-assoc-twotraits \
  --pgen-list genotypes.list --pheno phenotypes.tsv --cov covariates.tsv \
  --trait1 c1226 --trait2 c283 --region 13:27729870-28329870 \
  --mvsusie --output-lbf --out c1226_c283
```

mvSuSiE fits both adjusted traits together. One effect can be specific to either trait or shared. The default reproduces the covariance prior used in the authors' two-trait simulations. Each of seven patterns has fixed prior weight 1/7. Two allow an effect on a single trait. The other five allow both traits to be affected with equal prior marginal variance and genetic-effect correlation 0, 0.25, 0.5, 0.75 or 1. Patterns with correlation below 1 allow unequal realized effects and opposite signs. qpgen estimates one overall variance scale per signal by EM, with the reference likelihood check against zero. A zero scale switches the signal off. The default has no separate point-null weight. [Published methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12900646/) · [Reference prior constructor](https://github.com/stephenslab/mvsusieR/blob/9f28916/R/mash.R#L38-L74) · [Reference scale update](https://github.com/stephenslab/mvsusieR/blob/9f28916/R/single_effect_model.R#L37-L57)

The fit uses centered genotypes and adjusted traits scaled to unit sample SD on the complete cases. The residual covariance is the 2×2 covariance of the noise between the paired measurements on that scale; the prior matrices describe genetic effect sizes.

| Option | Default | Meaning |
|---|---|---|
| `--mvsusie-residual` | `estimate` | `estimate` starts from the adjusted traits' sample correlation matrix and replaces the residual covariance after every sweep by the expected residual cross-product divided by the sample size (as mvsusieR 0.3 with `estimate_residual_variance = TRUE`). `total` keeps the sample correlation matrix fixed, as the reference individual-data fit of commit `9f28916`; a large local effect then counts as noise, which hides secondary signals behind a strong one. ELBO values are not comparable between the two modes. |
| `--mvsusie-residual-var V1,V2` | none | Fixed residual variances of the two standardized traits, each in (0,1]. |
| `--mvsusie-residual-corr R` | none | Fixed residual correlation, strictly between −1 and 1. |
| `--mvsusie-pip-min-lbf` | 2 | SNP-level `pip_*` and `mean_beta_*` use the signals that have a credible set (`reported` or `duplicate`) or `component_lbf` at least this value. 0 uses every active signal. |
| `--mvsusie-prior` | `canonical` | `canonical`, `coloc`, or a pattern file (below). |
| `--mvsusie-start` | `both` | `default`: one fit from the null start. `susie`: one fit started from the credible sets of the two independent SuSiE fits. `both`: the two fits; the SuSiE start is reported when its ELBO is higher by more than `--susie-tol`. See "Second start" below. |

`--mvsusie-residual-var` or `--mvsusie-residual-corr` fix the residual covariance (`residual_mode` = `fixed`; the value not given is 1 for a variance and the sample correlation for the correlation). They are an error together with an explicit `--mvsusie-residual estimate`, and `--mvsusie-residual-var` also with `total`. The log states which mode is in effect. `--mvsusie-residual total --mvsusie-pip-min-lbf 0 --mvsusie-start default` reproduces the results of earlier versions and of mvsusieR `9f28916`. These options given without `--mvsusie` are ignored with a warning. [Reference residual covariance](https://github.com/stephenslab/mvsusieR/blob/9f28916/R/dense_data.R#L46-L82)

The default `--susie-L 10` is an upper bound on the number of joint effects. `--mvsusie-max-iter` defaults to 1000 and `--susie-tol` to 0.0001 (absolute change in the ELBO between sweeps; shared with the independent SuSiE fits). When the region has no more variants than samples and at most 10,000 variants, the fit runs on `X'X`, which is built once and shared with the other methods. `--susie-coverage` (0.95) and `--susie-min-abs-corr` (0.5) control which credible sets are reported. Neither trait needs a credible set from an independent fit.

### Second start

From the null start, two causal variants in LD, one per trait, are often fitted as one signal on both traits (`p_shared` near 1), a local optimum the sweeps do not leave. With `--mvsusie-start both` (the default) or `susie`, a second fit starts from the credible sets of the two independent SuSiE fits: one signal per set, where a trait-1 set and a trait-2 set that share a variant start as one signal on both traits (trait-1 sets in descending log BF, each taking the unmerged trait-2 set with the largest log BF among those sharing a variant with it); at most `--susie-L` signals, those with the largest log BF. The fit with the higher ELBO is reported. The SuSiE fits use the `--susie-*` settings (including `--susie-no-standardize`; the joint fit itself always uses standardized genotypes) and are also run without `--susie`; no SuSiE file is written in that case. Cost: the two SuSiE fits and one more joint fit.

If neither trait has a SuSiE credible set (`start_status` = `no_susie_cs`), the SuSiE fits cannot be used (`susie_unavailable`) or the fit from the SuSiE start fails numerically (`susie_start_failed`), the default start is reported with a note in the log. `start_status` is `ok` when the requested starts were run and `default_only` with `--mvsusie-start default`.

This is a partial fix. Each extra signal costs about log(number of variants) in the ELBO, so in large regions the merged solution can still win: in simulations with two distinct causal variants at r about 0.8 (z about 9 each) and 400 variants, a shared signal was still reported in 17% of regions with `--mvsusie-prior coloc` and in 43% with the canonical prior (100% from the default start alone); with the canonical prior expect the second start to remove roughly a quarter to a half of these calls, not most. Use the columns below to flag such loci: `susie_cs_disjoint` = 1 on a signal with high `p_shared` means the per-trait fits place the two traits' signals in sets that share no variant.

| Signals column | Meaning |
|---|---|
| `start` | `default` or `susie`: the start of the reported fit. |
| `start_status` | `ok`, `default_only`, `no_susie_cs`, `susie_unavailable` or `susie_start_failed` (above). |
| `elbo_default_start`, `elbo_susie_start` | Final ELBO of each fit; `NA` when it was not run. |
| `elbo_diff_starts` | `elbo_susie_start` − `elbo_default_start`. Clearly positive: the data favour the separate signals of the SuSiE fits over the solution of the default start. Near zero: both starts reach the same solution. |
| `n_susie_cs_trait1`, `n_susie_cs_trait2` | Number of SuSiE credible sets of each trait (`NA` when the SuSiE fits were not available, e.g. `--mvsusie-start default` without `--susie`). |
| `susie_cs_trait1`, `susie_cs_trait2` | `cs_id` values of the SuSiE credible sets of that trait linked to the joint signal: sharing a variant with its credible set (with its lead variant when the signal has no reported set), or with lead variants at \|r\| ≥ `--susie-min-abs-corr`. `.` = none, `NA` = SuSiE fits not available or inactive signal. |
| `susie_cs_disjoint` | 1 when both traits have linked SuSiE sets and no linked trait-1 set shares a variant with a linked trait-2 set; otherwise 0. |

### Reading the joint-fit outputs

| File suffix | What each row represents |
|---|---|
| `.mvsusie.signals.tsv.gz` | One candidate signal, including inactive signals and active signals whose sets failed purity or duplicated another set. `residual_mode` (`estimate`, `total` or `fixed`), `residual_var_trait1`, `residual_var_trait2` and `residual_corr` give the residual covariance of the standardized traits after the last sweep (the fixed values in the other modes). `prior_variance` is the fitted scale: times the matrices of the prior file it is the signal's prior covariance. `in_pip` is 1 when the signal counts in the SNP-level PIPs. `start` … `n_susie_cs_trait2` (after `elbo`) and `susie_cs_trait1`, `susie_cs_trait2`, `susie_cs_disjoint` (after `duplicate_of`) are described under "Second start". Check `converged`, `status`, and then `p_trait1_only`, `p_trait2_only` and `p_shared`. These probabilities describe which traits the selected SNP affects under the supplied prior. The individual `p_pattern.*` columns show how the probability is distributed among the covariance patterns. |
| `.mvsusie.cs.tsv.gz` | One member of one retained credible set. `prob_given_active` is the posterior probability of that SNP's location given an active signal. The two posterior effect means and SDs are conditional on that location and activity, in adjusted trait units per ALT allele. `clfsr_trait1/2` (after `sd_trait2`) is the conditional local false sign rate: the probability that the trait's effect is zero or of the other sign, given that the signal is at this SNP. |
| `.mvsusie.snp.tsv.gz` | One usable variant. `pip_any`, `pip_trait1`, `pip_trait2` and `pip_both_traits` combine evidence across the signals with `in_pip` = 1 (a credible set, or `component_lbf` ≥ `--mvsusie-pip-min-lbf`), which leaves out diffuse leftover signals that spread a probability near 1 thinly over the region. `pip_any_all` is `pip_any` over every active signal (the value earlier versions reported as `pip_any`). `lfsr_trait1/2` (after `pip_any_all`) is the per-variant local false sign rate of mvsusieR, 1 − max over those signals of P(signal at this SNP) × (1 − conditional lfsr), with a floor of 1e-20; it is near 1 for a variant that no signal places with confidence. `mean_beta_trait1/2` average over location and activity for the same signals as `pip_any`. `cs_ids` lists all retained sets containing the SNP. This and the CS table include AF, MAF, allele count, allele number, sample counts and both marginal associations. |
| `.mvsusie.prior.tsv.gz` | One row per covariance pattern with its fixed weight. Can be used as `--mvsusie-prior` in another run, using the same trait ordering. |
| `.mvsusie.lbf.tsv.gz` | With `--output-lbf`, one row per usable variant, `pip_any` as in the SNP table, and one log Bayes factor per joint effect. |

For an active signal, inspect `p_shared` alongside `lbf_trait1/2` and `lfsr_trait1/2`. `lbf_trait1/2` (which replace `single_trait_lbf_trait1/2` of earlier versions, in the same position but a different quantity) is the natural-log Bayes factor of that trait alone at the variants where the joint signal sits: the single-variant value from the trait's partial residuals (after the other joint signals) and its prior variance averaged over the patterns, weighted by the signal's location probabilities, with no penalty for the number of variants (mvsusieR's `lbf_outcome`). A negative value means that trait alone shows no evidence there. The signal-level local false sign rate averages the posterior probability of a zero or wrongly signed effect over candidate SNP locations. A working convention: the signal affects trait t when `lfsr_trait`t < 0.05 at a reported signal (the mvSuSiE paper used 0.01), and is shared when that holds for both. Both `lfsr` and `p_shared` depend on the prior, so state the prior with any threshold. A weakly informed signal can have a sharing probability near the canonical prior of 5/7. A high sharing probability alone does not establish that one trait mediates the effect on the other. For set filtering, `lead_variant`, `candidate_set_size`, `coverage`, `min_abs_ld` and `duplicate_of` apply to the candidate set before filtering.

The signal and SNP tables answer different questions. For example, a signal can have `p_shared` near one while two SNPs in perfect LD each have `pip_both_traits` near 0.5. The fit supports an effect on both traits and cannot resolve which SNP carries it. The SNP-level probability also includes the possibility that separate signals affect the two traits at the same SNP.

### Custom genetic-effect prior

`--mvsusie-prior coloc` selects a built-in prior whose class weights follow coloc's per-variant priors: with s = p1 + p2 + p12 from `--coloc-p1`, `--coloc-p2` and `--coloc-p12` (validated also without `--coloc`), `trait1_only` has weight p1/s, `trait2_only` p2/s, and nine shared patterns have weight p12/(9s) each (0.4878, 0.4878 and 9 × 0.00271 with the defaults, against 5/7 on sharing in the canonical prior). The shared patterns `shared_ratio1e-4` … `shared_ratio1e4` are uncorrelated, with the larger prior variance 1 and the ratio var_trait2 / var_trait1 from 1e-4 to 1e4, so that a shared call does not depend on the two traits having effects of similar size or on the sign coding of a trait. Only the odds of a shared against a single-trait effect are matched to coloc. `p_shared` remains conditional on the signal existing, unlike PP.H4, and the prior odds of two distinct variants against one shared variant are about 9.8 at any region size, against 0.002 × (number of variants − 1) in coloc with the default priors.

Pass `--mvsusie-prior FILE` to replace the entire canonical mixture. For example, this tab-separated file expects smaller effects in trait 2 for shared signals and gives more weight to opposite signs.

```text
name	weight	var_trait1	cov_12	var_trait2
trait1_only	0.30	1	0	0
trait2_only	0.30	0	0	1
shared_opposite	0.30	1	-0.15	0.04
shared_same_sign	0.10	1	0.15	0.04
```

The entries are covariance **shapes** in command-line trait order. The fit multiplies each shape by the signal's estimated variance scale. In the example, trait 2's prior SD for a shared effect is one-fifth of trait 1's, and the two shared genetic-effect correlations are −0.75 and +0.75. Supply positive-semidefinite matrices with nonnegative weights summing to one and positive weight on at least one nonzero shape. Only the relative sizes of the matrices matter: the fit divides all of them by the largest variance among the patterns with positive weight, so multiplying the file by a constant changes `prior_variance` by the inverse factor and nothing else. A file named `canonical` or `coloc` is given as `./canonical` or `./coloc`.

An optional all-zero matrix introduces an explicit point-null class. qpgen includes its weight in the joint SNP and pattern likelihood. For a signal with positive fitted scale, `p_null` is its posterior mass on that class and the four class probabilities sum to one. With the canonical prior `p_null` is zero for every active signal. An EM-pruned signal has `status=inactive` and `NA` pattern probabilities because all its covariance patterns have collapsed to zero.

### Reproducing the joint-fit checks

Run `Rscript --vanilla tests/mvsusie.R bin/qpgentools` from the repository root with `bgzip` and `tabix` on your path. Add `--reference` to compare the canonical and custom signed covariance fits against the authors' R implementation (mvsusieR 0.0.3.0518, commit `9f28916`). With mvsusieR 0.3 or later the comparison is loose (credible sets, signal LBF, and the estimated residual covariance within 0.01). Without `--reference` the test compares every mode, including the estimated residual covariance and the coloc prior, with the package-free R implementation in `tests/testlib/mvsusie_ref.R`; `tests/mvsusie_scenarios.R` holds fixed-seed scenarios (two causal variants in LD merged by the default start and separated by the SuSiE start, shared control, secondary signal behind a strong one, prior units, null region). The test checks qpgen's optional point-null extension separately against direct integration of the Gaussian likelihood. [Reference implementation](https://github.com/stephenslab/mvsusieR/tree/9f28916)

## Independent SuSiE and coloc

`--susie` fine-maps each trait separately on the shared samples and `--coloc` (which requires `--susie`) tests colocalization. The methods run in the order SuSiE, coloc, mvSuSiE, FinemappingMR. If the region has no variant, or none of the loaded variants is usable, every SuSiE and coloc file contains its header line only.

SuSiE is fitted on the adjusted trait after projecting out the covariates, also after LOCO subtraction or `--rint-after-adj`. Results do not depend on the units of the trait. Convergence is an absolute change in the ELBO below `--susie-tol` (default 0.0001), within `--susie-max-iter` sweeps (default 1000).

| Option | Default | Purpose |
|---|---:|---|
| `--susie-residual` | `estimate` | `estimate` updates the residual variance in every sweep. `total` fixes it at the sample variance of the adjusted trait (as `susie(estimate_residual_variance = FALSE)`), which puts SuSiE on the same noise level as methods that use the total trait variance. ELBO values are not comparable between the two modes. |
| `--coloc-p1`, `--coloc-p2`, `--coloc-p12` | 1e-4, 1e-4, 5e-6 | Per-variant priors, used as given on every row. Their sum must be below 1. |
| `--coloc-abf` | `fallback` | When to add single-signal rows: `fallback` (a trait has no credible set), `always`, or `never`. |
| `--coloc-abf-prior-sd` | 0.15 | Prior SD of the per-allele effect for the single-signal Bayes factor, in units of the adjusted trait SD (coloc's value for quantitative traits). |

| File suffix | What each row represents |
|---|---|
| `.susie.cs.tsv.gz` | One member of one reported credible set. |
| `.susie.effects.tsv.gz` | One single effect of one trait, with or without a credible set: `signal_id` (the `idx1` / `idx2` of the coloc file), `status` (`reported`, `low_purity`, `duplicate`, `inactive`), `cs_id`, `prior_variance` (on the scale of the SuSiE design), `effect_lbf`, the candidate set's `lead_variant`, `lead_alpha`, `candidate_set_size`, `coverage`, `min_abs_ld`, and `duplicate_of`. The fit-level values are repeated on each row: `niter`, `converged`, `elbo`, `sigma2`, `var_y` (sample variance of the adjusted trait), `residual_mode`, `n_active`, `n_cs`. The suffix is set by `--susie-effects-suffix`. |
| `.susie.lbf.tsv.gz` | With `--output-lbf`, one loaded variant of one trait. There are always `--susie-L` columns `lbf.L1`, … . A column is `NA` for an effect that was not fitted (fewer variants than `--susie-L`). A variant that is unusable in the design has `NA` in `pip` and in every `lbf` column. An effect with prior variance exactly 0 has log BF 0. Single-trait `region-assoc --output-lbf` writes the same columns. |
| `.coloc.tsv.gz` | One tested pair; see below. |
| `.coloc.snp.tsv.gz` | Long format: one row per coloc row and usable variant, with `variant`, `method`, `cs1`, `cs2`, `idx1`, `idx2`, the two log Bayes factors used (`lbf1`, `lbf2`) and `SNP.PP.H4`, the probability that the variant is the shared one given H4. |

### coloc rows

Every run with usable variants writes at least one coloc row. The `method` column says what was compared.

| `method` | Compared | Written when |
|---|---|---|
| `susie` | One credible set of each trait (`coloc.susie`): the log Bayes factors of the two single effects | Both traits have a credible set; one row per pair |
| `mixed` | A credible set of one trait against the single-signal Bayes factors of the other (`coloc.bf_bf`) | Exactly one trait has no credible set, unless `--coloc-abf never` |
| `abf` | The single-signal Bayes factors of both traits (`coloc.abf`) | `--coloc-abf always`, or `fallback` when a trait has no credible set |
| `none` | Nothing; the probabilities are `NA` | `--coloc-abf never` and a trait has no credible set |

For one answer per locus use the `susie` rows if there are any, otherwise the `mixed` rows, otherwise the `abf` row. `n_cs1` and `n_cs2` on every row give the number of credible sets per trait. In `mixed`, `abf` and `none` rows the credible-set fields that do not apply (`cs1`, `cs2`, `idx1`, `idx2`, set sizes, `n_shared`) are `NA`, so scripts that expect a pair of credible sets on every row must filter on `method == "susie"`. `status` is `ok`, `susie_not_converged` (a SuSiE fit used by the row did not converge) or `no_credible_set` (the `none` row).

The single-signal Bayes factor follows `coloc.abf` for a quantitative trait with known SD: `r = W² / (W² + se²)`, `lABF = (log(1 − r) + r z²) / 2`, with `W = 0.15 × sdY`. `beta` and `se` are the Wald statistics of the adjusted trait and `sdY` is its sample SD; `--score` changes the association file but not these rows. Unlike `coloc.abf`, the priors are never rescaled when `nsnps × p ≥ 1`, and `p12` is 5e-6 by default for every row (`coloc.abf`'s own default is 1e-5). The log prints a notice when the prior masses of H1 to H4 sum to more than 1 over the region (from 4071 variants at the defaults).

`lsum.H1` to `lsum.H4` are the log sums of the Bayes factors before any prior is applied, so the posterior probabilities can be recomputed for other priors:

```r
a <- c(0, log(p1) + lsum.H1, log(p2) + lsum.H2, log(p1) + log(p2) + lsum.H3, log(p12) + lsum.H4)
pp <- exp(a - max(a)) / sum(exp(a - max(a)))   # PP.H0 .. PP.H4
```

`p1`, `p2` and `p12` are the priors used. `prior_odds.H4_H3 = p12 / ((nsnps − 1) p1 p2)` and `prior_odds.H4_H1 = p12 / p1` are the prior odds they imply.

`Rscript --vanilla tests/susie_coloc.R bin/qpgentools` checks these outputs. With `--reference` it also compares them with susieR (0.16 or later) and the coloc package.

## FinemappingMR

Use `--fmmr` to fit both MR directions at a single locus for two quantitative traits measured in the same participants. The first fit uses `--trait1` as the exposure and `--trait2` as the outcome. The second fit swaps those roles and estimates a new slope. Select `--fmmr-direction forward` or `reverse` to run just one. Supply the genotypes, phenotype matrix, covariates and cis interval you would use for two-trait association. The native C++ implementation computes the inputs for the sample-overlap model directly from those individuals.

```bash
bin/qpgentools region-assoc-twotraits \
  --pgen-list genotypes.list --pheno phenotypes.tsv --cov covariates.tsv \
  --trait1 protein --trait2 outcome --region chr1:1000000-1200000 \
  --fmmr --output-lbf --out protein_outcome
```

The chromosome and column names must match your files. Use `--pgen`, `--psam` and `--pivar` for a single genotype file set. The default phenotype and covariate formats are REGENIE. The command accepts its usual sample matching, covariate, allele count/frequency, RINT and LOCO options. Add `--susie --coloc` to run independent SuSiE and coloc on the same samples alongside FMMR.

## Model and inputs

A SNP's standardized effect on the exposure is `b`. Its outcome effect is `gamma * b + a`, where `a` is its direct (horizontally pleiotropic) outcome effect. The exposure and direct effects each have a sum-of-single-effects prior. Each direction uses the same variants, samples, LD matrix and overlap correlation, including when neither trait has a univariate credible set. The two slopes describe separate models. Interpreting direction requires considering how well this locus instruments each exposure. A single exposure signal can give little information to distinguish mediation from a direct effect of the same variant.

* The command takes the intersection of participants with both phenotypes. It uses the same allele coding, covariate-adjusted genotype matrix and sample order throughout. Constant or unusable genotype columns are excluded.
* For each analyzed trait `t`, the signed score for variant `j` is `sqrt(n) * cor(G_j, t)`. This is the standardized individual-data cross-product from manuscript §8.2.3. The overlap likelihood uses these scores and one in-sample LD matrix. The marginal association file reports its separately selected Wald or score test. To reproduce the FMMR fit in R, take the scores from the FMMR SNP file.
* With full sample overlap, Brady's overlap factor `n_overlap / sqrt(n_x * n_y)` equals one. The default `rho` is the Pearson correlation of the analyzed traits. After LOCO subtraction or post-adjustment RINT, any remaining covariate component is projected out for FMMR. Supply `--fmmr-rho VALUE` to use an external estimate of the overlap-induced correlation, for example a cross-trait LD score intercept. Phenotypic correlation includes any local genetic covariance, which can matter at a large-effect locus. The overlap covariance requires `abs(rho) < 1`.
* Updates proceed in the order direct effects, exposure effects, MR slope. The prior variance for the slope is `1e6`, the initial single-effect variances are `0.2`, and each single-effect variance is estimated. `--fmmr-start` sets the starting point. `reference` starts the slope and all effect means at zero, as in Brady's example. `ratio` first fits the exposure effects alone and takes the slope from the model's own slope update with no direct effects. `zero` uses the same exposure effects with slope 0. The default, `both`, runs `ratio` and `zero` and keeps the fit with the higher ELBO; the summary row reports the other fit in `gamma_alt`, `elbo_alt` and `converged_alt`.
* `both` compares only these two starts, and both use the exposure effects of one exposure-only pass. The reported `elbo_shifted` is therefore not a global optimum. At a locus where that pass misses exposure signals (for example nearby signals with opposite signs), `--fmmr-start reference` can reach a higher objective with more exposure components. A weak fit can also end below the state with no exposure effect, whose `elbo_shifted` is 0; such rows usually have a largest exposure \|z\| below 6 and are then reported as `weak_exposure`. Objectives from different `--fmmr-start` runs on the same data and `rho` are comparable.
* When both starts converge and `gamma` and `gamma_alt` differ by more than `sqrt(gamma_total_var)`, the data support two explanations about equally, typically a slope with one set of direct effects against a slope near 0 with another (for example an outcome signal in LD with the exposure signal and no causal effect). The fit with the higher objective is then only one of two modes, often less than one ELBO unit ahead. Such a row gets `fit_status` `starts_disagree`: `mr_slope`, the SE, the interval and the variance decomposition are `NA`, the log carries a warning, and `gamma`, `gamma_alt`, `elbo_shifted` and `elbo_alt` keep both fits. `--fmmr-keep-disagree` restores the earlier behaviour (status `converged`, numbers reported, warning and flag only). The flag `starts_disagree` is written in both cases. The rule also fires often for the reverse fit of a real forward effect (slope about 0 against about `1/gamma_forward`), so the reverse row of a colocalising locus is frequently `NA` by default. It is also common for the forward fit of a real effect when an exposure variant has its own direct effect on the outcome: the fit with the higher objective then tends to put that direct effect into the slope, and `gamma_alt` can be the value nearer the truth.
* `--fmmr-se` selects the variance behind `corrected_se` and the interval. `auto` (default) uses the conservative variance when `abs(rho) >= 0.5` and the standard one below, so the SE steps up (by about 15% at 0.5) where `rho` crosses 0.5; `standard` and `conservative` fix the choice. `se_type` records which one was used. Both variances are always in `gamma_total_var` and `gamma_total_var_conservative`.
* `--fmmr-residual estimate` replaces the fixed noise covariance (unit variances, correlation `rho`) by a 2x2 residual covariance that is re-estimated after every sweep from the expected residuals of both traits, starting from unit variances and the sample correlation; the exposure-only pass of the start estimates the exposure's residual variance in the same way. The slope stays on the scale of the total trait SDs and changes little; the gain is in the exposure components: behind a lead variant that explains a large share of the exposure, a secondary signal is tested against the residual variance instead of the total variance, so `n_cs_b` is less often 1. In this mode `--fmmr-rho` is an error, the conservative variance (with the estimated residual correlation) is always the headline SE because the standard one under-covers, `resid_var_x`, `resid_var_y` and `resid_corr` report the estimate, and `elbo_shifted` is the full Gaussian objective, not comparable with the default mode. If the estimate leaves the positive-definite region (a variance below `1e-6` or a squared correlation within `1e-8` of 1) the fit ends with `fit_status` `failed`. This mode has no counterpart in the R package.
* A fit has converged when the ELBO changes by less than `--fmmr-tol`, the slope changes by at most `--fmmr-gamma-tol` posterior SDs in a sweep, and the extrapolated remaining change is at most 0.05 SD. `--fmmr-gamma-tol 0` uses the ELBO rule alone, as the R package. To reproduce the R package, use `--fmmr-start reference --fmmr-gamma-tol 0 --fmmr-min-exposure-z 0 --fmmr-se standard`.
* The fitting objective drops an additive data-only term from the ELBO. Successive differences are preserved and perfectly correlated SNPs can be retained without inverting LD. The current implementation holds dense region-wide genotype cross-product and LD matrices in memory.

The model, overlap derivation and one-step variance correction are in sections 5.2 and 8.3 of the manuscript. The R comparison uses the overlap function with the same scores, LD, correlation and initialization. [Reference implementation](https://github.com/balr411/finemappingMR/blob/6c8be9cb6facb1d8e548cb72c5da10215aee0e11/R/finemappingMR_sampleOverlap.R) · [Manuscript overlap simulations](https://github.com/balr411/FinemappingMR_manuscript/blob/823446ddb0dbf3de83762a51588f0e8ee4e6c4f9/scripts/02_01.sim_randomCausal_sampleOverlap.R)

## Reading a result

All FMMR tables identify the fit with `exposure`, `outcome` and `region`. In each row, `x` means its exposure and `y` means its outcome. The three original files retain their original columns in order, followed by additional columns. Scripts expecting one direction can select rows by exposure and outcome or use `--fmmr-direction forward`.

| Output suffix | What one row represents |
|---|---|
| `.fmmr.tsv.gz` | A directional fit. Reports the MR slope and its uncertainty, convergence, and how much local outcome genetic variance the fit attributes to mediated and direct effects. |
| `.fmmr.components.tsv.gz` | One fitted single-effect component, including each component whose credible set went unreported. No rows for a direction with `fit_status` `failed`. |
| `.fmmr.cs.tsv.gz` | One variant in one reported credible set. A variant that belongs to two sets has two rows, each with its own probability and effect size. No rows for a direction with `fit_status` `failed`. |
| `.fmmr.snp.tsv.gz` | One usable variant in one direction, including variants outside all reported sets. |
| `.fmmr.lbf.tsv.gz` | With `--output-lbf`, one variant in one direction and effect family. The columns `lbf.L1`, `lbf.L2`, … are natural-log Bayes factors for the variant under each fitted component. For a direction with `fit_status` `failed` the rows are written with `NA` in `pip` and the `lbf` columns, as in `.fmmr.snp.tsv.gz`. |

### Locus summary

| Columns | Interpretation |
|---|---|
| `n`, `nsnps` | Paired samples and usable variants in the fit. |
| `rho`, `overlap_score_correlation` | The same overlap parameter used with LD in the likelihood for both directions. |
| `gamma`, `mr_slope` | The same MR estimate, in adjusted outcome SDs per adjusted exposure SD. |
| `gamma_var`, `gamma_total_var`, `gamma_total_var_conservative` | Mean-field variance, one-step corrected variance, and conservative one-step corrected variance of the slope. The conservative correction inflates the expected conditional variance by `1/(1-rho^2)`. The reference implementation recommends this correction for `rho >= 0.5`. |
| `corrected_se`, `ci95_low`, `ci95_high`, `se_type` | Square root of `gamma_total_var` (`se_type` `standard`) or of `gamma_total_var_conservative` (`conservative`; see `--fmmr-se`), and the approximate normal 95% interval `gamma ± 1.96 * corrected_se`. |
| `niter`, `converged`, `fit_status`, `elbo_shifted` | Number of completed sweeps, convergence flag, status and final shifted fitting objective. `fit_status` is `converged`, `max_iter`, `weak_exposure` (the largest exposure \|z\| is below `--fmmr-min-exposure-z`), `no_exposure_signal` (no exposure effect was fitted; `gamma` is 0), `starts_disagree` (both starts converged at slopes more than `sqrt(gamma_total_var)` apart; not used with `--fmmr-keep-disagree`) or `failed` (the objective became non-finite, or the estimated residual covariance was not positive definite). The first that applies, in the order `failed`, `no_exposure_signal`, `max_iter`, `weak_exposure`, `starts_disagree`, `converged`. Unless it is `converged`, `mr_slope`, `corrected_se`, the interval and the variance-decomposition columns are `NA`; `gamma` and its variances keep their values. |
| `start`, `niter_start`, `start_converged`, `gamma_alt`, `elbo_alt`, `converged_alt` | The start that produced the reported fit (`NA` for `fit_status` `failed`), the sweeps and convergence of the exposure-only pass, and the slope, objective and convergence of the other start under `--fmmr-start both`. |
| `lead_variant_x`, `lead_z_x`, `lead_z_y` | The usable variant with the largest exposure \|z\|, and its exposure and outcome scores. |
| `wald_ratio`, `wald_ratio_se` | `lead_z_y / lead_z_x`, the single-variant ratio estimate on the same scale as `gamma`, and its delta-method SE `sqrt(1 - 2*rho*r + r^2) / abs(lead_z_x)`. `NA` when `lead_z_x` is 0. For comparison with `gamma` when there is one exposure set and no direct set; with several signals the two legitimately differ. |
| `max_abs_ld_direct_exposure_cs`, `n_cs_variants_shared` | Largest \|r\| between a variant of a reported direct-effect set and a variant of a reported exposure set (`NA` if either family has no reported set), and the number of variants that are in a reported set of both families. |
| `flags` | Comma-separated descriptive flags, `NA` if none: `single_instrument` (`n_cs_b` <= 1), `direct_near_exposure` (`max_abs_ld_direct_exposure_cs` >= 0.9; a direct effect on or next to an exposure variant, which is also how a slope absorbed by a proxy looks), `outcome_stronger` (\|`lead_z_y`\| > \|`lead_z_x`\|; typical of the reverse fit of a forward effect), `starts_disagree`. Only the last one changes `fit_status`. |
| `residual_mode`, `resid_var_x`, `resid_var_y`, `resid_corr` | `total` or `estimate` (`--fmmr-residual`) and the noise covariance of the fit on the scale of unit total trait variances: 1, 1 and `rho` in `total` mode, the final estimate otherwise. |
| `n_fitted_b/a`, `n_active_b/a`, `n_cs_b/a`, `n_cs_variants_b/a` | For each family, number of fitted components, number with prior variance above `1e-9`, number of reported credible sets, and number of **distinct variants** across those sets. The suffix `_b` refers to exposure effects and `_a` to direct outcome effects. |

For example, `n_fitted_b=10`, `n_active_b=10`, `n_cs_b=5`, `n_cs_variants_b=6` means the ten active exposure components yielded five reported sets containing six different variants. Look up the ten exposure rows in the component table for the disposition of each. With `n_active_b=0` the slope is prior-dominated. With `converged=0`, inspect a longer fit. Colocalization hypothesis probabilities come from the separate `--coloc` analysis.

### How much of the outcome signal goes through the exposure?

Read `outcome_mediated_var` and `outcome_direct_var` next to `mr_slope` in each directional summary. A slope measures the change in outcome per SD of exposure. The amount of outcome variance mediated at this locus also depends on how much exposure variance the locus explains.

The five variance columns below are on the scale of the standardized, adjusted phenotype. For example, `outcome_direct_var=0.02` means the direct genetic score from this locus has variance equal to 2% of the adjusted outcome's phenotypic variance. These are fitted local quantities. The comparison uses every fitted SNP effect, including effects whose credible sets were filtered.

| Column | Definition for one draw | Interpretation |
|---|---|---|
| `exposure_local_var` | B = bᵀRb | Local genetic variance of the exposure |
| `outcome_mediated_var` | M = γ²B | Outcome variance contributed by local SNP effects through the exposure |
| `outcome_direct_var` | D = aᵀRa | Outcome variance contributed by local SNP effects outside the exposure pathway |
| `outcome_cross_term` | C = 2γ bᵀRa | Twice the covariance of the mediated and direct genetic scores. Positive values indicate reinforcement and negative values indicate cancellation. |
| `outcome_local_var` | T = M + D + C | Total fitted local genetic variance of the outcome |
| `direct_pathway_share` | D / (D + M) | Relative size of the direct pathway before including covariance. The summary averages this ratio over draws where it is defined. If both pathways have zero variance throughout, the share and its interval are `NA`. |
| `prob_direct_gt_mediated` | P(D > M) | Approximate posterior probability that direct effects account for more variance than mediated effects. The comparison is strict, so if both are zero throughout the probability is zero. |

Here `R` is the in-sample LD matrix, `b` is the vector of exposure effects, and `a` is the vector of direct outcome effects. Both pathways can act at the same SNP or at different SNPs in LD. For example, a draw with M = 0.01, D = 0.04 and C = −0.02 gives total outcome variance of 0.03. In that draw, the direct share before covariance is 80%. Inspect the absolute variances and the signed cross term alongside the share.

The point estimates are approximate posterior means. Each variance and the direct share also have `_ci95_low` and `_ci95_high` columns giving the 2.5th and 97.5th percentiles of joint draws. The three outcome component means sum to `outcome_local_var` up to rounding. Each interval describes its own quantity. Broad intervals can reflect difficulty distinguishing mediation and direct effects at the locus.

qpgen derives these summaries using the ordinary one-step posterior approximation for the slope. For each pair of SNP-effect draws it uses the slope distribution conditional on those effects and the overlap-adjusted data. It integrates over slope uncertainty for the mediated and covariance means and samples a conditional slope for the intervals and direct share. This accounts for dependence between the slope and the drawn SNP effects. Estimates can therefore differ from multiplying `gamma²` by `exposure_local_var`. Increasing `--fmmr-samples` reduces Monte Carlo noise.

This R example selects the slope and outcome decomposition for both directions.

```r
locus <- read.delim("protein_outcome.fmmr.tsv.gz", check.names = FALSE)
names(locus)[1] <- "exposure"
locus[c("exposure", "outcome", "mr_slope", "outcome_mediated_var", "outcome_direct_var",
        "outcome_cross_term", "outcome_local_var", "direct_pathway_share", "prob_direct_gt_mediated")]
```

### Components and credible sets

`signal_type` is `exposure_effect` or `direct_outcome_effect`. `signal_id` is the original one-based component number within that family and fit. A direct outcome effect is the SNP effect on the outcome through pathways outside the modeled exposure. The same SNP can have an exposure effect and a direct outcome effect.

| Component status | Meaning |
|---|---|
| `reported` | The candidate set reached the requested coverage, passed the purity threshold and was retained. |
| `low_purity` | The candidate set's minimum absolute genotype correlation fell below `--susie-min-abs-corr`. |
| `duplicate` | The candidate set had exactly the same members as an earlier reported set in the family. `duplicate_of` identifies that component. Partly overlapping sets can both be retained. |
| `inactive` | Fitted prior variance at or below `1e-9`. Candidate set and lead-variant fields are `NA`. |

`candidate_set_size`, `coverage` (sum of member assignment probabilities) and `min_abs_ld` describe the candidate even if it was filtered. Purity uses the minimum absolute pairwise correlation, estimated on a sample of 100 variants for larger sets. Singletons have purity one. `prior_variance` and `component_lbf` give the fitted prior variance and natural-log Bayes factor for the whole component. `lead_variant` has the highest assignment probability (`lead_prob`).

In the CS table, `component` (`b` or `a`) and `effect` are the original names for family and component number. `variant_prob_given_signal` (legacy `alpha`) is the probability that this variant carries this component's effect. `conditional_effect` and `conditional_sd` give its signed posterior mean and posterior SD **conditional on this variant carrying the effect**. The units are adjusted trait SDs per SD of adjusted ALT genotype. The component table gives these quantities for the lead variant as `lead_conditional_effect` and `lead_conditional_sd`.

### Variant-level results

Both the SNP and CS tables report allele counts and marginal association statistics on the paired cohort.

| Columns | Interpretation |
|---|---|
| `REF`, `ALT`, `ALT_AC`, `AN` | Reference and effect allele, sum of observed ALT allele counts or dosages, and number of observed allele copies before mean imputation. The loader counts two copies per nonmissing genotype or dosage under diploid coding. |
| `ALT_AF`, `MAF` | `ALT_AC / AN` and `min(ALT_AF, 1 - ALT_AF)`. The signed effects always follow ALT, including when ALT is the major allele. |
| `n_genotyped`, `n_fit` | Participants with an observed genotype or dosage at this variant (`AN / 2`), and participants in the fit after imputing missing genotypes. |
| `marginal_beta_x/y`, `marginal_se_x/y`, `marginal_log10p_x/y` | Single-variant beta per ALT copy on the analyzed trait scale, its SE, and −log₁₀(p) from the command's selected marginal association test, for the exposure and outcome respectively. |

Use the SNP table to read posterior effects across components.

| Columns | Interpretation |
|---|---|
| `z_x`, `z_y` | Signed scores used by FMMR for the exposure and outcome. |
| `exposure_effect` (`mean_b`), `direct_outcome_effect` (`mean_a`) | Signed posterior mean SNP effects, averaged over assignment uncertainty and summed across fitted components in each family. Units are adjusted trait SDs per SD of adjusted ALT genotype. |
| `mediated_outcome_effect`, `total_outcome_effect` | `gamma * exposure_effect`, and that mediated estimate plus `direct_outcome_effect`. Both are in adjusted outcome SDs per SD of adjusted ALT genotype. Like `mr_slope`, both are `NA` unless `fit_status` is `converged`. |
| `exposure_effect_pip` (`pip_b`), `direct_outcome_effect_pip` (`pip_a`) | Posterior probability that this variant is included in at least one active component of that family. |
| `exposure_cs_ids`, `direct_outcome_cs_ids` | Comma-separated original component IDs of every reported set containing this variant in the indicated family. `NA` means no membership. |

In the optional LBF file, `pip` refers to the row's family. Each `lbf.Lk` uses the original component ID, including components with filtered credible sets. A zero prior variance gives a log BF of zero. When the two families fit different numbers of components, columns beyond a family's fitted count contain `NA`.

## Controls

| Option | Default | Purpose |
|---|---:|---|
| `--fmmr-direction` | `both` | Fit both directions, or use `forward` (trait 1 → trait 2) or `reverse` (trait 2 → trait 1). |
| `--output-lbf` | off | Write a wide per-variant LBF file for each requested fine-mapping method (FMMR, SuSiE, mvSuSiE). |
| `--fmmr-Lx`, `--fmmr-Ly` | 10 each | Maximum number of exposure and direct-outcome components, each capped at the number of usable variants. |
| `--fmmr-start` | `both` | Starting point: `both`, `ratio`, `zero` or `reference` (see Model and inputs). |
| `--fmmr-max-iter`, `--fmmr-tol` | 10000, 0.0001 | Maximum full sweeps and absolute ELBO change for convergence. `niter` counts completed sweeps. A notice is printed every 1000 sweeps. |
| `--fmmr-gamma-tol` | 0.001 | Largest slope change per sweep, in posterior SDs, at convergence. 0 uses the ELBO rule alone. |
| `--fmmr-min-exposure-z` | 6 | Below this largest exposure \|z\| the slope is reported as `NA` with `fit_status` `weak_exposure`. 0 disables the check. |
| `--fmmr-keep-disagree` | off | With `--fmmr-start both`, report the slope (status `converged`) also when the two starts converge more than `sqrt(gamma_total_var)` apart. Default: `fit_status` `starts_disagree` and `NA` in the reporting columns. |
| `--fmmr-se` | `auto` | Variance of `corrected_se` and the interval: `auto` (conservative when \|rho\| >= 0.5), `standard` or `conservative`. |
| `--fmmr-residual` | `total` | `total`: unit noise variances and correlation `rho` (the R package's model). `estimate`: residual covariance re-estimated every sweep; conservative SE; `--fmmr-rho` not allowed. |
| `--fmmr-samples`, `--fmmr-seed` | 1000, 1 | Number of posterior draws and RNG seed for slope uncertainty and the local variance decomposition. The fitted slope and PIPs are deterministic. |
| `--susie-coverage`, `--susie-min-abs-corr` | 0.95, 0.5 | Reporting thresholds for credible sets. They apply to FMMR even when it runs alone. |

If the locus has zero usable variants the requested FMMR files contain headers only. The FMMR SNP file retains all usable variants even when neither component produces a credible set.

## Reproducing the numerical check

From the repository root, run `Rscript --vanilla tests/fmmr_overlap.R bin/qpgentools /path/to/finemappingMR` with a checkout of the reference R package. This uses R, the reference package's `matrixStats` dependency, and the `bgzip` and `tabix` commands to generate and analyze a synthetic paired cohort. It checks the fitted scores, slope, ELBO and uncertainty against R, the reverse fit against a swapped-trait run, the component and membership reports, the LBFs and the observed allele/sample counts. It also compares the variance summaries and credible intervals with an independent posterior simulation and checks loci with zero or single-pathway signal. `tests/fmmr_start.R` covers the starts, the `starts_disagree` status and the descriptive columns; `tests/fmmr_residual.R` checks `--fmmr-residual estimate` against a package-free R implementation (`tests/testlib/fmmr_ref.R`).
