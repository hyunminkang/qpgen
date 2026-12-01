# Single-locus FinemappingMR with `region-assoc-twotraits`

Use `--fmmr` to estimate the effect of a quantitative exposure (`--trait1`) on a quantitative outcome (`--trait2`) measured in the same participants. Supply the genotypes, phenotype matrix, covariates and cis interval you would use for two-trait association. The native C++ implementation computes the inputs for the sample-overlap model directly from those individuals.

```bash
bin/qpgentools region-assoc-twotraits \
  --pgen-list genotypes.list --pheno phenotypes.tsv --cov covariates.tsv \
  --trait1 protein --trait2 outcome --region chr1:1000000-1200000 \
  --fmmr --out protein_outcome
```

The chromosome and column names must match your files. Use `--pgen`, `--psam` and `--pivar` for a single genotype file set. The default phenotype and covariate formats are REGENIE. The command accepts its usual sample matching, covariate, allele count/frequency, RINT and LOCO options. Add `--susie --coloc` to run independent SuSiE and coloc on the same samples alongside FMMR.

## Model and inputs

A SNP's standardized effect on the exposure is `b`. Its outcome effect is `gamma * b + a`, where `a` is its direct (horizontally pleiotropic) outcome effect. The exposure and direct effects each have a sum-of-single-effects prior. The fit uses every usable variant, including when neither trait has a univariate credible set. A single exposure signal can give little information to distinguish mediation from a direct effect of the same variant.

* The command takes the intersection of participants with both phenotypes. It uses the same allele coding, covariate-adjusted genotype matrix and sample order throughout. Constant or unusable genotype columns are excluded.
* For each analyzed trait `t`, the signed score for variant `j` is `sqrt(n) * cor(G_j, t)`. This is the standardized individual-data cross-product from manuscript §8.2.3. The overlap likelihood uses these scores and one in-sample LD matrix. The marginal association file reports its separately selected Wald or score test. To reproduce the FMMR fit in R, take the scores from the FMMR SNP file.
* With full sample overlap, Brady's overlap factor `n_overlap / sqrt(n_x * n_y)` equals one. The default `rho` is the Pearson correlation of the analyzed traits. After LOCO subtraction or post-adjustment RINT, any remaining covariate component is projected out for FMMR. Supply `--fmmr-rho VALUE` to use an external estimate of the overlap-induced correlation, for example a cross-trait LD score intercept. Phenotypic correlation includes any local genetic covariance, which can matter at a large-effect locus. The overlap covariance requires `abs(rho) < 1`.
* Updates proceed in the order direct effects, exposure effects, MR slope. The default start is zero for the slope and genetic effect means as in Brady's example. The prior variance for the slope is `1e6`, the initial single-effect variances are `0.2`, and each single-effect variance is estimated. The manuscript simulation scripts additionally initialize from exposure SuSiE and GSMR estimates, so their starting conditions differ.
* The fitting objective drops an additive data-only term from the ELBO. Successive differences are preserved and perfectly correlated SNPs can be retained without inverting LD. The current implementation holds dense region-wide genotype cross-product and LD matrices in memory.

The model, overlap derivation and one-step variance correction are in sections 5.2 and 8.3 of the manuscript. The R comparison uses the overlap function with the same scores, LD, correlation and initialization. [Reference implementation](https://github.com/balr411/finemappingMR/blob/6c8be9cb6facb1d8e548cb72c5da10215aee0e11/R/finemappingMR_sampleOverlap.R) · [Manuscript overlap simulations](https://github.com/balr411/FinemappingMR_manuscript/blob/823446ddb0dbf3de83762a51588f0e8ee4e6c4f9/scripts/02_01.sim_randomCausal_sampleOverlap.R)

## Reading a result

| Output suffix | Contents |
|---|---|
| `.fmmr.tsv.gz` | One row for the locus. Check `n`, `nsnps`, `rho`, `converged` and the active component counts before interpreting `gamma`. The slope is in adjusted outcome SDs per adjusted exposure SD. |
| `.fmmr.snp.tsv.gz` | One row per usable variant in genotype order. `z_x` and `z_y` are the fitted input scores. `pip_b` and `pip_a` are the probabilities of inclusion in the exposure and direct-outcome models. `mean_b` and `mean_a` are their posterior mean standardized effects. |
| `.fmmr.cs.tsv.gz` | One row per member of a credible set. `component` identifies `b` or `a`, `effect` indexes the single effect within that component, and `alpha` is that effect's variant probability. Coverage and minimum absolute LD are reported for each set. |

The `gamma_var` column is the mean-field variance. For uncertainty, use the **one-step corrected** `gamma_total_var`. The conservative version, `gamma_total_var_conservative`, uses the same posterior draws and inflates the expected conditional variance by `1/(1-rho^2)`. The R implementation recommends the conservative correction for `rho >= 0.5`. For an approximate normal 95% interval take `gamma ± 1.96 * sqrt(chosen total variance)`. With `converged=0`, inspect a longer run. With `n_active_b=0`, the slope is prior-dominated. Colocalization hypothesis probabilities come from the separate `--coloc` analysis.

## Controls

| Option | Default | Purpose |
|---|---:|---|
| `--fmmr-Lx`, `--fmmr-Ly` | 10 each | Maximum number of exposure and direct-outcome components, each capped at the number of usable variants. |
| `--fmmr-max-iter`, `--fmmr-tol` | 1000, 0.0001 | Maximum full sweeps and absolute ELBO change for convergence. `niter` counts completed sweeps. |
| `--fmmr-samples`, `--fmmr-seed` | 1000, 1 | Number of posterior draws and RNG seed for both corrected variances. The fitted slope and PIPs are deterministic. |
| `--susie-coverage`, `--susie-min-abs-corr` | 0.95, 0.5 | Reporting thresholds for credible sets. They apply to FMMR even when it runs alone. |

If the locus has zero usable variants the three FMMR files contain headers only. The FMMR SNP file retains all usable variants even when neither component produces a credible set.

## Reproducing the numerical check

From the repository root, run `Rscript --vanilla tests/fmmr_overlap.R bin/qpgentools /path/to/finemappingMR` with a checkout of the reference R package. This uses R, the reference package's `matrixStats` dependency, and the `bgzip` and `tabix` commands to generate and analyze a synthetic paired cohort. It checks the prepared scores and overlap correlation, the fitted slope, variance, ELBO and variant probabilities, and both Monte Carlo variance corrections.
