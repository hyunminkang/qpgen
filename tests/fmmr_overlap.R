# Rscript --vanilla tests/fmmr_overlap.R bin/qpgentools [path/to/balr411/finemappingMR] [--reference]
# End-to-end fixture with a complete-case intersection and a quantitative covariate.
# The reference checkout can also be given in QPGEN_FMMR_REF; --reference without
# one skips the test (exit 77).
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
a <- test_args()
exe <- a$exe
reference <- if (length(a$rest)) a$rest[1] else Sys.getenv("QPGEN_FMMR_REF")
reference <- if (nzchar(reference)) normalizePath(reference, mustWork = TRUE) else NULL
if (a$reference && is.null(reference)) skip_test("no finemappingMR checkout (argument or QPGEN_FMMR_REF)")
if (!is.null(reference)) need("matrixStats")
need_tool("bgzip", "tabix")
test_workdir("fmmr-test-")
set.seed(29011)
n <- 600
p <- 24
iid <- sprintf("S%04d", seq_len(n))
G <- matrix(rbinom(n*p, 2, 0.35), n, p)
G[, 2] <- ifelse(runif(n) < .85, G[, 1], G[, 2])
C <- rnorm(n)
b <- .45*scale(G[, 1]) - .36*scale(G[, 4]) + .30*scale(G[, 8])
noise <- rnorm(n)
x <- as.numeric(b + C + noise)
y <- as.numeric(.4*b + .35*scale(G[, 6]) - .9*C + .65*noise + .75*rnorm(n))
x[1:12] <- NA
y[13:20] <- NA
table_out <- write_table
table_out(data.frame(FID = 0, IID = iid, X = x, Y = y), "pheno")
table_out(data.frame(FID = 0, IID = iid, C = C), "cov")
# Extra variants exercise exact LD, projection and missing genotypes with a major ALT allele.
incomplete <- 2 - G[, 1]
incomplete[seq(2, n, by = 3)] <- NA
all_G <- cbind(G, G[, 1], rbinom(n, 2, .4), incomplete)
write_plink1(all_G, iid = iid)
# The defaults are the R package's settings (reference start, ELBO rule alone, 1000
# sweeps, standard SE, no exposure-strength gate), so the runs below, and the R
# comparison among them, give no FinemappingMR option for them. 'legacy_args' spells
# them out for the check that the defaults are these values. robust = TRUE adds
# --fmmr-robust (two starts, slope criteria, 10000 sweeps, automatic SE, gate at 6).
legacy_args <- c("--fmmr-start", "reference", "--fmmr-gamma-tol", "0", "--fmmr-max-iter", "1000",
                 "--fmmr-min-exposure-z", "0", "--fmmr-se", "standard")
robust_five <- c("--fmmr-start", "both", "--fmmr-gamma-tol", "1e-3", "--fmmr-max-iter", "10000",
                 "--fmmr-se", "auto", "--fmmr-min-exposure-z", "6")
run <- function(prefix, extra = character(), last = p, first = 1, ok = TRUE, covfile = "cov",
                pheno = "pheno", trait1 = "X", trait2 = "Y", pgen = "sim.bed", pivar = "idx.gz",
                robust = FALSE)
    run_twotraits(exe, prefix, c("--pgen", pgen, "--psam", "sim.psam",
                  "--pivar", pivar, "--pheno", pheno, "--cov", covfile,
                  "--region", sprintf("1:%d-%d", first, last), "--trait1", trait1, "--trait2", trait2,
                  "--fmmr", if (robust) "--fmmr-robust", extra), ok = ok)
read_table_out <- read_out
read_out <- function(prefix, which = "", exposure = "X") {
    rows <- read_table_out(prefix, paste0(".fmmr", which, ".tsv.gz"))
    if (!is.null(exposure)) rows <- rows[rows$exposure == exposure, , drop = FALSE]
    rownames(rows) <- NULL
    rows
}

run("base", c("--fmmr-samples", "15000", "--output-lbf"))
res <- read_out("base")
snps <- read_out("base", ".snp")
cs <- read_out("base", ".cs")
keep <- complete.cases(x, y)
residuals <- function(a) qr.resid(qr(cbind(1, C[keep])), as.matrix(a)[keep, , drop = FALSE])
g <- residuals(G)
xy <- residuals(cbind(x, y))
N <- sum(keep)
Z <- sqrt(N) * cor(g, xy)
rho <- cor(xy)[1, 2]
R <- cor(g)
stopifnot(identical(read_out("base", exposure = NULL)$exposure, c("X", "Y")),
          identical(read_out("base", exposure = NULL)$outcome, c("Y", "X")),
          res$n == N, res$nsnps == p, res$converged == 1, abs(res$rho-rho) < 1e-10,
          max(abs(Z-cbind(snps$z_x,snps$z_y))) < 1e-8,
          cs$variant[which.max(cs$alpha)] %in% snps[[1]],
          all(c("a","b") %in% cs[[1]]), res$gamma_total_var_conservative >= res$gamma_total_var)

# Reversing the command-line traits and fitting only forward must reproduce the
# second fit, including seed-dependent uncertainties and all memberships.
run("swapped", c("--fmmr-direction", "forward", "--fmmr-samples", "15000", "--output-lbf"),
    trait1 = "Y", trait2 = "X")
tables <- c("", ".components", ".snp", ".cs", ".lbf")
for (tab in tables) {
    actual <- read_out("swapped", tab, exposure = NULL)
    reverse <- read_out("base", tab, exposure = "Y")
    stopifnot(nrow(actual) == nrow(reverse),
              isTRUE(all.equal(actual, reverse, tolerance = 1e-6)))
}
run("reverse", c("--fmmr-direction", "reverse"))
stopifnot(identical(read_out("reverse", exposure = NULL)$exposure, "Y"),
          !file.exists("reverse.fmmr.lbf.tsv.gz"),
          abs(read_out("reverse", exposure = "Y")$gamma - read_out("base", exposure = "Y")$gamma) < 1e-9)

close_enough <- function(x, y, tol = 1e-8)
    isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol))

variance_terms <- c("exposure_local_var", "outcome_mediated_var", "outcome_direct_var",
                    "outcome_cross_term", "outcome_local_var")
variance_summaries <- c(variance_terms, "direct_pathway_share")
variance_cols <- c(variance_summaries, paste0(variance_summaries, "_ci95_low"),
                   paste0(variance_summaries, "_ci95_high"), "prob_direct_gt_mediated")

report_cols <- c("mr_slope", "corrected_se", "ci95_low", "ci95_high")

check_fit <- function(prefix, exposure, min_z = 0, se_type = "standard", resolve = FALSE) {
    locus <- read_out(prefix, exposure = exposure)
    variants <- read_out(prefix, ".snp", exposure)
    members <- read_out(prefix, ".cs", exposure)
    effects <- read_out(prefix, ".components", exposure)
    factors <- read_out(prefix, ".lbf", exposure)
    # fit_status: the first that applies. Slope, SE, interval and the variance
    # decomposition are NA unless it is 'converged', or 'starts_disagree' with
    # --fmmr-both-on-disagree resolve; the raw fit columns always hold numbers.
    exposure_v <- effects$prior_variance[effects$signal_type == "exposure_effect"]
    lead <- which.max(abs(variants$z_x))
    flags <- strsplit(as.character(locus$flags), ",", fixed = TRUE)[[1]]
    # Both starts converged, more than sqrt(gamma_total_var) apart.
    disagree <- locus$converged == 1 && isTRUE(locus$converged_alt == 1) &&
                abs(locus$gamma - locus$gamma_alt) > sqrt(locus$gamma_total_var)
    status <- if (all(exposure_v == 0)) "no_exposure_signal" else if (!locus$converged) "max_iter"
              else if (abs(variants$z_x[lead]) < min_z) "weak_exposure"
              else if (disagree) "starts_disagree" else "converged"
    reported <- status == "converged" || (resolve && status == "starts_disagree")
    conservative <- locus$se_type == "conservative"
    # Descriptive columns, recomputed from the SNP and credible-set tables and the LD of
    # the adjusted genotypes.
    in_b <- which(!is.na(variants$exposure_cs_ids)); in_a <- which(!is.na(variants$direct_outcome_cs_ids))
    max_ld <- if (length(in_b) && length(in_a)) max(abs(R[in_a, in_b])) else NA
    wald <- variants$z_y[lead] / variants$z_x[lead]
    expected_flags <- c(if (locus$n_cs_b <= 1) "single_instrument", if (isTRUE(max_ld >= 0.9)) "direct_near_exposure",
                        if (abs(variants$z_y[lead]) > abs(variants$z_x[lead])) "outcome_stronger",
                        if (disagree) "starts_disagree")
    stopifnot(locus$se_type == se_type, locus$residual_mode == "total", locus$resid_var_x == 1, locus$resid_var_y == 1,
              locus$resid_corr == locus$rho, locus$n_cs_variants_shared == length(intersect(in_a, in_b)),
              if (is.na(max_ld)) is.na(locus$max_abs_ld_direct_exposure_cs)
              else if (nrow(variants) == nrow(R)) abs(locus$max_abs_ld_direct_exposure_cs - max_ld) < 1e-8 else TRUE,
              close_enough(locus$wald_ratio, wald),
              close_enough(locus$wald_ratio_se, sqrt(1 - 2 * locus$rho * wald + wald^2) / abs(variants$z_x[lead])),
              identical(sort(flags[!is.na(flags)]), sort(as.character(expected_flags))))
    stopifnot(all(variance_cols %in% names(locus)), locus$fit_status == status,
              all(is.finite(unlist(locus[c("gamma", "gamma_var", "gamma_total_var",
                                           "gamma_total_var_conservative", "elbo_shifted")]))),
              locus$overlap_score_correlation == locus$rho,
              locus$lead_variant_x == variants$variant[lead], locus$lead_z_x == variants$z_x[lead],
              locus$lead_z_y == variants$z_y[lead])
    if (reported) {
        stopifnot(close_enough(locus$outcome_local_var,
                               locus$outcome_mediated_var + locus$outcome_direct_var + locus$outcome_cross_term),
                  all(unlist(locus[paste0(variance_summaries, "_ci95_low")]) <=
                      unlist(locus[paste0(variance_summaries, "_ci95_high")])),
                  locus$prob_direct_gt_mediated >= 0, locus$prob_direct_gt_mediated <= 1,
                  locus$direct_pathway_share_ci95_low >= 0, locus$direct_pathway_share_ci95_high <= 1,
                  locus$mr_slope == locus$gamma,
                  close_enough(locus$corrected_se, sqrt(if (conservative) locus$gamma_total_var_conservative
                                                        else locus$gamma_total_var)),
                  close_enough(locus$ci95_low, locus$gamma - 1.96 * locus$corrected_se),
                  close_enough(locus$ci95_high, locus$gamma + 1.96 * locus$corrected_se))
    } else stopifnot(all(is.na(locus[c(report_cols, variance_cols)])))
    stopifnot(close_enough(variants$exposure_effect, variants$mean_b),
              close_enough(variants$direct_outcome_effect, variants$mean_a),
              # the two effects that use the slope are NA unless the slope is reported
              if (reported)
                  close_enough(variants$mediated_outcome_effect, locus$gamma * variants$mean_b) &&
                  close_enough(variants$total_outcome_effect, variants$mean_a + locus$gamma * variants$mean_b)
              else all(is.na(variants$mediated_outcome_effect), is.na(variants$total_outcome_effect)),
              close_enough(variants$exposure_effect_pip, variants$pip_b),
              close_enough(variants$direct_outcome_effect_pip, variants$pip_a),
              all(members$effect == members$signal_id), all(members$alpha == members$variant_prob_given_signal))
    for (family in c("b", "a")) {
        type <- if (family == "b") "exposure_effect" else "direct_outcome_effect"
        labels <- if (family == "b") variants$exposure_cs_ids else variants$direct_outcome_cs_ids
        fits <- effects[effects$signal_type == type, ]
        cs_rows <- members[members$component == family, ]
        lbf <- factors[factors$signal_type == type, ]
        stopifnot(all(cs_rows$signal_type == type), identical(lbf$variant, variants$variant),
                  identical(fits$signal_id, seq_len(locus[[paste0("n_fitted_", family)]])),
                  sum(fits$status != "inactive") == locus[[paste0("n_active_", family)]],
                  sum(fits$status == "reported") == locus[[paste0("n_cs_", family)]],
                  length(unique(cs_rows$variant)) == locus[[paste0("n_cs_variants_", family)]])
        for (i in seq_len(nrow(variants))) {
            ids <- cs_rows$signal_id[cs_rows$variant == variants$variant[i]]
            if (length(ids)) stopifnot(as.character(labels[i]) == paste(sort(ids), collapse = ","))
            else stopifnot(is.na(labels[i]))
        }
        for (i in seq_len(nrow(fits))) {
            component <- fits[i, ]
            cs <- cs_rows[cs_rows$signal_id == component$signal_id, ]
            logbf <- lbf[[paste0("lbf.L", component$signal_id)]]
            if (component$status == "inactive") {
                stopifnot(component$prior_variance <= 1e-9, is.na(component$lead_variant), nrow(cs) == 0)
                if (component$prior_variance == 0) stopifnot(all(logbf == 0))
                next
            }
            # Under uniform variant priors, averaging SNP Bayes factors recovers
            # the component BF; normalizing them recovers assignment probabilities.
            peak <- max(logbf)
            weights <- exp(logbf - peak)
            prob <- weights / sum(weights)
            j <- match(component$lead_variant, lbf$variant)
            stopifnot(close_enough(component$component_lbf, peak + log(mean(weights))),
                      close_enough(component$lead_prob, max(prob)),
                      close_enough(component$lead_prob, prob[j]))
            if (component$status == "reported") {
                j <- match(cs$variant, lbf$variant)
                stopifnot(nrow(cs) == component$candidate_set_size,
                          close_enough(component$coverage, sum(cs$alpha)),
                          close_enough(prob[j], cs$alpha),
                          close_enough(cs$conditional_effect[1], component$lead_conditional_effect),
                          close_enough(cs$conditional_sd[1], component$lead_conditional_sd),
                          all(cs$conditional_sd > 0))
                # Normal prior/posterior density ratio at zero is the SNP BF.
                expected <- log(cs$conditional_sd / sqrt(component$prior_variance)) +
                            .5 * (cs$conditional_effect / cs$conditional_sd)^2
                stopifnot(close_enough(logbf[j], expected))
            } else stopifnot(nrow(cs) == 0)
        }
    }
}
for (exposure in c("X", "Y")) check_fit("base", exposure)

# Weakening X makes broad overlapping sets and identical candidate sets. Only
# reporting changes when the LD purity threshold is raised on the same fit.
table_out(data.frame(FID = 0, IID = iid, X = x-.7*as.numeric(b), Y = y), "weak")
weak_args <- c("--fmmr-direction", "forward", "--susie-coverage", ".9999", "--output-lbf")
run("permissive", c(weak_args, "--susie-min-abs-corr", "0"), pheno = "weak")
run("strict", c(weak_args, "--susie-min-abs-corr", ".5"), pheno = "weak")
check_fit("permissive", "X")
check_fit("strict", "X")
permissive <- read_out("permissive", ".components")
strict <- read_out("strict", ".components")
dup <- permissive[permissive$status == "duplicate", ]
reported <- permissive[permissive$status == "reported", ]
stopifnot(nrow(dup) > 0,
          all(paste(dup$signal_type, dup$duplicate_of) %in% paste(reported$signal_type, reported$signal_id)),
          any(grepl(",", read_out("permissive", ".snp")$direct_outcome_cs_ids)),
          any(strict$status == "low_purity"), all(strict$min_abs_ld[strict$status == "low_purity"] < .5),
          identical(read_out("permissive")[variance_cols], read_out("strict")[variance_cols]),
          identical(read_out("permissive", ".lbf"), read_out("strict", ".lbf")))

# Default options on the same data: the files of the R package's settings spelled out
# (reference start, ELBO rule alone, 1000 sweeps, standard SE, no gate), and no trace of
# a second start.
fmmr_lines <- function(prefix) lapply(paste0(prefix, ".fmmr", c("", ".snp", ".cs", ".components", ".lbf"), ".tsv.gz"),
                                      function(path) readLines(gzfile(path)))
settings_of <- function(prefix) read_table_out(prefix, ".locus.tsv")$settings_fmmr
run("default", "--output-lbf")
run("default_reference", c(legacy_args, "--output-lbf"))
for (exposure in c("X", "Y")) check_fit("default", exposure)
one_start <- read_out("default", exposure = NULL)
stopifnot(identical(fmmr_lines("default"), fmmr_lines("default_reference")), all(one_start$start == "reference"),
          grepl("max_iter=1000;tol=0.0001;gamma_tol=0;min_exposure_z=0;start=reference;both_on_disagree=NA;se=standard;", settings_of("default"), fixed = TRUE),
          grepl(";robust=no$", settings_of("default")), all(one_start$se_type == "standard"),
          all(one_start$niter_start == 0), all(is.na(one_start$start_converged)), all(is.na(one_start$gamma_alt)),
          all(is.na(one_start$elbo_alt)), !any(one_start$fit_status == "starts_disagree"),
          !any(grepl("starts_disagree", one_start$flags)),
          identical(read_table_out("default", ".locus.tsv")$settings_fmmr, read_table_out("default_reference", ".locus.tsv")$settings_fmmr),
          grepl("start=reference;both_on_disagree=NA;", read_table_out("default", ".locus.tsv")$settings_fmmr, fixed = TRUE))
# --fmmr-robust: the two starts, the slope criteria, the automatic SE and the gate. It
# is its five options, and an option given with it keeps its value.
run("both", "--output-lbf", robust = TRUE)
run("both_five", c(robust_five, "--output-lbf"))
run("robust_se", c("--fmmr-se", "standard", "--output-lbf"), robust = TRUE)
run("five_se", c(robust_five[1:6], "--fmmr-se", "standard", robust_five[9:10], "--output-lbf"))
stopifnot(identical(fmmr_lines("both"), fmmr_lines("both_five")), grepl(";robust=yes$", settings_of("both")),
          identical(sub("robust=yes$", "robust=no", settings_of("both")), settings_of("both_five")),
          grepl("max_iter=10000;tol=0.0001;gamma_tol=0.001;min_exposure_z=6;start=both;both_on_disagree=mask;se=auto;", settings_of("both"), fixed = TRUE),
          identical(fmmr_lines("robust_se"), fmmr_lines("five_se")), !identical(fmmr_lines("robust_se"), fmmr_lines("both")),
          grepl("start=both;both_on_disagree=mask;se=standard;", settings_of("robust_se"), fixed = TRUE),
          all(read_out("robust_se", exposure = NULL)$se_type == "standard"),
          any(grepl("--fmmr-robust sets --fmmr-start both, --fmmr-gamma-tol 1e-3, --fmmr-max-iter 10000, --fmmr-se auto, --fmmr-min-exposure-z 6",
                    readLines("both.log"), fixed = TRUE)),
          any(grepl("--fmmr-robust: given on the command line and kept: --fmmr-se", readLines("robust_se.log"), fixed = TRUE)))
# rho is 0.61 here, so the automatic rule takes the conservative variance.
stopifnot(abs(rho) >= 0.5)
for (exposure in c("X", "Y")) check_fit("both", exposure, min_z = 6, se_type = "conservative")
dflt <- read_out("both", exposure = NULL)
stopifnot(all(dflt$start %in% c("ratio", "zero")), all(dflt$start_converged == 1), all(dflt$niter_start >= 1),
          all(is.finite(dflt$gamma_alt)), all(is.finite(dflt$elbo_alt)), all(dflt$converged_alt %in% 0:1),
          all(dflt$elbo_shifted >= dflt$elbo_alt - 1e-6))
# Each start alone gives one of the two fits; 'both' keeps the higher ELBO (ratio on a tie).
starts <- c("ratio", "zero")
for (start in starts) run(paste0("start_", start), c("--fmmr-start", start, "--output-lbf"), robust = TRUE)
single <- lapply(setNames(starts, starts), function(start) read_out(paste0("start_", start), exposure = NULL))
for (i in 1:2) {
    used <- dflt$start[i]
    other <- setdiff(starts, used)
    stopifnot(single[[used]]$start[i] == used, is.na(single[[used]]$gamma_alt[i]),
              dflt$gamma[i] == single[[used]]$gamma[i], dflt$elbo_shifted[i] == single[[used]]$elbo_shifted[i],
              dflt$niter[i] == single[[used]]$niter[i], dflt$gamma_alt[i] == single[[other]]$gamma[i],
              dflt$elbo_alt[i] == single[[other]]$elbo_shifted[i],
              dflt$converged_alt[i] == single[[other]]$converged[i],
              if (used == "zero") dflt$elbo_shifted[i] > dflt$elbo_alt[i] + 1e-6 else TRUE)
}
cat(sprintf("two starts, exposure %s: start %s, gamma %.6f (other start %.6f), status %s, %d sweeps, flags %s\n",
            dflt$exposure, dflt$start, dflt$gamma, dflt$gamma_alt, dflt$fit_status, dflt$niter, dflt$flags), sep = "")

# Headline SE: the same fit with each --fmmr-se value differs only in se_type, SE and
# interval. The automatic rule switches on |rho| >= 0.5 (--fmmr-rho sets rho).
se_cols <- c("corrected_se", "ci95_low", "ci95_high", "se_type")
se_run <- function(prefix, extra) {
    run(prefix, c("--fmmr-direction", "forward", "--output-lbf", extra), robust = TRUE)
    read_out(prefix)
}
se_std <- se_run("se_standard", c("--fmmr-se", "standard"))
se_con <- se_run("se_conservative", c("--fmmr-se", "conservative"))
check_fit("se_standard", "X", min_z = 6)
check_fit("se_conservative", "X", min_z = 6, se_type = "conservative")
other <- setdiff(names(dflt), se_cols)
chr_flags <- function(d) { d$flags <- as.character(d$flags); d } # an all-NA column reads as logical
stopifnot(identical(chr_flags(se_con), chr_flags(read_out("both"))), identical(se_std[other], se_con[other]),
          se_std$fit_status == "converged", se_std$corrected_se < se_con$corrected_se,
          abs(se_con$gamma_total_var_conservative / se_con$gamma_total_var - 1) > 0.05)
for (case in list(list("0.49", "standard"), list("0.5", "conservative"), list("-0.3", "standard"),
                  list("-0.6", "conservative"))) {
    prefix <- paste0("se_auto_", case[[1]])
    stopifnot(se_run(prefix, c("--fmmr-rho", case[[1]]))$se_type == case[[2]],
              any(grepl("conservative variance", readLines(paste0(prefix, ".log")))) ==
                  (case[[2]] == "conservative" && read_out(prefix)$fit_status == "converged"))
}

# The reverse fit (exposure Y) of this forward effect: the two starts converge at
# different slopes: fit_status starts_disagree, and the slope is NA unless
# --fmmr-both-on-disagree resolve, which reports the fit with the higher ELBO.
# (--fmmr-robust leaves --fmmr-both-on-disagree at its default, mask.)
reverse_default <- dflt[dflt$exposure == "Y", ]
stopifnot(reverse_default$fit_status == "starts_disagree", grepl("starts_disagree", reverse_default$flags),
          dflt$fit_status[dflt$exposure == "X"] == "converged")
stopifnot(is.na(reverse_default$mr_slope), is.na(reverse_default$corrected_se))
run("resolve", c("--fmmr-both-on-disagree", "resolve", "--output-lbf"), robust = TRUE)
for (exposure in c("X", "Y")) check_fit("resolve", exposure, min_z = 6, se_type = "conservative", resolve = TRUE)
kept <- read_out("resolve", exposure = "Y")
stopifnot(kept$fit_status == "starts_disagree", kept$mr_slope == kept$gamma, kept$gamma == reverse_default$gamma,
          kept$elbo_shifted >= kept$elbo_alt, is.finite(kept$corrected_se), is.finite(kept$outcome_local_var),
          identical(kept$flags, reverse_default$flags),
          # the direction whose starts agree is the same with mask and resolve
          identical(chr_flags(read_out("resolve")), chr_flags(read_out("both"))),
          grepl("start=both;both_on_disagree=resolve;", read_table_out("resolve", ".locus.tsv")$settings_fmmr, fixed = TRUE),
          grepl("start=both;both_on_disagree=mask;", read_table_out("both", ".locus.tsv")$settings_fmmr, fixed = TRUE))
run("mask", c("--fmmr-both-on-disagree", "mask", "--output-lbf"), robust = TRUE)
stopifnot(identical(fmmr_lines("mask"), fmmr_lines("both")))

# Reference comparisons for convergence at a specific sweep and for the final fit.
run("sweep", c("--fmmr-max-iter", "3"))
early <- read_out("sweep")
# The R package's stopping rule (the default) on the two new starts, for the comparison below.
for (start in starts) run(paste0("elbo_rule_", start), c("--fmmr-start", start))

if (!is.null(reference)) {
    for (file in list.files(file.path(reference, "R"), "\\.R$", full.names = TRUE)) source(file)
    offset <- -sum(Z * solve(R, Z - rho * Z[,2:1])) / (2*(1-rho^2))
    # Upstream starts iter at 1 and stops just before max_iter.
    invisible(capture.output(ref3 <- finemappingMR_sampleOverlap(
        Z[,1], Z[,2], R, rho, N, N, num_samples = 2, max_iter = 4,
        conservative_total_variance = TRUE)))
    stopifnot(early$niter == 3, abs(early$elbo_shifted + offset - ref3$elbo[3]) < 1e-4)
    for (conservative in c(FALSE, TRUE)) {
        set.seed(272)
        invisible(capture.output(ref <- finemappingMR_sampleOverlap(
            Z[,1], Z[,2], R, rho, N, N, num_samples = 15000,
            conservative_total_variance = conservative)))
        pip <- function(probs, v) 1 - apply(1-probs[[1]][v[,1] > 1e-9,,drop=FALSE], 2, prod)
        var <- if (conservative) res$gamma_total_var_conservative else res$gamma_total_var
        stopifnot(abs(res$gamma-ref$res$gamma) < 1e-6,
                  abs(res$gamma_var-ref$res$gamma_var) < 1e-5,
                  abs(res$elbo_shifted + offset-tail(ref$elbo,1)) < 1e-4,
                  abs(var/ref$res$gamma_total_var - 1) < .05,
                  max(abs(snps$pip_b-pip(ref$alpha_b,ref$V_x))) < 1e-4,
                  max(abs(snps$pip_a-pip(ref$alpha_a,ref$V_y))) < 1e-4)
        for (family in c("a", "b")) {
            rows <- cs[cs$component == family, ]
            idx <- cbind(rows$effect, match(rows$variant, snps$variant))
            m <- ref[[paste0("mu_", family)]][[1]]
            m2 <- ref[[paste0("mu2_", family)]][[1]]
            stopifnot(max(abs(rows$conditional_effect - m[idx])) < 1e-4,
                      max(abs(rows$conditional_sd - sqrt(m2[idx] - m[idx]^2))) < 1e-4)
            # Exactly integrate each single effect's second moment. Distinct
            # components have independent assignments and enter through LD.
            prob <- ref[[paste0("alpha_", family)]][[1]]
            component_mean <- prob * m
            cross_ld <- component_mean %*% R %*% t(component_mean)
            expected <- sum(prob * m2) + 2*sum(cross_ld[upper.tri(cross_ld)])
            estimated <- if (family == "a") res$outcome_direct_var else res$exposure_local_var
            stopifnot(abs(estimated - expected) < .002)
        }
        cat(sprintf("R comparison: rho %.5f, gamma %.8f / %.8f, variance %.8f / %.8f\n",
                    rho, res$gamma, ref$res$gamma, var, ref$res$gamma_total_var))
    }

    local({
    # The ratio and zero starts through the package's own initial values. The
    # exposure-only pass is redone here: single-effect updates with score sqrt(N) z_x,
    # precision N and the binary's prior-variance search (golden section on log V).
    log_bf <- function(v, prec, s2) {
        cv <- v / (1 + v * prec)
        -0.5 * log1p(v * prec) + 0.5 * cv * max(s2) + log(mean(exp((s2 - max(s2)) * 0.5 * cv)))
    }
    estimate_prior <- function(s2, prec, old) {
        if (max(s2) <= prec) return(0)
        ratio <- 0.61803398874989485; lo <- -30; hi <- 0
        u <- hi - ratio * (hi - lo); w <- lo + ratio * (hi - lo)
        fu <- log_bf(exp(u), prec, s2); fw <- log_bf(exp(w), prec, s2)
        while (hi - lo > 1e-7) {
            if (fu > fw) { hi <- w; w <- u; fw <- fu; u <- hi - ratio * (hi - lo); fu <- log_bf(exp(u), prec, s2) }
            else { lo <- u; u <- w; fu <- fw; w <- lo + ratio * (hi - lo); fw <- log_bf(exp(w), prec, s2) }
        }
        v <- exp((lo + hi) / 2); best <- log_bf(v, prec, s2)
        if (log_bf(old, prec, s2) > best) { v <- old; best <- log_bf(old, prec, s2) }
        if (best > 0) v else 0
    }
    exposure_only <- function(zx, L = 10, tol = 1e-4, max_iter = 100) {
        score <- sqrt(N) * zx; prec <- N
        alpha <- mu <- mu2 <- matrix(0, L, p); V <- rep(.2, L); kl <- numeric(L)
        previous <- -Inf
        for (it in seq_len(max_iter)) {
            for (l in seq_len(L)) {
                s <- score - prec * drop(R %*% colSums(alpha[-l, , drop = FALSE] * mu[-l, , drop = FALSE]))
                V[l] <- estimate_prior(s^2, prec, V[l])
                if (V[l] == 0) { alpha[l, ] <- mu[l, ] <- mu2[l, ] <- 0; kl[l] <- 0; next }
                cv <- V[l] / (1 + prec * V[l])
                w <- exp((s^2 - max(s^2)) * 0.5 * cv); w <- w / sum(w)
                alpha[l, ] <- w; mu[l, ] <- cv * s; mu2[l, ] <- (cv * s)^2 + cv
                kl[l] <- 0.5 * (1 + log(cv / V[l]) - sum(w * mu2[l, ]) / V[l]) - sum(w[w > 0] * log(p * w[w > 0]))
            }
            m <- colSums(alpha * mu)
            bb <- drop(m %*% R %*% m) + sum(alpha * (mu2 - mu * t(R %*% t(alpha * mu))))
            elbo <- sum(m * score) - 0.5 * prec * bb + sum(kl)
            if (abs(elbo - previous) < tol) break
            previous <- elbo
        }
        list(V = V, mu = mu, mu2 = mu2, alpha = alpha, mean = m, bb = bb, sweeps = it)
    }
    for (i in 1:2) {
        zx <- Z[, i]; zy <- Z[, 3 - i]
        e <- exposure_only(zx)
        q <- N / (1 - rho^2)
        g_var <- 1 / (1e-6 + q * e$bb)
        g <- g_var * (sum(e$mean * sqrt(N) * (zy - rho * zx)) / (1 - rho^2) + q * rho * e$bb)
        init <- list(ratio = c(g, g^2 + g_var), zero = c(0, 0))
        for (start in starts) {
            # The package tests alpha against zero-variance effects as uniform, not zero.
            alpha <- e$alpha; alpha[e$V == 0, ] <- 1 / p
            invisible(capture.output(ref <- finemappingMR_sampleOverlap(
                zx, zy, R, rho, N, N, num_samples = 2,
                susie_init = list(list(V = e$V, mu = e$mu, mu2 = e$mu2, alpha = alpha)),
                mu_gamma_init = init[[start]][1], mu2_gamma_init = init[[start]][2])))
            prefix <- paste0("elbo_rule_", start)
            mine <- read_out(prefix, exposure = c("X", "Y")[i])
            mine_snps <- read_out(prefix, ".snp", c("X", "Y")[i])
            pip <- function(probs, v) 1 - apply(1 - probs[[1]][v[, 1] > 1e-9, , drop = FALSE], 2, prod)
            stopifnot(mine$niter_start == e$sweeps, mine$niter == length(ref$elbo),
                      abs(mine$gamma - ref$res$gamma) < 1e-6, abs(mine$gamma_var - ref$res$gamma_var) < 1e-7,
                      max(abs(mine_snps$pip_b - pip(ref$alpha_b, ref$V_x))) < 1e-4,
                      max(abs(mine_snps$pip_a - pip(ref$alpha_a, ref$V_y))) < 1e-4)
            cat(sprintf("R comparison, %s start, exposure %s: gamma %.8f / %.8f, %d sweeps\n",
                        start, c("X", "Y")[i], mine$gamma, ref$res$gamma, mine$niter))
        }
    }
    })
}

# The unit-diagonal LD likelihood stays defined for exact duplicate columns.
table_out(data.frame(FID=0, IID=iid, C=C, dosage=G[,2]), "cov2")
run("singular", c("--susie-no-standardize", "--fmmr-rho", "0"), last=p+2, covfile="cov2")
ss <- read_out("singular", ".snp")
rs <- read_out("singular")
stopifnot(nrow(ss) == p+1, abs(ss$pip_b[1]-ss$pip_b[p]) < 1e-9, rs$rho == 0,
          rs$gamma_total_var == rs$gamma_total_var_conservative)
sing_sets <- read_out("singular", ".cs")
sg <- qr.resid(qr(cbind(1, C[keep], G[keep,2])), all_G[keep,seq_len(p+2),drop=FALSE])
for (rows in split(sing_sets, interaction(sing_sets[[1]], sing_sets$effect, drop=TRUE))) {
    j <- as.integer(sub("1:([0-9]+):A:C", "\\1", rows$variant))
    stopifnot(abs(min(abs(cor(sg[,j,drop=FALSE]))) - rows$purity[1]) < 1e-8)
}

# Reversing the outcome sign also reverses rho and gamma; PIPs are invariant.
table_out(data.frame(FID=0, IID=iid, X=x, Y=-y), "flipped")
run("flip", pheno="flipped")
stopifnot(abs(read_out("flip")$gamma + res$gamma) < 1e-8,
          abs(read_out("flip")$rho + rho) < 1e-10,
          max(abs(read_out("flip", ".snp")$pip_b - snps$pip_b)) < 1e-7)

run("rint", c("--rint-after-adj", "--score", "--susie", "--coloc"))
transformed <- apply(xy, 2, function(v) qnorm((rank(v)-3/8)/(N+1/4)))
adj <- qr.resid(qr(cbind(1,C[keep])), transformed)
zs <- read_out("rint", ".snp")
stopifnot(abs(read_out("rint")$rho-cor(adj)[1,2]) < 1e-9,
          max(abs(sqrt(N)*cor(g,adj)-cbind(zs$z_x,zs$z_y))) < 1e-8)

# With no genetic association, the posterior for gamma returns to its prior.
null <- qr.resid(qr(cbind(1, C, G)), matrix(rnorm(n*2), n, 2))
table_out(data.frame(FID=0, IID=iid, X=null[,1], Y=null[,2]), "null")
run("uninformative", pheno="null")
run("uninformative_default", "--output-lbf", pheno="null")
run("uninformative_both", "--output-lbf", pheno="null", robust=TRUE)
for (prefix in c("uninformative", "uninformative_default", "uninformative_both")) {
    rn <- read_out(prefix)
    stopifnot(rn$n_active_b == 0, rn$gamma == 0, rn$gamma_var == 1e6,
              rn$gamma_total_var == 1e6, nrow(read_out(prefix, ".cs")) == 0,
              rn$fit_status == "no_exposure_signal", rn$converged == 1,
              all(is.na(rn[c(report_cols, variance_cols)])))
}
for (exposure in c("X", "Y")) check_fit("uninformative_default", exposure)
for (exposure in c("X", "Y")) check_fit("uninformative_both", exposure, min_z = 6)

# Orthogonal exposure noise and rho=0 isolate a purely direct outcome signal.
table_out(data.frame(FID=0, IID=iid, X=null[,1], Y=null[,2] + G[,1]), "direct_only")
run("direct_only", c("--fmmr-rho", "0"), pheno="direct_only")
direct_only <- read_out("direct_only")
stopifnot(direct_only$fit_status == "no_exposure_signal", direct_only$n_active_b == 0, direct_only$n_cs_a >= 1,
          direct_only$gamma == 0, direct_only$gamma_var == 1e6,
          all(is.na(direct_only[c(report_cols, variance_cols)])))
reverse_only <- read_out("direct_only", exposure="Y")
stopifnot(reverse_only$fit_status == "converged",
          reverse_only$outcome_direct_var == 0, reverse_only$exposure_local_var > 0,
          reverse_only$prob_direct_gt_mediated == 0, reverse_only$direct_pathway_share == 0)

# Outcome-only signal with correlated traits: z_x is 0 up to roundoff and rho is about
# 0.5. No start may fit an exposure effect (a start that updates the exposure before
# the direct effects does), and the slope keeps exactly its prior.
table_out(data.frame(FID=0, IID=iid, X=null[,1], Y=.6*null[,1] + null[,2] + G[,1]), "outcome_only")
for (start in c("both", "ratio", "zero", "reference")) {
    prefix <- paste0("outcome_only_", start)
    run(prefix, c("--fmmr-start", start, "--fmmr-direction", "forward", "--output-lbf"),
        pheno="outcome_only", robust=TRUE)
    oo <- read_out(prefix)
    stopifnot(abs(oo$rho) > .3, abs(oo$lead_z_x) < 1e-6, oo$fit_status == "no_exposure_signal",
              oo$n_active_b == 0, oo$n_cs_a >= 1, oo$gamma == 0, oo$gamma_var == 1e6, oo$converged == 1,
              all(is.na(oo[c(report_cols, variance_cols)])),
              oo$start == if (start == "both") "ratio" else start,
              all(read_out(prefix, ".snp")$pip_b == 0))
    if (start == "both") stopifnot(oo$gamma_alt == 0, oo$converged_alt == 1)
    else stopifnot(is.na(oo$gamma_alt), is.na(oo$elbo_alt), is.na(oo$converged_alt))
    check_fit(prefix, "X", min_z = 6)
}
run("empty", "--output-lbf", first=100, last=101)
for (tab in tables) stopifnot(nrow(read_out("empty", tab, NULL)) == 0)
run("singleton", c("--fmmr-max-iter", "1"), last=1)
single_row <- read_out("singleton")
stopifnot(nrow(read_out("singleton", ".snp")) == 1, single_row$converged == 0, single_row$fit_status == "max_iter",
          single_row$niter == 1, is.finite(single_row$gamma), is.finite(single_row$gamma_total_var),
          all(is.na(single_row[c(report_cols, variance_cols)])))

# Both the variant and CS tables carry the true allele denominator and sample
# counts on the analyzed individuals, before missing genotypes are imputed.
run("counts", first=p+3, last=p+3)
typed <- incomplete[keep]
N_geno <- sum(!is.na(typed))
ac <- sum(typed, na.rm = TRUE)
af <- ac / (2*N_geno)
typed[is.na(typed)] <- mean(typed, na.rm = TRUE)
stats <- function(trait) {
    cf <- summary(lm(trait[keep] ~ C[keep] + typed))$coefficients["typed", ]
    c(beta = unname(cf[1]), se = unname(cf[2]), log10p = -log10(unname(cf[4])))
}
truth <- list(X = stats(x), Y = stats(y))
for (tab in c(".snp", ".cs")) {
    data <- read_out("counts", tab, NULL)
    stopifnot(nrow(data) > 0, all(data$REF == "A"), all(data$ALT == "C"),
              all(data$n_genotyped == N_geno), all(data$n_fit == N), all(data$ALT_AC == ac),
              all(data$AN == 2*N_geno), af > .5,
              all(abs(data$ALT_AF - af) < 1e-9), all(abs(data$MAF - (1-af)) < 1e-9))
    for (i in seq_len(nrow(data))) {
        for (stat in c("beta", "se", "log10p")) {
            stopifnot(close_enough(data[[paste0("marginal_", stat, "_x")]][i], truth[[data$exposure[i]]][stat]),
                      close_enough(data[[paste0("marginal_", stat, "_y")]][i], truth[[data$outcome[i]]][stat]))
        }
    }
}
# Fixed-width PGEN mode 3 has packed hardcalls followed by uint16 dosages;
# when a dosage is absent the reader can still use the sample's hardcall.
ds <- .125 + .875 * G[,1]
ds[seq(1, n, 5)] <- NA
dosage16 <- ifelse(is.na(ds), 65535, ds * 16384)
hardcall <- rep(3L, n)
hardcall[31] <- 1L
ds[31] <- 1
packed <- as.raw(drop(c(1, 4, 16, 64) %*% matrix(hardcall, 4)))
writeBin(c(as.raw(c(108, 27, 3)), writeBin(as.integer(c(1, n)), raw(), size=4L, endian="little"),
           as.raw(0), packed, as.raw(rbind(dosage16 %% 256, dosage16 %/% 256))), "dose.pgen")
writeLines(readLines("idx", n=2), "dose.idx")
stopifnot(system2("bgzip", c("-c", "dose.idx"), stdout="dose.idx.gz") == 0,
          system2("tabix", c("-s", "1", "-b", "2", "-e", "2", "dose.idx.gz")) == 0)
run("dosage", last=1, pgen="dose.pgen", pivar="dose.idx.gz")
ds <- ds[keep]
typed_n <- sum(!is.na(ds))
d <- read_out("dosage", ".snp")
stopifnot(d$n_fit == N, d$n_genotyped == typed_n, d$AN == 2 * typed_n,
          close_enough(d$ALT_AC, sum(ds, na.rm=TRUE)), close_enough(d$ALT_AF, mean(ds, na.rm=TRUE)/2))
ds[is.na(ds)] <- mean(ds, na.rm=TRUE)
dosage_z <- sqrt(N) * cor(qr.resid(qr(cbind(1,C[keep])), ds), xy)
stopifnot(close_enough(c(d$z_x, d$z_y), dosage_z))

run("unequal", c("--output-lbf", "--fmmr-Lx", "2", "--fmmr-Ly", "5"))
unequal <- read_out("unequal", ".lbf")
stopifnot(all(is.na(unequal[unequal$signal_type == "exposure_effect", paste0("lbf.L", 3:5)])),
          all(is.finite(as.matrix(unequal[unequal$signal_type == "direct_outcome_effect", paste0("lbf.L",1:5)]))))
run("bad", c("--fmmr-rho", "1"), ok=FALSE)
run("bad_direction", c("--fmmr-direction", "invalid"), ok=FALSE)
# A bad value of an FMMR option stops the run before any output file is opened, and
# the message names the option.
for (bad in list(c("--fmmr-start", "susie"), c("--fmmr-both-on-disagree", "keep"), c("--fmmr-gamma-tol", "-1"), c("--fmmr-min-exposure-z", "-1"),
                 c("--fmmr-se", "robust"), c("--fmmr-residual", "susie"), c("--fmmr-rho", "''"))) {
    prefix <- paste0("bad", gsub("-", "_", bad[1]))
    run(prefix, bad, ok=FALSE)
    stopifnot(any(grepl(bad[1], readLines(paste0(prefix, ".log")), fixed = TRUE)),
              !length(list.files(pattern = paste0("^", prefix, "\\..*gz$"))))
}
# FMMR options without --fmmr are reported and ignored.
run_twotraits(exe, "no_fmmr", c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno",
                                "--cov", "cov", "--region", "1:1-5", "--trait1", "X", "--trait2", "Y",
                                "--fmmr-start", "ratio", "--fmmr-max-iter", "5", "--fmmr-both-on-disagree", "resolve",
                                "--fmmr-se", "standard", "--fmmr-residual", "estimate"))
stopifnot(any(grepl("--fmmr-start, --fmmr-max-iter, --fmmr-both-on-disagree, --fmmr-se, --fmmr-residual given without --fmmr", readLines("no_fmmr.log"), fixed = TRUE)),
          !file.exists("no_fmmr.fmmr.tsv.gz"))
table_out(data.frame(FID=0, IID=iid, X=x, Y=x), "duplicate")
# Collinear traits: FinemappingMR is skipped (exit status 0, header-only files and a
# status row with the reason), not aborted. tests/isolation.R has the full checks.
run("collinear", pheno="duplicate")
collinear_status <- read_table_out("collinear", ".status.tsv")
stopifnot(nrow(read_table_out("collinear", ".fmmr.tsv.gz")) == 0,
          collinear_status$status[collinear_status$method == "fmmr"] == "skipped",
          collinear_status$reason[collinear_status$method == "fmmr"] == "singular_trait_correlation")

# With one SNP its assignment is certain. Independently sample both Normal
# effect posteriors and the conditional outcome effect through the exposure.
# Negative rho in this fixture produces signed cancellation between pathways.
draw_count <- 15000
# The variance summaries are NA unless the fit converged, and at the optimum the direct
# effect is gone. A loose ELBO tolerance stops the fit after two sweeps as converged,
# with both families active.
run("variance_check", c("--fmmr-direction", "forward", "--fmmr-rho", "-0.3", "--fmmr-tol", "1e9",
                       "--fmmr-samples", draw_count), last=1)
locus <- read_out("variance_check")
stopifnot(locus$niter == 2, locus$fit_status == "converged")
members <- read_out("variance_check", ".cs")
stopifnot(identical(members$component, c("b", "a")), all(members$alpha == 1))
set.seed(3961)
ref_count <- 100000
exposure_draw <- rnorm(ref_count, members$conditional_effect[1], members$conditional_sd[1])
direct_draw <- rnorm(ref_count, members$conditional_effect[2], members$conditional_sd[2])
# For the mediated coefficient m = gamma*b, the conditional likelihood is
# Normal with this target and variance (1-rho^2)/N. Its prior variance is
# 1e6*b^2, since the prior on gamma has variance 1e6.
target <- (Z[1,2] - locus$rho * Z[1,1]) / sqrt(N) + locus$rho * exposure_draw - direct_draw
noise_var <- (1-locus$rho^2)/N
prior_var <- 1e6 * exposure_draw^2
weight <- prior_var / (prior_var + noise_var)
mediated_draw <- rnorm(ref_count, weight * target, sqrt(weight * noise_var))
draws <- list(exposure_local_var = exposure_draw^2, outcome_mediated_var = mediated_draw^2,
              outcome_direct_var = direct_draw^2, outcome_cross_term = 2*direct_draw*mediated_draw,
              outcome_local_var = (direct_draw + mediated_draw)^2,
              direct_pathway_share = direct_draw^2 / (direct_draw^2 + mediated_draw^2))
for (key in names(draws)) {
    v <- draws[[key]]
    # Independent Monte Carlo estimates should agree within sampling error.
    stopifnot(abs(locus[[key]] - mean(v)) < 6*sd(v)*sqrt(1/ref_count + 1/draw_count),
              abs(mean(v <= locus[[paste0(key, "_ci95_low")]]) - .025) < .009,
              abs(mean(v <= locus[[paste0(key, "_ci95_high")]]) - .975) < .009)
}
stopifnot(locus$outcome_cross_term < 0,
          abs(locus$prob_direct_gt_mediated - mean(direct_draw^2 > mediated_draw^2)) < .01)
cat("FinemappingMR checks passed\n")
