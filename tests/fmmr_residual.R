# Rscript --vanilla tests/fmmr_residual.R bin/qpgentools
# FinemappingMR with an estimated residual covariance (--fmmr-residual estimate):
# package-free R reference (testlib/fmmr_ref.R), a secondary exposure signal behind a
# strong lead that the fixed unit variance hides, the forced conservative SE, the
# positive-definiteness guard and the option checks.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "testlib", "fixture.R"))
source(file.path(here, "testlib", "fmmr_ref.R"))
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
test_workdir("fmmr-residual-")

n <- 2000; p <- 80
fit <- function(name, tag, extra = character(), ok = TRUE, direction = "forward", pheno = paste0(name, ".pheno")) {
    prefix <- paste0(name, ".", tag)
    run_twotraits(exe, prefix, c("--pgen", paste0(name, ".bed"), "--psam", paste0(name, ".psam"),
                                 "--pivar", paste0(name, "_idx.gz"), "--pheno", pheno,
                                 "--region", "1:1-100000", "--trait1", "X", "--trait2", "Y", "--fmmr",
                                 "--fmmr-direction", direction, extra), ok = ok)
    if (!identical(ok, FALSE)) read_out(prefix, ".fmmr.tsv.gz")
}
# --fmmr-robust (two starts, slope criteria, automatic SE, exposure gate; the defaults
# are the R package's settings): the fixtures below were chosen with it, and the
# degenerate fit must not warn about the exposure-only pass of its two starts.
both <- "--fmmr-robust"
has_flag <- function(r, flag) flag %in% strsplit(as.character(r$flags), ",", fixed = TRUE)[[1]]
exposure_set <- function(prefix) {
    cs <- read_out(prefix, ".fmmr.cs.tsv.gz")
    unique(cs$variant[cs$signal_type == "exposure_effect"])
}

# Lead exposure variant 20 with PVE 0.5, secondary variant 60 with PVE about 0.0035,
# true slope 0.15. With unit residual variance the secondary signal has no credible
# set (seeds chosen so); with the estimated one (about 0.5) it has.
fixtures <- list()
for (seed in c(801, 805, 806)) {
    name <- paste0("S", seed)
    set.seed(seed)
    G <- sim_geno(n, p, ar = 0.9, maf = c(0.1, 0.5))
    sc <- function(j) as.numeric(scale(G[, j]))
    e1 <- rnorm(n)
    x <- sc(20) + sqrt(0.007 / 0.5) * sc(60) + e1
    y <- 0.15 * x + 0.3 * e1 + rnorm(n)
    iid <- write_plink1(G, prefix = name, pivar = paste0(name, "_idx"))
    write_table(data.frame(FID = 0, IID = iid, X = x, Y = y), paste0(name, ".pheno"))
    fixtures[[name]] <- list(G = G, x = x, y = y)
    tot <- fit(name, "total", both)
    est <- fit(name, "estimate", c(both, "--fmmr-residual", "estimate"))
    cat(sprintf("%s total: gamma %.4f se %.4f n_cs_b %d | estimate: gamma %.4f se %.4f n_cs_b %d, residual %.3f %.3f corr %.3f, %d sweeps\n",
                name, tot$gamma, tot$corrected_se, tot$n_cs_b, est$gamma, est$corrected_se, est$n_cs_b,
                est$resid_var_x, est$resid_var_y, est$resid_corr, est$niter))
    check(paste0(name, ".total"), tot$residual_mode == "total" && tot$resid_var_x == 1 && tot$resid_var_y == 1 &&
          tot$resid_corr == tot$rho && tot$n_cs_b == 1 && !("1:60:A:C" %in% exposure_set(paste0(name, ".total"))) &&
          has_flag(tot, "single_instrument") && tot$se_type == "standard" && tot$fit_status == "converged")
    check(paste0(name, ".estimate"), est$residual_mode == "estimate" && est$fit_status == "converged" &&
          est$n_cs_b == 2 && all(c("1:20:A:C", "1:60:A:C") %in% exposure_set(paste0(name, ".estimate"))) &&
          !has_flag(est, "single_instrument") && est$n_cs_a == 0 &&
          est$resid_var_x > 0.4 && est$resid_var_x < 0.6 && est$resid_var_y > 0.9 && est$resid_var_y <= 1 &&
          abs(est$gamma - tot$gamma) < 0.005 && is.finite(est$gamma_alt) && est$rho == tot$rho)
    # The conservative variance is always the headline one in this mode.
    check(paste0(name, ".conservative"), est$se_type == "conservative" &&
          abs(est$corrected_se - sqrt(est$gamma_total_var_conservative)) < 1e-9 &&
          abs(est$gamma_total_var_conservative * (1 - est$resid_corr^2) - est$gamma_total_var) <
              0.2 * est$gamma_total_var &&
          abs(est$ci95_high - est$gamma - 1.96 * est$corrected_se) < 1e-9)
}

# R reference: the ratio start and the ELBO rule, as fmr_estimate().
ref_args <- c("--fmmr-residual", "estimate", "--fmmr-start", "ratio", "--fmmr-gamma-tol", "0", "--fmmr-max-iter", "1000")
for (name in c("S801", "S805")) for (direction in c("forward", "reverse")) {
    f <- fixtures[[name]]
    xy <- if (direction == "forward") cbind(f$x, f$y) else cbind(f$y, f$x)
    Z <- sqrt(n) * cor(f$G, xy); R <- cor(f$G); r <- cor(xy)[1, 2]
    ref <- fmr_estimate(Z[, 1], Z[, 2], R, n, r)
    tag <- paste0("ref_", direction)
    got <- fit(name, tag, ref_args, direction = direction)
    snp <- read_out(paste0(name, ".", tag), ".fmmr.snp.tsv.gz")
    cat(sprintf("%s %s: gamma %.8f / %.8f, residual %.6f %.6f %.6f / %.6f %.6f %.6f, sweeps %d / %d\n", name, direction,
                got$gamma, ref$gamma, got$resid_var_x, got$resid_var_y, got$resid_corr,
                ref$resid_var_x, ref$resid_var_y, ref$resid_corr, got$niter, ref$niter))
    check(paste0(name, ".", tag), {
        stopifnot(got$niter == ref$niter, got$converged == ref$converged, got$niter_start == ref$start_sweeps)
        near(got$gamma, ref$gamma, 1e-6); near(got$gamma_var, ref$gamma_var, 1e-8)
        near(c(got$resid_var_x, got$resid_var_y, got$resid_corr), c(ref$resid_var_x, ref$resid_var_y, ref$resid_corr), 1e-6)
        near_rel(got$elbo_shifted, ref$elbo, 1e-4, 1e-9)
        near(snp$pip_b, ref$pip_b, 1e-5); near(snp$pip_a, ref$pip_a, 1e-5)
        # Reverse fit of a forward effect: the lead variant of Y is stronger for X.
        stopifnot(has_flag(got, "outcome_stronger") == (direction == "reverse"))
        min(diff(ref$trace)) > -1e-6
    })
}
# The ELBO of the binary does not decrease from sweep to sweep.
trace <- sapply(1:8, function(k) fit("S801", "trace", c(ref_args[1:6], "--fmmr-max-iter", k))$elbo_shifted)
check("elbo_monotone", all(is.finite(trace)) && min(diff(trace)) > -1e-6)

# Options: --fmmr-rho is not a start value here; a bad mode is an error; both stop
# before any output file is opened. An explicit standard SE is overridden with a warning.
fit("S801", "bad_rho", c("--fmmr-residual", "estimate", "--fmmr-rho", "0.2"), ok = FALSE)
fit("S801", "bad_mode", c("--fmmr-residual", "susie"), ok = FALSE)
check("option_errors", any(grepl("--fmmr-rho cannot be used with --fmmr-residual estimate", readLines("S801.bad_rho.log"))) &&
      any(grepl("--fmmr-residual must be estimate or total", readLines("S801.bad_mode.log"))) &&
      !length(list.files(pattern = "^S801\\.bad_.*gz$")))
std <- fit("S801", "std", c("--fmmr-residual", "estimate", "--fmmr-se", "standard"))
check("standard_overridden", std$se_type == "conservative" &&
      any(grepl("--fmmr-se standard is ignored", readLines("S801.std.log"))))

# Exposure equal to one variant up to noise of relative size 1e-5: the residual
# variance of the exposure collapses and the fit is reported as failed, not aborted:
# complete files, a status row with the reason and exit status 2.
f <- fixtures[["S801"]]
iid <- sprintf("S%04d", seq_len(n))
write_table(data.frame(FID = 0, IID = iid, X = as.numeric(scale(f$G[, 20])) + 1e-5 * f$x, Y = f$y), "degenerate.pheno")
deg <- fit("S801", "degenerate", c(both, "--fmmr-residual", "estimate", "--output-lbf"), pheno = "degenerate.pheno", ok = 2)
deg_status <- read_out("S801.degenerate", ".status.tsv")
check("failed_status", deg_status$status[deg_status$method == "fmmr"] == "failed" &&
      deg_status$reason[deg_status$method == "fmmr"] == "singular_residual_covariance" &&
      deg_status$status[deg_status$method == "assoc"] == "ok")
deg_tot <- fit("S801", "degenerate_total", both, pheno = "degenerate.pheno")
check("pd_guard", deg$fit_status == "failed" && is.na(deg$gamma) && is.na(deg$mr_slope) && is.na(deg$resid_var_x) &&
      deg$residual_mode == "estimate" && is.finite(deg$lead_z_x) && is.finite(deg$wald_ratio) &&
      any(grepl("residual covariance not positive definite", readLines("S801.degenerate.log"))) &&
      nrow(read_out("S801.degenerate", ".fmmr.snp.tsv.gz")) == p &&
      nrow(read_out("S801.degenerate", ".fmmr.cs.tsv.gz")) == 0 && deg_tot$fit_status != "failed")
# A failed fit: NA rows per variant in .snp and per variant and family in .lbf, no
# set or component rows, no reported start and no warning about the start pass.
deg_lbf <- read_out("S801.degenerate", ".fmmr.lbf.tsv.gz")
check("failed_files", nrow(deg_lbf) == 2 * p && all(table(deg_lbf$signal_type) == p) &&
      all(is.na(deg_lbf[, -(1:5)])) && length(unique(field_counts("S801.degenerate.fmmr.lbf.tsv.gz"))) == 1 &&
      nrow(read_out("S801.degenerate", ".fmmr.components.tsv.gz")) == 0 && is.na(deg$start) &&
      !any(grepl("exposure-only pass of the start did not converge", readLines("S801.degenerate.log"))))
# The locus file repeats the row of the failed direction: status failed, NA fit columns.
deg_locus <- read.delim("S801.degenerate.locus.tsv", check.names = FALSE, stringsAsFactors = FALSE)
check("failed_locus", {
    d <- if (deg$exposure[1] == "X") "fmmr_fwd_" else "fmmr_rev_"
    deg_locus[[paste0(d, "status")]] == "failed" && deg_locus[[paste0(d, "fit_status")]] == "failed" &&
        all(is.na(deg_locus[paste0(d, c("gamma", "mr_slope", "corrected_se", "n_cs_b", "n_cs_a", "niter", "converged", "resid_var_x"))])) &&
        deg_locus$fmmr_residual_mode == "estimate" && isTRUE(all.equal(deg_locus$fmmr_rho, deg$rho, tolerance = 1e-11))
})
finish_checks("fmmr_residual")
