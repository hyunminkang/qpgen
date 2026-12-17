# Rscript --vanilla tests/invariance.R bin/qpgentools
# Invariances of region-assoc-twotraits that need no reference package:
#   swap     : exchanging --trait1 and --trait2 exchanges the roles in every method
#   standard : --susie-no-standardize does not change mvSuSiE (which then works from
#              the unstandardized design with its column SDs) or FinemappingMR
#   units    : multiplying the traits by 1000 and 0.001 changes only the effect units
#   preset   : --compare-preset harmonised equals its options written out, explicit
#              options win; --residual-variance equals the three per-method options
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "testlib", "fixture.R"))
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
test_workdir("invariance-")

set.seed(6301)
n <- 1500; p <- 100
G <- sim_geno(n, p, ar = 0.9, maf = c(0.1, 0.5))
sc <- function(j) as.numeric(scale(G[, j]))
e <- rnorm(n)
x <- 0.5 * sc(30) + 0.25 * sc(80) + e
y <- 0.3 * x + 0.3 * sc(55) + 0.4 * e + rnorm(n)
c1 <- rnorm(n)
iid <- write_plink1(G)
write_table(data.frame(FID = 0, IID = iid, X = x + 0.2 * c1, Y = y - 0.1 * c1, XK = 1000 * (x + 0.2 * c1), YM = 0.001 * (y - 0.1 * c1)), "pheno")
write_table(data.frame(FID = 0, IID = iid, C1 = c1), "cov")
# p > n: mvSuSiE runs without X'X
dir.create("wide")
set.seed(6302)
nw <- 90; pw <- 150
Gw <- sim_geno(nw, pw, ar = 0.8, maf = c(0.2, 0.5))
xw <- as.numeric(scale(Gw[, 40])) + rnorm(nw); yw <- 0.8 * as.numeric(scale(Gw[, 40])) + 0.7 * as.numeric(scale(Gw[, 110])) + rnorm(nw)
iw <- write_plink1(Gw, dir = "wide")
write_table(data.frame(FID = 0, IID = iw, X = xw, Y = yw), "wide/pheno")

all_methods <- c("--susie", "--coloc", "--mvsusie", "--fmmr", "--output-lbf")
run <- function(prefix, extra = all_methods, traits = c("X", "Y"), dir = ".", cov = TRUE, ok = TRUE)
    run_twotraits(exe, prefix, c("--pgen", file.path(dir, "sim.bed"), "--psam", file.path(dir, "sim.psam"), "--pivar", file.path(dir, "idx.gz"),
                                 "--pheno", file.path(dir, "pheno"), if (cov) c("--cov", "cov"), "--region", "1:1-200",
                                 "--trait1", traits[1], "--trait2", traits[2], extra), ok = ok)
gz <- function(prefix, suffix) readLines(gzfile(paste0(prefix, suffix)))
log_has <- function(prefix, text) any(grepl(text, readLines(paste0(prefix, ".log")), fixed = TRUE))
suffixes <- c(".assoc.tsv.gz", ".susie.cs.tsv.gz", ".susie.effects.tsv.gz", ".susie.lbf.tsv.gz", ".coloc.tsv.gz", ".coloc.snp.tsv.gz",
              paste0(".mvsusie.", c("signals", "cs", "snp", "lbf", "prior"), ".tsv.gz"),
              paste0(".fmmr", c("", ".snp", ".cs", ".components", ".lbf"), ".tsv.gz"))
same_files <- function(p1, p2, which = suffixes) {
    for (s in which) if (!identical(gz(p1, s), gz(p2, s))) stop(sprintf("%s%s differs from %s%s", p1, s, p2, s))
    TRUE
}
locus <- function(prefix) {
    r <- read.delim(paste0(prefix, ".locus.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    names(r)[1] <- sub("^#", "", names(r)[1])
    r
}
# Largest |a - b| / max(1, |a|, |b|) over the numeric columns of two tables with the
# same rows; text columns must be identical. rename: names of b's columns in a.
worst <- 0
table_diff <- function(ta, tb, rename = NULL, skip = character(), scale = NULL) {
    if (!is.null(rename)) names(tb) <- ifelse(names(tb) %in% names(rename), rename[names(tb)], names(tb))
    stopifnot(nrow(ta) == nrow(tb), setequal(names(ta), names(tb)))
    d <- 0
    for (col in setdiff(names(ta), skip)) {
        u <- ta[[col]]; v <- tb[[col]]
        if (is.numeric(u) && is.numeric(v)) {
            if (!is.null(scale) && col %in% names(scale)) v <- v * scale[[col]]
            if (!identical(is.na(u), is.na(v))) stop(sprintf("column %s: NA in different rows", col))
            ok <- !is.na(u)
            if (any(ok)) {
                dc <- max(abs(u[ok] - v[ok]) / pmax(1, abs(u[ok]), abs(v[ok])))
                if (nzchar(Sys.getenv("QPGEN_TEST_VERBOSE")) && dc > 1e-9) cat(sprintf("  column %s: %.3g\n", col, dc))
                d <- max(d, dc)
            }
        } else if (!identical(as.character(u), as.character(v))) stop(sprintf("column %s differs", col))
    }
    d
}
within <- function(d, tol, what) {
    cat(sprintf("%s: largest relative difference %.3g (limit %g)\n", what, d, tol))
    assign("worst", max(worst, d), envir = globalenv())
    if (!(d <= tol)) stop(sprintf("%s: %.3g > %g", what, d, tol))
    TRUE
}

# FinemappingMR: the per-variant log BF of the three comparisons differ by 2e-7 to
# 4e-7 (Accelerate); every other column agrees to 1e-8 or better.
fmmr_tol <- 5e-6

# ---- Trait swap ----------------------------------------------------------------
# One joint start: the second start of mvSuSiE merges the SuSiE sets trait 1 first.
swap_opts <- c(all_methods, "--mvsusie-start", "default")
run("xy", swap_opts)
run("yx", swap_opts, traits = c("Y", "X"))
check("swap.coloc", {
    c1 <- read_out("xy", ".coloc.tsv.gz"); c2 <- read_out("yx", ".coloc.tsv.gz")
    stopifnot(nrow(c1) == nrow(c2), nrow(c1) >= 1)
    c2 <- c2[match(paste(c1$idx1, c1$idx2), paste(c2$idx2, c2$idx1)), ]
    stopifnot(!anyNA(c2$PP.H4), c1$hit1 == c2$hit2, c1$hit2 == c2$hit1, c1$nsnps == c2$nsnps)
    near_rel(c(c1$PP.H0, c1$PP.H1, c1$PP.H2, c1$PP.H3, c1$PP.H4), c(c2$PP.H0, c2$PP.H2, c2$PP.H1, c2$PP.H3, c2$PP.H4), 1e-12, 1e-5)
    near_rel(c(c1$lsum.H1, c1$lsum.H2, c1$lsum.H4), c(c2$lsum.H2, c2$lsum.H1, c2$lsum.H4), 1e-9, 1e-9)
})
swap12 <- function(nm) {
    out <- nm
    out[grepl("trait1", nm)] <- gsub("trait1", "trait2", nm[grepl("trait1", nm)])
    out[grepl("trait2", nm)] <- gsub("trait2", "trait1", nm[grepl("trait2", nm)])
    setNames(out, nm)
}
check("swap.mvsusie", {
    d <- 0
    for (s in c(".mvsusie.signals.tsv.gz", ".mvsusie.cs.tsv.gz", ".mvsusie.snp.tsv.gz", ".mvsusie.lbf.tsv.gz")) {
        t1 <- read_out("xy", s); t2 <- read_out("yx", s)
        # residual_corr and the shared patterns are symmetric; everything named after a trait is exchanged
        d <- max(d, table_diff(t1, t2, rename = swap12(names(t2))))
    }
    stopifnot(sum(read_out("xy", ".mvsusie.signals.tsv.gz")$status == "reported") >= 1)
    within(d, 1e-9, "mvSuSiE after exchanging the traits")
})
check("swap.fmmr", {
    d <- 0
    for (s in c(".fmmr.tsv.gz", ".fmmr.snp.tsv.gz", ".fmmr.cs.tsv.gz", ".fmmr.components.tsv.gz", ".fmmr.lbf.tsv.gz")) {
        t1 <- read_out("xy", s); t2 <- read_out("yx", s)
        for (ex in c("X", "Y")) d <- max(d, table_diff(t1[t1$exposure == ex, ], t2[t2$exposure == ex, ]))
    }
    l1 <- locus("xy"); l2 <- locus("yx")
    stopifnot(l1$lead_variant1 == l2$lead_variant2, l1$lead_variant2 == l2$lead_variant1, l1$lead_r2_12 == l2$lead_r2_12,
              l1$trait_sd1 == l2$trait_sd2, abs(l1$fmmr_fwd_gamma - l2$fmmr_rev_gamma) < 1e-6, abs(l1$fmmr_rev_gamma - l2$fmmr_fwd_gamma) < 1e-6,
              l1$fmmr_fwd_fit_status == l2$fmmr_rev_fit_status, l1$susie_n_cs1 == l2$susie_n_cs2, l1$coloc_max_pp_h4 == l2$coloc_max_pp_h4)
    within(d, fmmr_tol, "FinemappingMR after exchanging the traits")
})

# ---- --susie-no-standardize ------------------------------------------------------
# The SuSiE fits change with the option (the prior is per design unit), so the joint
# fit is compared from the default start, which does not use them.
std_opts <- c("--susie", "--mvsusie", "--mvsusie-start", "default", "--fmmr", "--output-lbf")
run("std", std_opts)
run("nostd", c(std_opts, "--susie-no-standardize"))
mv_files <- paste0(".mvsusie.", c("signals", "cs", "snp", "lbf"), ".tsv.gz")
fm_files <- paste0(".fmmr", c("", ".snp", ".cs", ".components", ".lbf"), ".tsv.gz")
files_diff <- function(p1, p2, which) max(sapply(which, function(s) table_diff(read_out(p1, s), read_out(p2, s))))
check("standard.mvsusie", {
    stopifnot(!identical(gz("std", ".susie.effects.tsv.gz"), gz("nostd", ".susie.effects.tsv.gz")), # the option was applied
              log_has("nostd", "standardize=0") || grepl("standardize=0", locus("nostd")$settings_susie),
              sum(read_out("std", ".mvsusie.signals.tsv.gz")$status == "reported") >= 1)
    within(files_diff("std", "nostd", mv_files), 1e-9, "mvSuSiE with --susie-no-standardize")
})
check("standard.fmmr", within(files_diff("std", "nostd", fm_files), fmmr_tol, "FinemappingMR with --susie-no-standardize"))
# estimated and fixed residual covariance, and the coloc prior
for (case in list(c("total", "--mvsusie-residual", "total"), c("colocprior", "--mvsusie-prior", "coloc"))) {
    opts <- c("--susie", "--mvsusie", "--mvsusie-start", "default", "--output-lbf", case[-1])
    run(paste0("std_", case[1]), opts)
    run(paste0("nostd_", case[1]), c(opts, "--susie-no-standardize"))
    check(paste0("standard.mvsusie.", case[1]),
          within(files_diff(paste0("std_", case[1]), paste0("nostd_", case[1]), mv_files), 1e-9, paste("mvSuSiE", case[1], "with --susie-no-standardize")))
}
# p > n: no X'X, the column SDs are applied to X b and X'r
wide_opts <- c("--susie", "--mvsusie", "--mvsusie-start", "default", "--output-lbf")
run("wide_std", wide_opts, dir = "wide", cov = FALSE)
run("wide_nostd", c(wide_opts, "--susie-no-standardize"), dir = "wide", cov = FALSE)
check("standard.mvsusie.wide", {
    stopifnot(nrow(read_out("wide_std", ".mvsusie.snp.tsv.gz")) > nw)
    within(files_diff("wide_std", "wide_nostd", mv_files), 1e-8, "mvSuSiE (p > n) with --susie-no-standardize")
})
# The start from the SuSiE sets in original genotype units gives a complete, finite fit.
run("nostd_both", c("--susie", "--mvsusie", "--susie-no-standardize", "--output-lbf"))
check("standard.mvsusie.susie_start", {
    sg <- read_out("nostd_both", ".mvsusie.signals.tsv.gz"); sn <- read_out("nostd_both", ".mvsusie.snp.tsv.gz")
    ref <- read_out("std", ".mvsusie.snp.tsv.gz")
    stopifnot(all(sg$start_status == "ok"), all(is.finite(sg$elbo_susie_start)), all(is.finite(sn$pip_any)),
              identical(sn$geno_sd, ref$geno_sd))
    # the same signals as the standardized fit from the default start
    max(abs(sn$pip_any - ref$pip_any)) < 0.05
})

# ---- Units of the traits ---------------------------------------------------------
run("units", traits = c("XK", "YM"))
run("units_ref")
check("units.susie_coloc", {
    c1 <- read_out("units_ref", ".susie.cs.tsv.gz"); c2 <- read_out("units", ".susie.cs.tsv.gz")
    stopifnot(nrow(c1) == nrow(c2), nrow(c1) >= 2, c1$variant == c2$variant, c1$cs_id == c2$cs_id, c1$signal_id == c2$signal_id)
    near_rel(c(c1$pip, c1$alpha, c1$cs_lbf), c(c2$pip, c2$alpha, c2$cs_lbf), 1e-6, 1e-5)
    k <- ifelse(c1$trait == "X", 1000, 0.001)
    near_rel(c1$post_beta * k, c2$post_beta, 1e-12, 1e-4)
    near_rel(c1$geno_sd, c2$geno_sd, 0, 1e-12)
    o1 <- read_out("units_ref", ".coloc.tsv.gz"); o2 <- read_out("units", ".coloc.tsv.gz")
    near_rel(c(o1$PP.H3, o1$PP.H4), c(o2$PP.H3, o2$PP.H4), 1e-9, 1e-5)
})
check("units.mvsusie", {
    d <- 0
    per_allele <- list(trait1 = c("beta_trait1", "sd_trait1", "mean_beta_trait1", "marginal_beta_trait1", "marginal_se_trait1"),
                       trait2 = c("beta_trait2", "sd_trait2", "mean_beta_trait2", "marginal_beta_trait2", "marginal_se_trait2"))
    for (s in mv_files) {
        t1 <- read_out("units", s); t2 <- read_out("units_ref", s)
        t2$trait1 <- "XK"; t2$trait2 <- "YM"
        sc <- c(setNames(rep(1000, 5), per_allele$trait1), setNames(rep(0.001, 5), per_allele$trait2))
        d <- max(d, table_diff(t1, t2, scale = sc[names(sc) %in% names(t1)]))
    }
    within(d, 1e-8, "mvSuSiE after changing the units of the traits")
})
check("units.fmmr", {
    d <- 0
    for (s in fm_files) {
        t1 <- read_out("units", s); t2 <- read_out("units_ref", s)
        for (col in c("exposure", "outcome", "#exposure")) if (col %in% names(t2)) t2[[col]] <- c(X = "XK", Y = "YM")[t2[[col]]]
        sc <- c()
        if ("marginal_beta_x" %in% names(t1)) {
            kx <- ifelse(t1$exposure == "XK", 1000, 0.001); ky <- ifelse(t1$exposure == "XK", 0.001, 1000)
            for (col in c("marginal_beta_x", "marginal_se_x")) t2[[col]] <- t2[[col]] * kx
            for (col in c("marginal_beta_y", "marginal_se_y")) t2[[col]] <- t2[[col]] * ky
        }
        d <- max(d, table_diff(t1, t2))
    }
    l1 <- locus("units"); l2 <- locus("units_ref")
    stopifnot(abs(l1$trait_sd1 / l2$trait_sd1 - 1000) < 1e-6, abs(l1$trait_sd2 / l2$trait_sd2 - 0.001) < 1e-12,
              abs(l1$trait_corr - l2$trait_corr) < 1e-10, l1$lead_variant1 == l2$lead_variant1, abs(l1$lead_pve1 - l2$lead_pve1) < 1e-9)

    within(d, fmmr_tol, "FinemappingMR after changing the units of the traits")
})

# ---- --compare-preset and --residual-variance --------------------------------------
spelled <- c("--susie-L", "10", "--fmmr-Lx", "10", "--fmmr-Ly", "10", "--susie-max-iter", "1000", "--mvsusie-max-iter", "1000",
             "--fmmr-max-iter", "10000", "--susie-tol", "1e-4", "--fmmr-tol", "1e-4", "--susie-coverage", "0.95",
             "--susie-min-abs-corr", "0.5", "--susie-residual", "total", "--mvsusie-residual", "total", "--fmmr-residual", "total",
             "--mvsusie-prior", "coloc", "--fmmr-samples", "1000", "--fmmr-seed", "1")
run("preset", c(all_methods, "--compare-preset", "harmonised"))
run("spelled", c(all_methods, spelled))
setting_cols <- c("preset", "preset_overrides", "residual_variance")
check("preset.expansion", {
    l1 <- locus("preset"); l2 <- locus("spelled")
    s1 <- read.delim("preset.status.tsv", check.names = FALSE); s2 <- read.delim("spelled.status.tsv", check.names = FALSE)
    stopifnot(same_files("preset", "spelled"), identical(l1[setdiff(names(l1), setting_cols)], l2[setdiff(names(l2), setting_cols)]),
              identical(s1[names(s1) != "seconds"], s2[names(s2) != "seconds"]),
              l1$preset == "harmonised", is.na(l1$preset_overrides), l1$residual_variance == "total",
              l2$preset == "none", l2$residual_variance == "method",
              grepl("residual=total", l1$settings_susie), grepl("residual=total;prior=coloc", l1$settings_mvsusie, fixed = TRUE),
              grepl("prior_weights=0.487805/0.487805/0.0243902", l1$settings_mvsusie, fixed = TRUE),
              grepl("residual=total", l1$settings_fmmr), l1$mvsusie_residual_mode == "total", l1$fmmr_residual_mode == "total",
              log_has("preset", "--compare-preset harmonised sets --susie-L 10"), log_has("preset", "--residual-variance total sets --susie-residual"))
    # the coloc-matched prior: p1 : p2 : p12, the shared weight spread over nine patterns
    pr <- read_out("preset", ".mvsusie.prior.tsv.gz")
    near(pr$weight, c(1e-4, 1e-4, rep(5e-6 / 9, 9)) / 2.05e-4, 1e-12)
})
run("preset_custom", c(all_methods, "--compare-preset", "harmonised", "--susie-tol", "1e-3", "--fmmr-residual", "estimate", "--fmmr-seed", "1"))
check("preset.explicit_wins", {
    l <- locus("preset_custom")
    stopifnot(l$preset == "harmonised+custom", l$preset_overrides == "susie-tol,fmmr-residual", l$residual_variance == "total",
              grepl("tol=0.001;", l$settings_susie, fixed = TRUE), grepl("tol=0.001;", l$settings_mvsusie, fixed = TRUE),
              grepl("residual=total", l$settings_susie), grepl("se=conservative;residual=estimate", l$settings_fmmr, fixed = TRUE), l$fmmr_residual_mode == "estimate",
              l$mvsusie_residual_mode == "total", read_out("preset_custom", ".fmmr.tsv.gz")$residual_mode == "estimate",
              log_has("preset_custom", "kept: --susie-tol, --fmmr-residual"))
    # an option given with the preset's own value is not an override
    !grepl("fmmr-seed", l$preset_overrides)
})
# FinemappingMR under the preset: the R package's defaults with the preset's 10000
# sweeps. With --fmmr-robust: explicit option, then --fmmr-robust, then the preset.
run("preset_robust", c(all_methods, "--compare-preset", "harmonised", "--fmmr-robust"))
run("preset_robust_custom", c(all_methods, "--compare-preset", "harmonised", "--fmmr-robust", "--fmmr-max-iter", "500", "--fmmr-se", "standard"))
check("preset.fmmr_robust", {
    l <- locus("preset"); r <- locus("preset_robust"); cu <- locus("preset_robust_custom")
    stopifnot(grepl("Lx=10;Ly=10;max_iter=10000;tol=0.0001;gamma_tol=0;min_exposure_z=0;start=reference;both_on_disagree=NA;se=standard;residual=total;", l$settings_fmmr, fixed = TRUE),
              grepl(";robust=no$", l$settings_fmmr),
              grepl("Lx=10;Ly=10;max_iter=10000;tol=0.0001;gamma_tol=0.001;min_exposure_z=6;start=both;both_on_disagree=mask;se=auto;residual=total;", r$settings_fmmr, fixed = TRUE),
              grepl(";robust=yes$", r$settings_fmmr), r$preset == "harmonised", is.na(r$preset_overrides),
              identical(r[c("settings_susie", "settings_coloc", "settings_mvsusie")], l[c("settings_susie", "settings_coloc", "settings_mvsusie")]),
              log_has("preset_robust", "--fmmr-robust sets --fmmr-start both, --fmmr-gamma-tol 1e-3, --fmmr-max-iter 10000, --fmmr-se auto, --fmmr-min-exposure-z 6"),
              # the preset reports only what it set itself
              log_has("preset", "--mvsusie-max-iter 1000, --fmmr-max-iter 10000"), !log_has("preset_robust", "--mvsusie-max-iter 1000, --fmmr-max-iter 10000"),
              grepl("max_iter=500;tol=0.0001;gamma_tol=0.001;min_exposure_z=6;start=both;both_on_disagree=mask;se=standard;", cu$settings_fmmr, fixed = TRUE),
              cu$preset == "harmonised+custom", cu$preset_overrides == "fmmr-max-iter",
              log_has("preset_robust_custom", "--fmmr-robust: given on the command line and kept: --fmmr-max-iter, --fmmr-se"))
    TRUE
})
run("umbrella", c(all_methods, "--residual-variance", "total"))
run("permethod", c(all_methods, "--susie-residual", "total", "--mvsusie-residual", "total", "--fmmr-residual", "total"))
run("umbrella_est", c(all_methods, "--residual-variance", "estimate", "--fmmr-residual", "total"))
run("fixed", c("--mvsusie", "--residual-variance", "estimate", "--mvsusie-residual-corr", "0.2"))
check("residual_variance", {
    l <- locus("umbrella"); le <- locus("umbrella_est"); d <- locus("units_ref")
    stopifnot(same_files("umbrella", "permethod"), l$preset == "none", l$residual_variance == "total",
              read_out("umbrella", ".susie.effects.tsv.gz")$residual_mode == "total", l$mvsusie_residual_mode == "total", l$fmmr_residual_mode == "total",
              abs(l$susie_resid_var_ratio1 - 1) < 1e-6, abs(l$mvsusie_resid_var1 - 1) < 1e-12,
              # an explicit per-method option wins over the umbrella option
              le$residual_variance == "estimate", le$mvsusie_residual_mode == "estimate", le$fmmr_residual_mode == "total",
              grepl("residual=estimate", le$settings_susie), log_has("umbrella_est", "--residual-variance estimate sets --susie-residual, --mvsusie-residual estimate"),
              # the defaults: SuSiE and mvSuSiE estimate, FinemappingMR total
              d$residual_variance == "method", d$mvsusie_residual_mode == "estimate", d$fmmr_residual_mode == "total", grepl("residual=estimate", d$settings_susie),
              # fixed mvSuSiE values replace a mode that was not given for mvSuSiE itself
              locus("fixed")$mvsusie_residual_mode == "fixed", abs(locus("fixed")$mvsusie_resid_corr - 0.2) < 1e-12)
    TRUE
})

cat(sprintf("largest relative difference over the invariance checks: %.3g\n", worst))
finish_checks("invariance")
