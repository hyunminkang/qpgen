# Rscript --vanilla tests/fmmr_start.R bin/qpgentools
# FinemappingMR start-up regressions: null fixtures (true gamma 0) on which the cold
# start (b = a = gamma = 0, direct effects updated first) stops at a wrong slope
# with a small SE. Each fixture is fixed by seed; HEAD (5ca87b6) results are noted.
# The '*.two_starts' and '*.elbo*' checks fail on HEAD and with the defaults (the R
# package's: --fmmr-start reference, ELBO rule alone) and pass with --fmmr-robust
# (two starts, slope criteria, 10000 sweeps, automatic SE, exposure gate at |z| 6).
# The defaults themselves are checked at the end ('default.*'), --fmmr-robust
# against its five explicit options in 'robust.*'.
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
XFAIL <- character()
expect_fail(XFAIL)
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
test_workdir("fmmr-start-")

# The reference (cold) start and HEAD's stopping rule, spelled out. They are also
# the defaults ('default.is_r_package' below).
legacy <- c(if (has_option(exe, "--fmmr-start")) c("--fmmr-start", "reference"),
            if (has_option(exe, "--fmmr-gamma-tol")) c("--fmmr-gamma-tol", "0"),
            if (has_option(exe, "--fmmr-se")) c("--fmmr-se", "standard"),
            if (has_option(exe, "--fmmr-min-exposure-z")) c("--fmmr-min-exposure-z", "0"))

both <- "--fmmr-robust"
# the four options of --fmmr-robust other than the start
robust_rest <- c("--fmmr-gamma-tol", "1e-3", "--fmmr-max-iter", "10000", "--fmmr-se", "auto", "--fmmr-min-exposure-z", "6")
fit <- function(name, tag, extra = character()) {
    args <- c("--pgen", paste0(name, ".bed"), "--psam", paste0(name, ".psam"), "--pivar", paste0(name, "_idx.gz"),
              "--pheno", paste0(name, ".pheno"), if (file.exists(paste0(name, ".cov"))) c("--cov", paste0(name, ".cov")),
              "--region", "1:1-100000", "--trait1", "X", "--trait2", "Y", "--fmmr", "--fmmr-direction", "forward")
    prefix <- paste0(name, ".", tag)
    run_twotraits(exe, prefix, c(args, extra))
    read_out(prefix, ".fmmr.tsv.gz")
}
write_fixture <- function(name, G, x, y, C = NULL, pos = seq_len(ncol(G))) {
    iid <- write_plink1(G, prefix = name, pivar = paste0(name, "_idx"), pos = pos)
    write_table(data.frame(FID = 0, IID = iid, X = x, Y = y), paste0(name, ".pheno"))
    if (!is.null(C)) write_table(data.frame(FID = 0, IID = iid, C), paste0(name, ".cov"))
}
has_flag <- function(r, flag) flag %in% strsplit(as.character(r$flags), ",", fixed = TRUE)[[1]]
# Genotypes of a fixture written by write_plink1 (no missing values), as an n x p matrix.
read_bed <- function(name) {
    n <- length(readLines(paste0(name, ".psam"))) - 1
    bytes <- as.integer(readBin(paste0(name, ".bed"), "raw", file.size(paste0(name, ".bed")))[-(1:3)])
    codes <- matrix(rbind(bytes %% 4, (bytes %/% 4) %% 4, (bytes %/% 16) %% 4, bytes %/% 64), ncol = length(bytes) / ceiling(n / 4))
    matrix(c(2, NA, 1, 0)[codes[seq_len(n), ] + 1], n)
}
# corrected_se is NA unless fit_status is converged; the raw variance is always written.
raw_se <- function(r) sqrt(r$gamma_total_var)
describe <- function(r) sprintf("gamma %.6f se %.4f status %s niter %d n_cs_a %d elbo %.4f",
                                r$gamma, raw_se(r), r$fit_status, r$niter, r$n_cs_a, r$elbo_shifted)
# The fit a correct start reaches on these null fixtures.
good_fit <- function(r) {
    if (!(r$fit_status == "converged" && abs(r$gamma) < 3.3 * raw_se(r) && r$n_cs_a == 0))
        stop(describe(r))
    TRUE
}
# Guards that the fixture still defeats the cold start (e.g. after an RNG change).
adversarial <- function(name, r) {
    cat(sprintf("%s reference start: %s\n", name, describe(r)))
    if (!(abs(r$gamma) > 5 * raw_se(r)))
        stop(sprintf("fixture %s no longer defeats the cold start: %s", name, describe(r)))
}

# F8 B: the exposure-only variant 1 has a near-perfect proxy (2) and a weaker one (3).
gen_bin <- function(name, seed, n, p, pve, rho_e, disc) {
    set.seed(seed)
    G <- matrix(rbinom(n * p, 2, 0.35), n, p)
    G[, 2] <- ifelse(runif(n) < 1 - disc, G[, 1], G[, 2]); G[, 3] <- ifelse(runif(n) < .85, G[, 1], G[, 3])
    C <- rnorm(n); e1 <- rnorm(n); e2 <- rho_e * e1 + sqrt(1 - rho_e^2) * rnorm(n)
    x <- sqrt(pve / (1 - pve)) * drop(scale(G[, 1])) + e1 + C; y <- e2 - .9 * C
    storage.mode(G) <- "integer"
    write_fixture(name, G, x, y, data.frame(C = C))
}
# B1 (HEAD: gamma 0.274868, SE 0.0461, converged in 3 sweeps, one direct set).
# B2 (HEAD: gamma 0.178117 at max_iter, on the a + gamma*b ridge).
for (fx in list(list("B1", 556, 3000, 16, .3, .3, .005), list("B2", 2, 8000, 16, .6, .9, .01))) {
    name <- fx[[1]]
    do.call(gen_bin, fx)
    def <- fit(name, "both", both)
    ref <- fit(name, "reference", c(legacy, "--fmmr-max-iter", "1000"))
    adversarial(name, ref)
    cat(sprintf("%s two starts: %s\n", name, describe(def)))
    check(paste0(name, ".two_starts"), good_fit(def) && def$niter <= 50)
    check(paste0(name, ".elbo_gain"), def$elbo_shifted >= ref$elbo_shifted + 1)
    if (name == "B1") {
        # The cold start puts a direct effect on the proxy of the exposure variant:
        # the LD column and flag show it, and the slope is far from the Wald ratio.
        check("B1.ref_proxy_ld", ref$max_abs_ld_direct_exposure_cs >= 0.99 &&
              has_flag(ref, "direct_near_exposure") && abs(ref$gamma - ref$wald_ratio) > 3 * raw_se(ref))
        cs <- read_out("B1.reference", ".fmmr.cs.tsv.gz")
        Gb <- read_bed("B1"); Cb <- read.delim("B1.cov")$C
        r <- abs(cor(qr.resid(qr(cbind(1, Cb)), Gb)))
        idx <- function(type) as.integer(sub(".*:(\\d+):.*", "\\1", unique(cs$variant[cs$signal_type == type])))
        check("B1.ref_proxy_ld_value", abs(max(r[idx("direct_outcome_effect"), idx("exposure_effect")]) -
                                           ref$max_abs_ld_direct_exposure_cs) < 1e-8 &&
              ref$n_cs_variants_shared == length(intersect(idx("direct_outcome_effect"), idx("exposure_effect"))))
        check("B1.default_columns", is.na(def$max_abs_ld_direct_exposure_cs) && def$n_cs_variants_shared == 0 &&
              abs(def$gamma - def$wald_ratio) < 0.005 && identical(def$flags, "single_instrument") &&
              abs(def$wald_ratio - def$lead_z_y / def$lead_z_x) < 1e-9 && !has_flag(def, "outcome_stronger") &&
              abs(def$wald_ratio_se - sqrt(1 - 2 * def$rho * def$wald_ratio + def$wald_ratio^2) / abs(def$lead_z_x)) < 1e-9)
    }
    # Both starts end at the same optimum here; the ratio start is kept on a tie.
    ratio <- fit(name, "ratio", c(both, "--fmmr-start", "ratio"))
    zero <- fit(name, "zero", c(both, "--fmmr-start", "zero"))
    check(paste0(name, ".both"), def$start == "ratio" && def$converged_alt == 1 &&
          abs(def$gamma_alt - def$gamma) < 0.01 && def$start_converged == 1 && def$niter_start >= 1 &&
          def$gamma == ratio$gamma && is.na(ratio$gamma_alt) && ratio$start == "ratio" &&
          def$gamma_alt == zero$gamma && def$elbo_alt == zero$elbo_shifted && zero$start == "zero" &&
          ref$start == "reference" && ref$niter_start == 0 && is.na(ref$start_converged))
    # The cold start passes the ELBO rule at the wrong slope (the guard above); with the
    # slope criteria it keeps going and reaches the same fit as the two starts.
    slow <- fit(name, "ref_gamma_rule", c(both, "--fmmr-start", "reference", "--fmmr-max-iter", "3000"))
    cat(sprintf("%s reference start, slope criteria: %s\n", name, describe(slow)))
    check(paste0(name, ".stop_rule"), good_fit(slow) && slow$niter > 100 && abs(slow$gamma - def$gamma) < 1e-3)
    # The largest |z_x| is far above the gate; a higher gate masks the slope only.
    gated <- fit(name, "gated", c(both, "--fmmr-min-exposure-z", "1000"))
    check(paste0(name, ".gate"), gated$fit_status == "weak_exposure" && is.na(gated$mr_slope) &&
          is.na(gated$corrected_se) && is.na(gated$ci95_low) && is.na(gated$outcome_local_var) &&
          gated$gamma == def$gamma && gated$gamma_total_var == def$gamma_total_var && gated$converged == 1 &&
          def$mr_slope == def$gamma && abs(def$lead_z_x) >= 6)
}

# Review scenarios (work/fmmr-empirical/calib.R): LD blocks of 25 (AR 0.97) with a
# near-duplicate of variant 3 in each block, one pQTL at variant 3, gamma 0, n 20000.
gen_calib <- function(name, seed, n, rho_e) {
    set.seed(seed)
    G <- sim_geno(n, 50, ar = 0.97, maf = c(0.05, 0.5), block = 25, proxy = 3, disc = 0.005)
    Gs <- scale(G)
    C <- cbind(C1 = rnorm(n), C2 = rbinom(n, 1, 0.5))
    e <- matrix(rnorm(2 * n), n)
    ex <- e[, 1]; ey <- rho_e * e[, 1] + sqrt(1 - rho_e^2) * e[, 2]
    x <- sqrt(.3 / .7) * Gs[, 3] + ex + 0.8 * C[, 1] - 0.5 * C[, 2] + 3
    y <- ey - 0.6 * C[, 1] + 0.7 * C[, 2] - 1
    write_fixture(name, G, x, y, as.data.frame(C))
}
# Single-instrument null scan (plan/critique-driver/truth2.R): p 60, AR 0.95, three
# proxies of variant 20 (r 0.97-0.997), PVE 0.3, noise correlation 0.8, no covariates.
gen_truth <- function(name, s, n) {
    p <- 60; c0 <- 20
    set.seed(9000 + s)
    G <- sim_geno(n, p, ar = 0.95, maf = c(0.2, 0.5))
    af <- attr(G, "freq")
    for (k in 1:3) {
        f <- c(0.003, 0.01, 0.02)[k]; g <- G[, c0]; i <- sample(n, ceiling(f * n))
        g[i] <- rbinom(length(i), 2, af[c0]); G[, c0 + k] <- g
    }
    ex <- rnorm(n); ey <- 0.8 * ex + sqrt(1 - 0.8^2) * rnorm(n)
    x <- sqrt(0.3) * drop(scale(G[, c0])) + sqrt(0.7) * ex
    write_fixture(name, G, x, ey, pos = seq_len(p) * 100)
}
known <- list(
    # D8: noise correlation 0.8; HEAD gamma about 0.52 at max_iter in 50 of 50 replicates.
    list("D8_1", function(nm) gen_calib(nm, 90000 + 1 + 68000 + 20000, 20000, .8)),
    list("D8_2", function(nm) gen_calib(nm, 90000 + 2 + 68000 + 20000, 20000, .8)),
    list("D8_3", function(nm) gen_calib(nm, 90000 + 3 + 68000 + 20000, 20000, .8)),
    list("D8_4", function(nm) gen_calib(nm, 90000 + 4 + 68000 + 20000, 20000, .8)),
    list("D8_5", function(nm) gen_calib(nm, 90000 + 5 + 68000 + 20000, 20000, .8)),
    # HEAD: gamma 0.6747 (SE 0.0339) and 0.6583 (SE 0.0348), converged in 4 sweeps with a direct set.
    list("T9001", function(nm) gen_truth(nm, 1, 3000)),
    list("T9010", function(nm) gen_truth(nm, 10, 3000)),
    # HEAD: gamma 0.2735, SE 0.0224, max_iter, one direct set.
    list("T9003", function(nm) gen_truth(nm, 3, 8000)),
    # Low noise correlation (0.2), converged at a local optimum: HEAD gamma 0.1650, SE 0.0184,
    # direct set on the proxy of the pQTL; a long run stays there (0.1885).
    list("D2_36", function(nm) gen_calib(nm, 90000 + 36 + 68000 + 20000, 20000, .2)))
for (fx in known) {
    name <- fx[[1]]
    fx[[2]](name)
    def <- fit(name, "both", both)
    ref <- fit(name, "reference", c(legacy, "--fmmr-max-iter", "1000"))
    long <- fit(name, "long", c(legacy, "--fmmr-max-iter", "200000", "--fmmr-tol", "1e-9"))
    adversarial(name, ref)
    cat(sprintf("%s two starts: %s | long run: %s\n", name, describe(def), describe(long)))
    check(paste0(name, ".two_starts"), good_fit(def))
    check(paste0(name, ".elbo"), def$elbo_shifted >= long$elbo_shifted - 0.5)
}

# Pleiotropy null (true gamma 0): variant 30 affects X and Y, variant 110 X only,
# variant 70 Y only. Slope 0 with direct effects at 30 and 70, and slope about 0.7
# with direct effects at 110 and 70, are two modes within 1 ELBO unit. With
# --fmmr-robust (--fmmr-start both), both starts converge, more than one SE apart: fit_status is
# starts_disagree and the slope is NA (--fmmr-both-on-disagree mask, the default)
# or that of the fit with the higher ELBO (resolve).
set.seed(7701)
G <- sim_geno(1500, 150, ar = 0.9, maf = c(0.1, 0.5))
sc <- function(j) as.numeric(scale(G[, j]))
e1 <- rnorm(1500); e2 <- 0.3 * e1 + sqrt(1 - 0.09) * rnorm(1500)
write_fixture("PL", G, 0.45 * sc(30) + 0.3 * sc(110) + e1, 0.3 * sc(30) + 0.25 * sc(70) + e2)
disagree_warning <- function(prefix) any(grepl("two starts of --fmmr-start both disagree", readLines(paste0(prefix, ".log"))))
report_cols <- c("mr_slope", "corrected_se", "ci95_low", "ci95_high", "outcome_mediated_var", "outcome_direct_var",
                 "outcome_local_var", "exposure_local_var", "prob_direct_gt_mediated", "outcome_local_var_ci95_low")
def <- fit("PL", "both", both)
cat(sprintf("PL two starts: %s gamma_alt %.4f elbo_alt %.4f\n", describe(def), def$gamma_alt, def$elbo_alt))
check("PL.starts_disagree", def$fit_status == "starts_disagree" && def$converged == 1 && def$converged_alt == 1 &&
      abs(def$gamma - def$gamma_alt) > raw_se(def) && abs(def$elbo_shifted - def$elbo_alt) < 2 &&
      min(abs(def$gamma), abs(def$gamma_alt)) < 3.3 * raw_se(def) && disagree_warning("PL.both") &&
      all(is.na(def[report_cols])) && has_flag(def, "starts_disagree") &&
      all(is.finite(unlist(def[c("gamma", "gamma_var", "gamma_total_var", "gamma_total_var_conservative")]))))
# The per-variant effects that use the slope follow the same rule.
slope_effects <- function(prefix) read_out(prefix, ".fmmr.snp.tsv.gz")[c("exposure_effect", "direct_outcome_effect",
                                                                         "mediated_outcome_effect", "total_outcome_effect")]
keep <- fit("PL", "resolve", c(both, "--fmmr-both-on-disagree", "resolve"))
masked <- fit("PL", "mask", c(both, "--fmmr-both-on-disagree", "mask"))
check("PL.snp_effects", {
    d <- slope_effects("PL.both"); k <- slope_effects("PL.resolve")
    all(is.na(d$mediated_outcome_effect)) && all(is.na(d$total_outcome_effect)) && all(is.finite(d$exposure_effect)) &&
        all(abs(k$mediated_outcome_effect - keep$gamma * k$exposure_effect) < 1e-9) &&
        all(abs(k$total_outcome_effect - k$direct_outcome_effect - k$mediated_outcome_effect) < 1e-9)
})
raw_cols <- c("gamma", "gamma_var", "gamma_total_var", "gamma_alt", "elbo_shifted", "elbo_alt", "niter", "start", "flags")
fmmr_files <- paste0(".fmmr", c("", ".snp", ".cs", ".components"), ".tsv.gz")
file_lines <- function(prefix, suffix) readLines(gzfile(paste0(prefix, suffix)))
same_files <- function(a, b, suffixes = fmmr_files) all(sapply(suffixes, function(s) identical(file_lines(a, s), file_lines(b, s))))
# resolve fills the masked columns from the reported fit (the higher ELBO); the
# status stays starts_disagree and every other column is that of mask.
check("PL.resolve", keep$fit_status == "starts_disagree" && identical(keep[raw_cols], def[raw_cols]) &&
      keep$mr_slope == keep$gamma && keep$elbo_shifted >= keep$elbo_alt && all(is.finite(unlist(keep[report_cols]))) &&
      has_flag(keep, "starts_disagree") && disagree_warning("PL.resolve") &&
      identical(keep[!is.na(def)], def[!is.na(def)]) && same_files("PL.resolve", "PL.both", c(".fmmr.cs.tsv.gz", ".fmmr.components.tsv.gz")) &&
      grepl("start=both;both_on_disagree=resolve;", read_out("PL.resolve", ".locus.tsv")$settings_fmmr, fixed = TRUE))
check("PL.mask_is_default", same_files("PL.mask", "PL.both") &&
      grepl("start=both;both_on_disagree=mask;", read_out("PL.both", ".locus.tsv")$settings_fmmr, fixed = TRUE))
# An earlier status wins; the flag is still written.
gated <- fit("PL", "gated", c(both, "--fmmr-both-on-disagree", "resolve", "--fmmr-min-exposure-z", "1000"))
check("PL.status_order", gated$fit_status == "weak_exposure" && has_flag(gated, "starts_disagree") && is.na(gated$mr_slope))
# One start alone cannot disagree.
ratio <- fit("PL", "ratio", c(both, "--fmmr-start", "ratio"))
check("PL.single_start", ratio$fit_status == "converged" && !has_flag(ratio, "starts_disagree"))
check("PL.no_warning_when_agree", !disagree_warning("B1.both") && !disagree_warning("B1.ratio") &&
      !has_flag(read_out("B1.both", ".fmmr.tsv.gz"), "starts_disagree"))
# The default start is the reference start: no --fmmr-start gives the files of
# --fmmr-start reference, and a single start never reports starts_disagree, on
# the fixture where the two starts of 'both' do.
dflt <- fit("PL", "default")
explicit <- fit("PL", "explicit_reference", c("--fmmr-start", "reference"))
check("default.is_reference", same_files("PL.default", "PL.explicit_reference") && dflt$start == "reference" &&
      dflt$niter_start == 0 && is.na(dflt$gamma_alt) && is.na(dflt$elbo_alt) &&
      identical(read_out("PL.default", ".locus.tsv")$settings_fmmr, read_out("PL.explicit_reference", ".locus.tsv")$settings_fmmr) &&
      grepl("start=reference;both_on_disagree=NA;", read_out("PL.default", ".locus.tsv")$settings_fmmr, fixed = TRUE))
check("default.no_starts_disagree", {
    single <- list(dflt, explicit, ratio, fit("PL", "zero", c(both, "--fmmr-start", "zero")))
    all(sapply(single, function(r) r$fit_status != "starts_disagree" && !has_flag(r, "starts_disagree") && is.na(r$gamma_alt))) &&
        !any(sapply(c("PL.default", "PL.explicit_reference", "PL.ratio", "PL.zero"), disagree_warning)) &&
        !any(grepl("starts_disagree", unlist(lapply(c("PL.default", "PL.explicit_reference", "PL.ratio", "PL.zero"), file_lines, ".fmmr.tsv.gz"))[-1]))
})
# The defaults are the R package's settings: the files of the four options spelled out,
# and the settings string shows them.
check("default.is_r_package", {
    fit("PL", "legacy", c(legacy, "--fmmr-max-iter", "1000"))
    s <- read_out("PL.default", ".locus.tsv")$settings_fmmr
    same_files("PL.default", "PL.legacy") && identical(s, read_out("PL.legacy", ".locus.tsv")$settings_fmmr) &&
        grepl("max_iter=1000;tol=0.0001;gamma_tol=0;min_exposure_z=0;start=reference;both_on_disagree=NA;se=standard;residual=total;", s, fixed = TRUE) &&
        grepl(";robust=no$", s) && dflt$se_type == "standard" && !any(grepl("--fmmr-robust sets", readLines("PL.default.log"), fixed = TRUE))
})
# --fmmr-robust is its five options: the same files, and the same settings string up
# to the key 'robust'. The log lists what it set.
settings_of <- function(prefix) read_out(prefix, ".locus.tsv")$settings_fmmr
check("robust.is_five_options", {
    fit("PL", "five", c("--fmmr-start", "both", robust_rest))
    s <- settings_of("PL.both")
    same_files("PL.both", "PL.five") && grepl(";robust=yes$", s) && grepl(";robust=no$", settings_of("PL.five")) &&
        identical(sub("robust=yes$", "robust=no", s), settings_of("PL.five")) &&
        grepl("max_iter=10000;tol=0.0001;gamma_tol=0.001;min_exposure_z=6;start=both;both_on_disagree=mask;se=auto;", s, fixed = TRUE) &&
        identical(read_out("PL.both", ".status.tsv")$settings[read_out("PL.both", ".status.tsv")$method == "fmmr"][1], s) &&
        any(grepl("--fmmr-robust sets --fmmr-start both, --fmmr-gamma-tol 1e-3, --fmmr-max-iter 10000, --fmmr-se auto, --fmmr-min-exposure-z 6",
                  readLines("PL.both.log"), fixed = TRUE)) &&
        !any(grepl("--fmmr-robust: given on the command line and kept", readLines("PL.both.log"), fixed = TRUE))
})
# An explicit option wins over --fmmr-robust, one option at a time: the run equals the
# five options with that one changed, and the log names it as kept.
check("robust.explicit_wins", {
    five <- list("--fmmr-start" = "both", "--fmmr-gamma-tol" = "1e-3", "--fmmr-max-iter" = "10000", "--fmmr-se" = "auto",
                 "--fmmr-min-exposure-z" = "6")
    other <- c("--fmmr-start" = "ratio", "--fmmr-gamma-tol" = "0", "--fmmr-max-iter" = "2", "--fmmr-se" = "conservative",
               "--fmmr-min-exposure-z" = "1000")
    key <- c("--fmmr-start" = "start=ratio;", "--fmmr-gamma-tol" = "gamma_tol=0;", "--fmmr-max-iter" = "max_iter=2;",
             "--fmmr-se" = "se=conservative;", "--fmmr-min-exposure-z" = "min_exposure_z=1000;")
    all(sapply(names(five), function(opt) {
        tag <- gsub("-", "_", sub("^--fmmr-", "", opt))
        spelled <- five; spelled[[opt]] <- other[[opt]]
        fit("PL", paste0("rb_", tag), c("--fmmr-robust", opt, other[[opt]]))
        fit("PL", paste0("ex_", tag), as.vector(rbind(names(spelled), unlist(spelled))))
        a <- paste0("PL.rb_", tag); b <- paste0("PL.ex_", tag)
        ok <- same_files(a, b) && grepl(key[[opt]], settings_of(a), fixed = TRUE) &&
            identical(sub("robust=yes$", "robust=no", settings_of(a)), settings_of(b)) &&
            any(grepl(paste0("--fmmr-robust: given on the command line and kept: ", opt, "$"), readLines(paste0(a, ".log"))))
        if (!ok) stop(opt)
        ok
    }))
})
# With one start the option is ignored: a warning, and the files of the run without it.
ign <- fit("PL", "ignored", c("--fmmr-both-on-disagree", "resolve"))
check("default.on_disagree_ignored", same_files("PL.ignored", "PL.default") &&
      any(grepl("--fmmr-both-on-disagree has no effect without --fmmr-start both", readLines("PL.ignored.log"), fixed = TRUE)))
# Forward fit of a true effect (slope 0.3) whose instrument at variant 30 also has a
# direct effect on the outcome: the two starts disagree here too, and the start with
# the lower ELBO is the one near the truth.
set.seed(4001)
G <- sim_geno(1500, 100, ar = 0.9, maf = c(0.1, 0.5))
e1 <- rnorm(1500); x <- 0.35 * sc(30) + 0.3 * sc(80) + e1
write_fixture("PT", G, x, 0.3 * x + 0.2 * sc(30) + 0.2 * sc(55) + 0.4 * e1 + rnorm(1500))
pt <- fit("PT", "both", both)
cat(sprintf("PT two starts: %s gamma_alt %.4f elbo_alt %.4f\n", describe(pt), pt$gamma_alt, pt$elbo_alt))
check("PT.true_effect_pleiotropic_instrument", pt$fit_status == "starts_disagree" && is.na(pt$mr_slope) &&
      abs(pt$gamma_alt - 0.3) < abs(pt$gamma - 0.3) && abs(pt$elbo_shifted - pt$elbo_alt) < 2)
finish_checks("fmmr_start")
