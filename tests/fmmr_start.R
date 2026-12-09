# Rscript --vanilla tests/fmmr_start.R bin/qpgentools
# FinemappingMR start-up regressions: null fixtures (true gamma 0) on which the cold
# start (b = a = gamma = 0, direct effects updated first) stops at a wrong slope
# with a small SE. Each fixture is fixed by seed; HEAD (5ca87b6) results are noted.
# The '*.default' and '*.elbo*' checks fail on HEAD and pass with the default start
# (--fmmr-start both). B1.ref_proxy_ld waits for the max_abs_ld_direct_exposure_cs column.
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
XFAIL <- "B1.ref_proxy_ld"
expect_fail(XFAIL)
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
test_workdir("fmmr-start-")

# Options that keep the reference (cold) start and HEAD's stopping rule, once the
# binary has them.
legacy <- c(if (has_option(exe, "--fmmr-start")) c("--fmmr-start", "reference"),
            if (has_option(exe, "--fmmr-gamma-tol")) c("--fmmr-gamma-tol", "0"),
            if (has_option(exe, "--fmmr-se")) c("--fmmr-se", "standard"),
            if (has_option(exe, "--fmmr-min-exposure-z")) c("--fmmr-min-exposure-z", "0"))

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
    def <- fit(name, "default")
    ref <- fit(name, "reference", c(legacy, "--fmmr-max-iter", "1000"))
    adversarial(name, ref)
    cat(sprintf("%s default start: %s\n", name, describe(def)))
    check(paste0(name, ".default"), good_fit(def) && def$niter <= 50)
    check(paste0(name, ".elbo_gain"), def$elbo_shifted >= ref$elbo_shifted + 1)
    if (name == "B1") check("B1.ref_proxy_ld", ref$max_abs_ld_direct_exposure_cs >= 0.9)
    # Both starts end at the same optimum here; the ratio start is kept on a tie.
    ratio <- fit(name, "ratio", c("--fmmr-start", "ratio"))
    zero <- fit(name, "zero", c("--fmmr-start", "zero"))
    check(paste0(name, ".both"), def$start == "ratio" && def$converged_alt == 1 &&
          abs(def$gamma_alt - def$gamma) < 0.01 && def$start_converged == 1 && def$niter_start >= 1 &&
          def$gamma == ratio$gamma && is.na(ratio$gamma_alt) && ratio$start == "ratio" &&
          def$gamma_alt == zero$gamma && def$elbo_alt == zero$elbo_shifted && zero$start == "zero" &&
          ref$start == "reference" && ref$niter_start == 0 && is.na(ref$start_converged))
    # The cold start passes the ELBO rule at the wrong slope (the guard above); with the
    # slope criteria it keeps going and reaches the same fit as the default start.
    slow <- fit(name, "ref_gamma_rule", c("--fmmr-start", "reference", "--fmmr-max-iter", "3000"))
    cat(sprintf("%s reference start, default stopping rule: %s\n", name, describe(slow)))
    check(paste0(name, ".stop_rule"), good_fit(slow) && slow$niter > 100 && abs(slow$gamma - def$gamma) < 1e-3)
    # The largest |z_x| is far above the gate; a higher gate masks the slope only.
    gated <- fit(name, "gated", c("--fmmr-min-exposure-z", "1000"))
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
    def <- fit(name, "default")
    ref <- fit(name, "reference", c(legacy, "--fmmr-max-iter", "1000"))
    long <- fit(name, "long", c(legacy, "--fmmr-max-iter", "200000", "--fmmr-tol", "1e-9"))
    adversarial(name, ref)
    cat(sprintf("%s default start: %s | long run: %s\n", name, describe(def), describe(long)))
    check(paste0(name, ".default"), good_fit(def))
    check(paste0(name, ".elbo"), def$elbo_shifted >= long$elbo_shifted - 0.5)
}

# Pleiotropy null (true gamma 0): variant 30 affects X and Y, variant 110 X only,
# variant 70 Y only. Slope 0 with direct effects at 30 and 70, and slope about 0.7
# with direct effects at 110 and 70, are two modes within 1 ELBO unit. The default
# keeps the higher one; the run must warn that the two starts disagree.
set.seed(7701)
G <- sim_geno(1500, 150, ar = 0.9, maf = c(0.1, 0.5))
sc <- function(j) as.numeric(scale(G[, j]))
e1 <- rnorm(1500); e2 <- 0.3 * e1 + sqrt(1 - 0.09) * rnorm(1500)
write_fixture("PL", G, 0.45 * sc(30) + 0.3 * sc(110) + e1, 0.3 * sc(30) + 0.25 * sc(70) + e2)
disagree_warning <- function(prefix) any(grepl("two starts of --fmmr-start both disagree", readLines(paste0(prefix, ".log"))))
def <- fit("PL", "default")
cat(sprintf("PL default start: %s gamma_alt %.4f elbo_alt %.4f\n", describe(def), def$gamma_alt, def$elbo_alt))
check("PL.starts_disagree", def$fit_status == "converged" && def$converged_alt == 1 &&
      abs(def$gamma - def$gamma_alt) > raw_se(def) && abs(def$elbo_shifted - def$elbo_alt) < 2 &&
      min(abs(def$gamma), abs(def$gamma_alt)) < 3.3 * raw_se(def) && disagree_warning("PL.default"))
check("PL.no_warning_when_agree", !disagree_warning("B1.default") && !disagree_warning("B1.ratio"))
finish_checks("fmmr_start")
