# Rscript --vanilla tests/susie_coloc.R bin/qpgentools [--reference]
# SuSiE + coloc arm of region-assoc-twotraits: T1 scale invariance, T2 ELBO
# (monotone; with --reference, susieR), T3 fixed residual variance, T4 coloc
# formulas (with --reference, the coloc package), T5 LBF / schema, T6 LOCO
# projection, T7 coloc options, R1 single-trait region-assoc. Only the
# --reference part needs R packages (susieR >= 0.16, coloc). Checks of known
# defects go in XFAIL until they are fixed.
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
XFAIL <- character()
expect_fail(XFAIL)
args <- test_args()
exe <- args$exe
need_tool("bgzip", "tabix")
test_workdir("susie-coloc-")
p1 <- 1e-4; p2 <- 1e-4; p12 <- 5e-6

# ---- fixture: the coloc review's generator (work/coloc/sim.R) at n = 2000 with
# effects scaled by sqrt(2) (E outcome 0.09 instead of 0.07). C: two signals per trait, one
# shared; D: null outcome; E: shared signal, weak outcome.
set.seed(20261207)
n <- 2000; p <- 400
G <- sim_geno(n, p, ar = 0.97, maf = c(0.1, 0.5))
covar <- rnorm(n)
sc <- function(j) as.numeric(scale(G[, j]))
c1 <- 100; c2 <- 300; c3 <- 220
mk <- function(bx, by, rn = 0.4) {
    e1 <- rnorm(n); e2 <- rn * e1 + sqrt(1 - rn^2) * rnorm(n)
    x <- 1 + 0.8 * covar + bx + e1
    y <- 5 + 2 * (-0.5 * covar + by + e2)
    x[sample(n, 20)] <- NA; y[sample(n, 20)] <- NA
    list(x = x, y = y)
}
k <- sqrt(2)
S <- list(C = mk(k * (0.50 * sc(c1) + 0.25 * sc(c2)), k * (0.12 * sc(c1) + 0.12 * sc(c3))),
          D = mk(k * 0.50 * sc(c1), 0),
          E = mk(k * 0.50 * sc(c1), k * 0.09 * sc(c1)))
ph <- data.frame(FID = 0, IID = sprintf("S%04d", seq_len(n)))
for (s in names(S)) { ph[[paste0("X", s)]] <- S[[s]]$x; ph[[paste0("Y", s)]] <- S[[s]]$y }
scales <- c(1, 1e-5, 30, 1e3)
for (f in scales[-1]) { ph[[paste0("XC_", f)]] <- f * S$C$x; ph[[paste0("YC_", f)]] <- f * S$C$y }
write_plink1(G, iid = ph$IID)
write_table(ph, "pheno")
write_table(data.frame(FID = 0, IID = ph$IID, C = covar), "cov")
write_table(data.frame(FID = 0, IID = ph$IID, C = covar, G95 = G[, 95]), "cov_g95")

run <- function(prefix, trait1, trait2, extra = character(), region = paste0("1:1-", p), cov = "cov",
                pgen = "sim", pheno = "pheno")
    run_twotraits(exe, prefix, c("--pgen", paste0(pgen, ".bed"), "--psam", paste0(pgen, ".psam"),
                  "--pivar", if (pgen == "sim") "idx.gz" else paste0(pgen, "_idx.gz"), "--pheno", pheno,
                  "--cov", cov, "--region", region, "--trait1", trait1, "--trait2", trait2,
                  "--susie", "--coloc", "--output-lbf", extra))
tab <- function(prefix, what) read_out(prefix, paste0(".", what, ".tsv.gz"))
# niter, converged, sigma2 and final ELBO of each SuSiE fit (trait 1, trait 2), from
# the per-effect file.
susie_log <- function(prefix) {
    e <- tab(prefix, "susie.effects")
    e[!duplicated(e$trait), c("trait", "niter", "converged", "sigma2", "elbo", "var_y", "residual_mode", "n_active", "n_cs")]
}

# ---- T1: multiplying both traits by f leaves credible sets, PIP, alpha, LBF,
# coloc PP and the iteration count unchanged; mu scales by f, mu2 and sigma2 by
# f^2, and the ELBO shifts by -n log(f).
cs_key <- function(cs) sort(vapply(split(cs$variant, paste(cs$trait, cs$cs_id)),
                                   function(v) paste(sort(v), collapse = ","), ""))
same_fit <- function(prefix, base, f) {
    a <- tab(prefix, "susie.cs"); b <- tab(base, "susie.cs")
    if (!identical(unname(cs_key(a)), unname(cs_key(b)))) stop("credible sets differ")
    stopifnot(nrow(b) > 0)
    near_rel(a$pip, b$pip); near_rel(a$alpha, b$alpha)
    near_rel(a$cs_lbf, b$cs_lbf, 1e-4); near_rel(a$var_lbf, b$var_lbf, 1e-4)
    near_rel(a$mu / f, b$mu); near_rel(a$mu2 / f^2, b$mu2)
    la <- tab(prefix, "susie.lbf"); lb <- tab(base, "susie.lbf")
    near_rel(la$pip, lb$pip)
    cols <- grep("^lbf\\.L", names(lb), value = TRUE)
    stopifnot(identical(names(la), names(lb)))
    near_rel(unlist(la[cols]), unlist(lb[cols]), 1e-4)
    ca <- tab(prefix, "coloc"); cb <- tab(base, "coloc")
    stopifnot(nrow(ca) == nrow(cb))
    pp <- paste0("PP.H", 0:4)
    near_rel(unlist(ca[pp]), unlist(cb[pp]))
    ga <- susie_log(prefix); gb <- susie_log(base)
    stopifnot(nrow(ga) == 2, nrow(gb) == 2, ga$niter == gb$niter, ga$converged == 1, gb$converged == 1)
    near_rel(ga$sigma2 / f^2, gb$sigma2)
    near(ga$elbo + b$n[1] * log(f), gb$elbo, 1e-3)
    TRUE
}
for (std in c("std", "nostd")) {
    extra <- if (std == "nostd") "--susie-no-standardize" else character()
    base <- paste0("C_", std, "_1")
    run(base, "XC", "YC", extra)
    for (f in scales[-1]) {
        prefix <- paste0("C_", std, "_", f)
        run(prefix, paste0("XC_", f), paste0("YC_", f), extra)
        check(sprintf("T1.C.%s.x%g", std, f), same_fit(prefix, base, f))
    }
}

# Rare variants, unstandardized: the prior-variance bound is set by a rare variant.
set.seed(5150)
nr <- 2000; pr <- 200
maf_r <- exp(runif(pr, log(2e-3), log(0.5)))
hap_r <- function() {
    z <- matrix(rnorm(nr * pr), nr, pr)
    for (j in 2:pr) z[, j] <- 0.9 * z[, j - 1] + sqrt(1 - 0.9^2) * z[, j]
    sweep(z, 2, qnorm(maf_r), "<")
}
Gr <- hap_r() + hap_r()
storage.mode(Gr) <- "integer"
ac <- colSums(Gr)
j_common <- which.max(maf_r > 0.2)
j_rare <- which(ac > 0)[which.min(ac[ac > 0])]
xr <- 0.4 * as.numeric(scale(Gr[, j_common])) + 0.15 * Gr[, j_rare] / sd(Gr[, j_rare]) + rnorm(nr)
yr <- 0.3 * as.numeric(scale(Gr[, j_common])) + rnorm(nr)
idr <- write_plink1(Gr, prefix = "rare", pivar = "rare_idx")
rare_ph <- data.frame(FID = 0, IID = idr)
for (f in scales) { rare_ph[[paste0("X_", f)]] <- f * xr; rare_ph[[paste0("Y_", f)]] <- f * yr }
write_table(rare_ph, "rare_pheno")
rare_cov <- data.frame(FID = 0, IID = idr, C = rnorm(nr))
write_table(rare_cov, "rare_cov")
run("rare_1", "X_1", "Y_1", "--susie-no-standardize", region = paste0("1:1-", pr), cov = "rare_cov",
    pgen = "rare", pheno = "rare_pheno")
for (f in scales[-1]) {
    prefix <- paste0("rare_", f)
    run(prefix, paste0("X_", f), paste0("Y_", f), "--susie-no-standardize", region = paste0("1:1-", pr),
        cov = "rare_cov", pgen = "rare", pheno = "rare_pheno")
    check(sprintf("T1.rare.nostd.x%g", f), same_fit(prefix, "rare_1", f))
}

# The verifier's multimodal locus (work/verify-coloc-integration/t1.R, n = 6000,
# p = 300): at unit scale the PIP of variant 287 is 0.826; HEAD gives 5e-11 at x30.
set.seed(4242)
nm <- 6000; pm <- 300
Gm <- sim_geno(nm, pm, ar = 0.95, maf = c(0.1, 0.5))
covm <- rnorm(nm); scm <- function(j) as.numeric(scale(Gm[, j]))
e1 <- rnorm(nm); e2 <- 0.3 * e1 + sqrt(1 - 0.09) * rnorm(nm)
gx <- sqrt(0.4 / 0.6) * scm(80) + sqrt(0.006 / 0.6) * scm(200)
xm <- 2 + 0.5 * covm + gx + e1
ym <- -1 + 0.3 * covm + 0.12 * gx + 0.09 * scm(150) + e2
idm <- write_plink1(Gm, prefix = "multi", pivar = "multi_idx")
write_table(data.frame(FID = 0, IID = idm, X = xm, Y = ym, X30 = 30 * xm, Y30 = 30 * ym), "multi_pheno")
write_table(data.frame(FID = 0, IID = idm, C = covm), "multi_cov")
run("multi_1", "X", "Y", region = paste0("1:1-", pm), cov = "multi_cov", pgen = "multi", pheno = "multi_pheno")
pip287 <- function(prefix) { l <- tab(prefix, "susie.lbf"); l$pip[l$trait %in% c("X", "X30") & l$variant == "1:287:A:C"] }
if (abs(pip287("multi_1") - 0.826) > 0.01) {
    skip_check("T1.multimodal.x30", sprintf("fixture changed (unit-scale PIP %.4g, expected 0.826)", pip287("multi_1")))
} else {
    run("multi_30", "X30", "Y30", region = paste0("1:1-", pm), cov = "multi_cov", pgen = "multi", pheno = "multi_pheno")
    check("T1.multimodal.x30", {
        a <- pip287("multi_30"); b <- pip287("multi_1")
        if (abs(a - b) > 1e-5) stop(sprintf("PIP(287) %.6g at x30 vs %.6g at x1", a, b))
        TRUE
    })
}

# ---- T2 (package-free part): the ELBO after k sweeps, read from runs capped at k
# sweeps, never decreases, and the capped run at the final sweep is the full fit.
elbo_path <- function(base, ...) {
    full <- susie_log(base); K <- max(full$niter)
    e <- sapply(seq_len(K), function(k) {
        run(paste0(base, "_it", k), ..., extra = c("--susie-max-iter", k))
        susie_log(paste0(base, "_it", k))$elbo
    })
    for (t in 1:2) {
        path <- e[t, seq_len(full$niter[t])]
        if (any(diff(path) < -1e-6)) stop(sprintf("ELBO of %s decreases: %s", full$trait[t], paste(path, collapse = " ")))
        near(path[full$niter[t]], full$elbo[t], 1e-6)
    }
    TRUE
}
check("T2.elbo_monotone.C", elbo_path("C_std_1", "XC", "YC"))
check("T2.elbo_monotone.multimodal",
      elbo_path("multi_1", "X", "Y", region = paste0("1:1-", pm), cov = "multi_cov", pgen = "multi", pheno = "multi_pheno"))

# ---- T6: with LOCO predictions that carry a covariate component, SuSiE and coloc
# equal a run on the phenotype R has already adjusted and projected:
# r - scale_Y * resid(pred ~ cov), r = resid(y ~ cov), scale_Y^2 = r'r / (n - 2).
set.seed(606)
ok6 <- complete.cases(S$C$x, S$C$y)
Q6 <- qr(cbind(1, covar[ok6]))
loco_ph <- data.frame(FID = 0, IID = ph$IID, X = NA_real_, Y = NA_real_)
for (t in 1:2) {
    pred <- 0.6 * covar + 0.3 * rnorm(n)
    writeLines(c(paste(c("FID_IID", paste0("0_", ph$IID)), collapse = " "),
                 paste(c("1", format(pred, digits = 15)), collapse = " ")), paste0("t", t, ".loco"))
    r <- qr.resid(Q6, S$C[[t]][ok6])
    loco_ph[ok6, 2 + t] <- r - sqrt(sum(r^2) / (sum(ok6) - 2)) * qr.resid(Q6, pred[ok6])
}
write_table(loco_ph, "loco_pheno")
run("loco", "XC", "YC", c("--loco1", "t1.loco", "--loco2", "t2.loco"))
run("loco_ref", "X", "Y", pheno = "loco_pheno")
check("T6.loco_projected", {
    a <- tab("loco", "susie.cs"); b <- tab("loco_ref", "susie.cs")
    a$trait <- sub("C$", "", a$trait)
    if (!identical(unname(cs_key(a)), unname(cs_key(b)))) stop("credible sets differ")
    stopifnot(nrow(b) > 0)
    for (v in c("pip", "alpha", "cs_lbf", "var_lbf", "mu", "mu2")) near_rel(a[[v]], b[[v]])
    la <- tab("loco", "susie.lbf"); lb <- tab("loco_ref", "susie.lbf")
    cols <- c("pip", grep("^lbf\\.L", names(lb), value = TRUE))
    near_rel(unlist(la[cols]), unlist(lb[cols]))
    pp <- paste0("PP.H", 0:4)
    near_rel(unlist(tab("loco", "coloc")[pp]), unlist(tab("loco_ref", "coloc")[pp]))
    ga <- susie_log("loco"); gb <- susie_log("loco_ref")
    stopifnot(ga$niter == gb$niter)
    near_rel(ga$sigma2, gb$sigma2); near(ga$elbo, gb$elbo, 1e-5)
    TRUE
})

# ---- R1: single-trait region-assoc --susie shares the optimizer: same scale invariance.
run_single <- function(prefix, trait, extra = character()) {
    log <- paste0(prefix, ".log")
    s <- system2(exe, c("region-assoc", "--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz",
                        "--pheno", "pheno", "--cov", "cov", "--region", paste0("1:1-", p), "--traits", trait,
                        "--susie", "--output-lbf", extra, "--out", prefix), stdout = log, stderr = log)
    if (s != 0) stop(paste(c(sprintf("exit status %d", s), readLines(log)), collapse = "\n"))
}
run_single("ra_1", "XC")
for (f in scales[-1]) {
    prefix <- paste0("ra_", f)
    run_single(prefix, paste0("XC_", f))
    check(sprintf("R1.region_assoc.x%g", f), {
        a <- tab(prefix, "susie.cs"); b <- tab("ra_1", "susie.cs")
        a$trait <- b$trait
        if (!identical(unname(cs_key(a)), unname(cs_key(b)))) stop("credible sets differ")
        stopifnot(nrow(b) > 0)
        near_rel(a$pip, b$pip); near_rel(a$alpha, b$alpha); near_rel(a$cs_lbf, b$cs_lbf, 1e-4)
        near_rel(a$mu / f, b$mu); near_rel(a$mu2 / f^2, b$mu2)
        la <- tab(prefix, "susie.lbf"); lb <- tab("ra_1", "susie.lbf")
        cols <- grep("^lbf\\.L", names(lb), value = TRUE)
        near_rel(la$pip, lb$pip); near_rel(unlist(la[cols]), unlist(lb[cols]), 1e-4)
        TRUE
    })
}
check("R1.region_assoc.twotraits", {
    a <- tab("ra_1", "susie.lbf"); b <- tab("C_std_1", "susie.lbf"); b <- b[b$trait == "XC", ]
    near_rel(a$pip, b$pip, 1e-4, 1e-3)   # region-assoc keeps its own --susie-tol default
    TRUE
})

# ---- T4: coloc rows against the coloc formulas (refs/coloc/R/claudia.R).
logsum <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
logdiff <- function(x, y) { m <- max(x, y); m + log(max(exp(x - m) - exp(y - m), 0)) }
lsums <- function(l1, l2) c(H1 = logsum(l1), H2 = logsum(l2),
                            H3 = logdiff(logsum(l1) + logsum(l2), logsum(l1 + l2)), H4 = logsum(l1 + l2))
pp_from <- function(ls) { a <- c(0, log(p1) + ls[1], log(p2) + ls[2], log(p1) + log(p2) + ls[3], log(p12) + ls[4])
                          exp(a - logsum(a)) }
# Single-signal ABF of every variant from Wald statistics, as coloc.abf (quant, sdY).
labf <- function(beta, se, sdY, w = 0.15) { r <- (w * sdY)^2 / ((w * sdY)^2 + se^2); 0.5 * (log(1 - r) + r * (beta / se)^2) }
# Wald beta, se and sdY of both traits on the covariate-adjusted data, and the p x 2 log ABF.
wald_data <- function(sname, w = 0.15) {
    x <- S[[sname]]$x; y <- S[[sname]]$y; ok <- complete.cases(x, y)
    Q <- qr(cbind(1, covar[ok])); r <- qr.resid(Q, cbind(x[ok], y[ok])); g <- qr.resid(Q, G[ok, ] * 1.0)
    df <- sum(ok) - 3
    d <- lapply(1:2, function(t) {
        b <- colSums(g * r[, t]) / colSums(g^2)
        se <- sqrt((sum(r[, t]^2) - b^2 * colSums(g^2)) / df / colSums(g^2))
        list(beta = b, se = se, sdY = sqrt(sum(r[, t]^2) / (sum(ok) - 1)), N = sum(ok))
    })
    d$labf <- sapply(d, function(v) labf(v$beta, v$se, v$sdY, w))
    d
}
abf_data <- function(sname, w = 0.15) { l <- wald_data(sname, w)$labf; pp_from(lsums(l[, 1], l[, 2])) }
# The fixtures carry the evidence the abf rows must report.
check("T4.fixture", { e <- abf_data("E"); d <- abf_data("D")
                      if (!(e[5] > 0.9 && d[2] > 0.9)) stop(sprintf("E PP.H4 %.3g, D PP.H1 %.3g", e[5], d[2])); TRUE })
abf_opt <- if (has_option(exe, "--coloc-abf")) c("--coloc-abf", "always") else character()
for (s in c("C", "D", "E")) run(paste0("T4_", s), paste0("X", s), paste0("Y", s), abf_opt)
run("T4_C_swap", "YC", "XC", abf_opt)
run("T4_E_score", "XE", "YE", c(abf_opt, "--score"))
susie_rows <- function(d) if ("method" %in% names(d)) d[d$method == "susie", , drop = FALSE] else d
check("T4.susie_rows", {
    co <- susie_rows(tab("T4_C", "coloc")); lbf <- tab("T4_C", "susie.lbf")
    stopifnot(nrow(co) > 0)
    for (i in seq_len(nrow(co))) {
        l1 <- lbf[[paste0("lbf.L", co$idx1[i])]][lbf$trait == "XC"]
        l2 <- lbf[[paste0("lbf.L", co$idx2[i])]][lbf$trait == "YC"]
        near_rel(unlist(co[i, paste0("PP.H", 0:4)]), pp_from(lsums(l1, l2)))
    }
    TRUE
})
check("T4.swap", {
    a <- susie_rows(tab("T4_C", "coloc")); b <- susie_rows(tab("T4_C_swap", "coloc"))
    b <- b[order(b$idx2, b$idx1), ]; a <- a[order(a$idx1, a$idx2), ]
    stopifnot(nrow(a) > 0, nrow(a) == nrow(b), all(a$idx1 == b$idx2), all(a$idx2 == b$idx1))
    near_rel(c(a$PP.H0, a$PP.H1, a$PP.H2, a$PP.H3, a$PP.H4), c(b$PP.H0, b$PP.H2, b$PP.H1, b$PP.H3, b$PP.H4))
    TRUE
})
check("T4.lsum", {
    co <- tab("T4_C", "coloc")
    for (i in seq_len(nrow(co)))
        near_rel(unlist(co[i, paste0("PP.H", 0:4)]), pp_from(unlist(co[i, paste0("lsum.H", 1:4)])))
    nrow(co) > 0
})
abf_row <- function(prefix) {
    co <- tab(prefix, "coloc")
    if (!"method" %in% names(co) || sum(co$method == "abf") != 1) stop("no single abf row")
    co[co$method == "abf", ]
}
check("T4.abf_rows", {
    for (s in c("C", "D", "E")) near_rel(unlist(abf_row(paste0("T4_", s))[paste0("PP.H", 0:4)]), abf_data(s))
    TRUE
})
check("T4.E_abf_H4", abf_row("T4_E")$PP.H4 > 0.9)
check("T4.D_abf_H1", abf_row("T4_D")$PP.H1 > 0.9)
check("T4.abf_score", {
    v <- c(paste0("PP.H", 0:4), paste0("lsum.H", 1:4))
    identical(unname(unlist(abf_row("T4_E")[v])), unname(unlist(abf_row("T4_E_score")[v])))
})
vid <- paste0("1:", seq_len(p), ":A:C")
L0 <- 10
run("small", "XC", "YC", region = "1:1-4")
# A coloc row against the formulas; a side without a credible set uses the R log ABF.
row_pp <- function(co, i, prefix, sname, w = 0.15) {
    lbf <- tab(prefix, "susie.lbf"); l <- wald_data(sname, w)$labf
    tr <- unique(lbf$trait)
    l1 <- if (is.na(co$idx1[i])) l[, 1] else lbf[[paste0("lbf.L", co$idx1[i])]][lbf$trait == tr[1]]
    l2 <- if (is.na(co$idx2[i])) l[, 2] else lbf[[paste0("lbf.L", co$idx2[i])]][lbf$trait == tr[2]]
    list(l1 = l1, l2 = l2, pp = pp_from(lsums(l1, l2)))
}

# ---- T7: --coloc-abf modes, mixed rows, the per-variant file, option checks.
for (m in c("fallback", "never")) for (s in c("C", "D"))
    run(paste0("T7_", s, "_", m), paste0("X", s), paste0("Y", s), c("--coloc-abf", m))
check("T7.fixture", { e <- susie_log("T4_D"); e$n_cs[1] > 0 && e$n_cs[2] == 0 && all(susie_log("T4_C")$n_cs > 0) })
check("T7.sets_both", {
    f <- tab("T7_C_fallback", "coloc"); a <- tab("T4_C", "coloc")
    stopifnot(nrow(f) > 0, all(f$method == "susie"), all(f$status == "ok"),
              identical(readLines(gzfile("T7_C_fallback.coloc.tsv.gz")), readLines(gzfile("T7_C_never.coloc.tsv.gz"))),
              identical(readLines(gzfile("T7_C_fallback.coloc.snp.tsv.gz")), readLines(gzfile("T7_C_never.coloc.snp.tsv.gz"))),
              nrow(a) == nrow(f) + 1, identical(a$method, c(f$method, "abf")))
    isTRUE(all.equal(a[seq_len(nrow(f)), ], f, check.attributes = FALSE))
})
check("T7.mixed", {
    f <- tab("T7_D_fallback", "coloc"); e <- susie_log("T4_D")
    stopifnot(identical(f$method, c(rep("mixed", e$n_cs[1]), "abf")), all(f$status == "ok"),
              all(f$n_cs1 == e$n_cs[1]), all(f$n_cs2 == 0), all(is.na(f$cs2)), all(is.na(f$idx2)),
              all(is.na(f$n_shared)), !anyNA(f$idx1[f$method == "mixed"]), is.na(f$idx1[f$method == "abf"]),
              identical(readLines(gzfile("T7_D_fallback.coloc.tsv.gz")), readLines(gzfile("T4_D.coloc.tsv.gz"))))
    for (i in seq_len(nrow(f))) near_rel(unlist(f[i, paste0("PP.H", 0:4)]), row_pp(f, i, "T7_D_fallback", "D")$pp)
    TRUE
})
check("T7.never_none", {
    f <- tab("T7_D_never", "coloc")
    stopifnot(nrow(f) == 1, f$method == "none", f$status == "no_credible_set", f$nsnps == p, f$n_cs2 == 0,
              all(is.na(unlist(f[c(paste0("PP.H", 0:4), paste0("lsum.H", 1:4), "cs1", "idx1", "hit1")]))),
              length(readLines(gzfile("T7_D_never.coloc.snp.tsv.gz"))) == 1)
    TRUE
})
check("T7.snp_long", {
    for (prefix in c("T4_C", "T4_D")) {
        co <- tab(prefix, "coloc"); sn <- tab(prefix, "coloc.snp")
        stopifnot(identical(names(sn), c("variant", "method", "cs1", "cs2", "idx1", "idx2", "lbf1", "lbf2", "SNP.PP.H4")),
                  nrow(sn) == nrow(co) * p)
        for (i in seq_len(nrow(co))) {
            b <- sn[(i - 1) * p + seq_len(p), ]; r <- row_pp(co, i, prefix, sub("T4_", "", prefix))
            stopifnot(identical(b$variant, vid), all(b$method == co$method[i]),
                      identical(b$idx1[1], co$idx1[i]), identical(b$idx2[1], co$idx2[i]))
            near_rel(b$lbf1, r$l1); near_rel(b$lbf2, r$l2)
            near_rel(b$SNP.PP.H4, exp(r$l1 + r$l2 - logsum(r$l1 + r$l2)))
            stopifnot(co$hit1[i] == vid[which.max(r$l1)], co$hit2[i] == vid[which.max(r$l2)])
        }
    }
    TRUE
})
check("T7.prior_columns", {
    co <- tab("T4_C", "coloc")
    near_rel(co$p1, rep(p1, nrow(co)), 0); near_rel(co$p2, rep(p2, nrow(co)), 0); near_rel(co$p12, rep(p12, nrow(co)), 0)
    near_rel(co$prior_odds.H4_H3, rep(p12 / ((p - 1) * p1 * p2), nrow(co)), 0)
    near_rel(co$prior_odds.H4_H1, rep(p12 / p1, nrow(co)), 0)
    TRUE
})
check("T7.prior_sd", {
    run("T7_E_w", "XE", "YE", c("--coloc-abf", "always", "--coloc-abf-prior-sd", "0.3"))
    a <- unlist(abf_row("T7_E_w")[paste0("PP.H", 0:4)])
    near_rel(a, abf_data("E", 0.3))
    max(abs(a - unlist(abf_row("T4_E")[paste0("PP.H", 0:4)]))) > 1e-4
})
check("T7.prior_notice", {
    run("T7_prior", "XC", "YC", c("--coloc-p1", "2e-3", "--coloc-p2", "2e-3"))
    msg <- function(prefix) grep("priors of H1-H4 sum to more than 1", readLines(paste0(prefix, ".log")), value = TRUE)
    want <- p * p12 / (p * p12 + p * (p - 1) * 4e-6)
    stopifnot(length(msg("T4_C")) == 0, length(msg("T7_prior")) == 1,
              grepl(sprintf("= %.3g", want), msg("T7_prior"), fixed = TRUE))
    co <- tab("T7_prior", "coloc")   # priors are used as given
    near_rel(co$p1, rep(2e-3, nrow(co)), 0)
    TRUE
})
check("T7.not_converged", {
    run("T7_C_it1", "XC", "YC", c("--coloc-abf", "always", "--susie-max-iter", "1"))
    co <- tab("T7_C_it1", "coloc"); e <- susie_log("T7_C_it1")
    fit <- co$method %in% c("susie", "mixed")   # rows that use a SuSiE fit
    stopifnot(all(e$converged == 0), any(fit), all(co$status[fit] == "susie_not_converged"),
              co$status[co$method == "abf"] == "ok")
    # the abf row does not use the SuSiE fits
    identical(unlist(abf_row("T7_C_it1")[paste0("PP.H", 0:4)]), unlist(abf_row("T4_C")[paste0("PP.H", 0:4)]))
})
check("T7.bad_values", {
    bad <- list(c("--coloc-abf", "sometimes"), c("--coloc-abf-prior-sd", "0"), c("--susie-residual", "fixed"),
                c("--coloc-p1", "0.6", "--coloc-p2", "0.5"), c("--susie-max-iter", "0"), c("--susie-tol", "0"),
                c("--susie-tol", "-1"), c("--susie-coverage", "2"), c("--susie-min-abs-corr", "2"))
    for (i in seq_along(bad)) {
        prefix <- paste0("T7_bad", i)
        s <- suppressWarnings(run_twotraits(exe, prefix, c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz",
                 "--pheno", "pheno", "--cov", "cov", "--region", "1:1-50", "--trait1", "XC", "--trait2", "YC",
                 "--susie", "--coloc", bad[[i]]), ok = FALSE))
        if (!any(grepl(bad[[i]][1], readLines(paste0(prefix, ".log")), fixed = TRUE))) stop(paste(bad[[i]], collapse = " "))
        if (length(Sys.glob(paste0(prefix, ".*.gz")))) stop(paste("output written for", paste(bad[[i]], collapse = " ")))
    }
    TRUE
})

# ---- T3: --susie-residual total fixes the residual variance at the sample variance
# of the adjusted trait; the per-effect file records the fit.
T3_opt <- c("--susie-residual", "total", "--susie-tol", "1e-8")   # tight, for the susieR comparison
run("T3_C", "XC", "YC", T3_opt)
check("T3.total", {
    a <- susie_log("T3_C"); b <- susie_log("C_std_1"); w <- wald_data("C")
    stopifnot(all(a$residual_mode == "total"), all(b$residual_mode == "estimate"), all(a$converged == 1))
    near_rel(a$sigma2, a$var_y, 0, 1e-7)
    near_rel(a$var_y, c(w[[1]]$sdY, w[[2]]$sdY)^2, 0, 1e-6); near_rel(b$var_y, a$var_y, 0, 1e-7)
    ea <- tab("T3_C", "susie.effects"); eb <- tab("C_std_1", "susie.effects")
    # a larger noise variance lowers the evidence of the lead effect
    stopifnot(all(b$sigma2 < b$var_y), max(ea$effect_lbf[ea$trait == "XC"]) < max(eb$effect_lbf[eb$trait == "XC"]))
    TRUE
})
check("T3.effects_file", {
    for (prefix in c("C_std_1", "T3_C", "T4_D", "small")) {
        e <- tab(prefix, "susie.effects"); cs <- tab(prefix, "susie.cs"); lbf <- tab(prefix, "susie.lbf")
        pv <- if (prefix == "small") 4 else p
        for (tr in unique(e$trait)) {
            x <- e[e$trait == tr, ]; k <- cs[cs$trait == tr, ]
            stopifnot(nrow(x) == min(L0, pv), identical(x$signal_id, seq_len(nrow(x))), all(x$n_region_vars == pv),
                      all(x$n_usable == pv), all(x$status %in% c("inactive", "low_purity", "duplicate", "reported")),
                      all(x$n_cs == sum(x$status == "reported")), all(x$n_cs == length(unique(k$cs_id))),
                      all(x$n_active == sum(x$status != "inactive")), all(is.na(x$cs_id) == (x$status != "reported")),
                      all(is.na(x$lead_variant) == (x$status == "inactive")), all(x$n == k$n[1] | !nrow(k)),
                      length(unique(x$niter)) == 1, length(unique(x$elbo)) == 1)
            rep_rows <- x[x$status == "reported", ]
            for (i in seq_len(nrow(rep_rows))) {
                m <- k[k$cs_id == rep_rows$cs_id[i], ]
                stopifnot(nrow(m) == rep_rows$candidate_set_size[i], rep_rows$lead_variant[i] %in% m$variant,
                          rep_rows$min_abs_ld[i] >= 0.5, rep_rows$coverage[i] >= 0.95)
                near_rel(rep(rep_rows$effect_lbf[i], nrow(m)), m$cs_lbf)
                near_rel(rep_rows$lead_alpha[i], max(m$alpha))
            }
            # inactive effects with prior variance exactly 0 have log BF 0 everywhere
            for (l in x$signal_id[x$prior_variance == 0])
                stopifnot(all(lbf[[paste0("lbf.L", l)]][lbf$trait == tr] == 0), x$effect_lbf[l] == 0)
        }
    }
    TRUE
})

# ---- T5: LBF width and schema.
L <- 10
run("empty", "XC", "YC", region = "1:1000-1100")
run("unusable", "XC", "YC", region = "1:90-110", cov = "cov_g95")
check("T5.constant_fields", {
    for (prefix in c("T4_C", "T4_D", "T7_D_never", "small", "empty", "unusable"))
        for (what in c("assoc", "susie.cs", "susie.lbf", "susie.effects", "coloc", "coloc.snp")) {
            k <- field_counts(paste0(prefix, ".", what, ".tsv.gz"))
            if (length(unique(k)) != 1) stop(sprintf("%s.%s: field counts %s", prefix, what, paste(unique(k), collapse = "/")))
        }
    TRUE
})
check("T5.lbf_width", {
    l <- tab("small", "susie.lbf")
    stopifnot(identical(grep("^lbf\\.L", names(l), value = TRUE), paste0("lbf.L", 1:L)),
              all(is.na(unlist(l[paste0("lbf.L", 5:L)]))))
    TRUE
})
check("T5.lbf_header_empty", identical(readLines(gzfile("empty.susie.lbf.tsv.gz")),
                                       readLines(gzfile("T4_C.susie.lbf.tsv.gz"), n = 1)))
check("T5.unusable_na", {
    l <- tab("unusable", "susie.lbf"); row <- l[l$variant == "1:95:A:C", ]
    stopifnot(nrow(row) == 2, all(is.na(row$pip)), all(is.na(unlist(row[grep("^lbf\\.L", names(l))]))))
    co <- tab("unusable", "coloc")
    stopifnot(nrow(co) > 0, all(co$nsnps == 20))
    TRUE
})
# A region without usable variants is skipped: every SuSiE / coloc table is its header line.
check("T5.empty_header_only", {
    for (what in c("susie.cs", "susie.effects", "coloc", "coloc.snp"))
        if (!identical(readLines(gzfile(paste0("empty.", what, ".tsv.gz"))),
                       readLines(gzfile(paste0("T4_C.", what, ".tsv.gz")), n = 1))) stop(what)
    TRUE
})
check("T5.unusable_effects", {
    e <- tab("unusable", "susie.effects"); sn <- tab("unusable", "coloc.snp")
    all(e$n_region_vars == 21) && all(e$n_usable == 20) && !("1:95:A:C" %in% sn$variant)
})

# ---- T2 (--reference): susieR::susie on the residualized data with this command's
# defaults. qpgen's ELBO is never lower; where the two reach the same optimum the
# sweep count, sigma2, credible sets, PIP and the LBF of set effects agree.
if (args$reference) {
    if (!length(.qp$failed) && !length(.qp$xpassed)) need("susieR", min_version = "0.16")
    if (requireNamespace("susieR", quietly = TRUE)) {
        # n < p: the individual-level branch of the fit
        set.seed(7007)
        nw <- 250; pw <- 300
        Gw <- sim_geno(nw, pw, ar = 0.9, maf = c(0.1, 0.5))
        cw <- rnorm(nw); sw <- function(j) as.numeric(scale(Gw[, j]))
        xw <- 0.5 * cw + 0.45 * sw(60) + 0.3 * sw(200) + rnorm(nw)
        yw <- 0.35 * sw(60) + rnorm(nw)
        idw <- write_plink1(Gw, prefix = "wide", pivar = "wide_idx")
        write_table(data.frame(FID = 0, IID = idw, X = xw, Y = yw), "wide_pheno")
        write_table(data.frame(FID = 0, IID = idw, C = cw), "wide_cov")
        run("wide", "X", "Y", region = paste0("1:1-", pw), cov = "wide_cov", pgen = "wide", pheno = "wide_pheno")
        run("D_std", "XD", "YD")
        ref_fit <- function(id, prefix, G, cv, x, y, standardize = TRUE, total = FALSE) {
            ok <- complete.cases(x, y); Q <- qr(cbind(1, cv[ok]))
            Xr <- qr.resid(Q, G[ok, ] * 1.0); Y <- qr.resid(Q, cbind(x, y)[ok, ])
            lg <- susie_log(prefix); lbf <- tab(prefix, "susie.lbf"); cs <- tab(prefix, "susie.cs")
            vid <- paste0("1:", seq_len(ncol(G)), ":A:C")
            eff <- tab(prefix, "susie.effects")
            for (t in 1:2) check(sprintf("%s.%s.trait%d", if (total) "T3" else "T2", id, t), {
                r <- suppressMessages(susieR::susie(Xr, Y[, t], L = 10, standardize = standardize,
                                                    estimate_residual_variance = !total, tol = if (total) 1e-8 else 1e-4,
                                                    max_iter = 1000))
                e <- utils::tail(r$elbo, 1); same <- abs(lg$elbo[t] - e) < 1e-3
                cat(sprintf("  %s trait %d: ELBO %.4f / susieR %.4f, sweeps %d / %d, sets %d / %d%s\n", id, t,
                            lg$elbo[t], e, lg$niter[t], r$niter, length(unique(cs$cs_id[cs$trait == lg$trait[t]])),
                            length(r$sets$cs), if (same) "" else " (different optimum)"))
                if (lg$elbo[t] < e - 1e-3) stop("ELBO below susieR's")
                if (same) {
                    # susieR starts from var(y) with n - 1, this code with n: a fit with
                    # no effect can stop one sweep earlier
                    stopifnot(abs(lg$niter[t] - r$niter) <= (max(r$V) == 0 || total))
                    near_rel(lg$sigma2[t], r$sigma2, 0, if (total) 1e-6 else 1e-4)
                    if (total) near_rel(r$sigma2, var(Y[, t]), 0, 1e-12)
                    # per-effect file: prior variance, effect LBF and set status
                    ef <- eff[eff$trait == lg$trait[t], ]
                    stopifnot(nrow(ef) == length(r$V), identical(sort(ef$signal_id[ef$status == "reported"]),
                                                                 sort(as.integer(r$sets$cs_index))))
                    act <- ef$status != "inactive"
                    near_rel(ef$prior_variance[act], r$V[act], 1e-12, 1e-4); near_rel(ef$effect_lbf[act], r$lbf[act], 1e-3)
                    stopifnot(all(r$V[!act] <= 1e-9 * var(Y[, t]) * (if (standardize) 1 else 100)))
                    rows <- lbf[lbf$trait == lg$trait[t], ]
                    stopifnot(identical(rows$variant, vid))
                    near_rel(rows$pip, unname(r$pip), if (total) 1e-6 else 1e-5)
                    mine <- cs[cs$trait == lg$trait[t], ]
                    theirs <- sort(vapply(r$sets$cs, function(v) paste(sort(vid[v]), collapse = ","), ""))
                    if (!identical(unname(cs_key(mine)), unname(theirs))) stop("credible sets differ")
                    for (l in r$sets$cs_index)
                        near_rel(rows[[paste0("lbf.L", l)]], r$lbf_variable[l, ], 1e-3)
                }
                TRUE
            })
        }
        ref_fit("C.std", "C_std_1", G, covar, S$C$x, S$C$y)
        ref_fit("C.nostd", "C_nostd_1", G, covar, S$C$x, S$C$y, standardize = FALSE)
        ref_fit("D.std", "D_std", G, covar, S$D$x, S$D$y)
        ref_fit("rare.nostd", "rare_1", Gr, rare_cov$C, xr, yr, standardize = FALSE)
        ref_fit("multimodal", "multi_1", Gm, covm, xm, ym)
        ref_fit("wide", "wide", Gw, cw, xw, yw)
        # T3: residual variance fixed at var(y), as susie(estimate_residual_variance = FALSE).
        # Both run at tolerance 1e-8: at 1e-4 a fit whose ELBO change is at the tolerance
        # (C trait 2, 7.9e-5 at sweep 3) stops one sweep apart and the LBF differ by 1e-3.
        run("T3_C_nostd", "XC", "YC", c(T3_opt, "--susie-no-standardize"))
        run("T3_multi", "X", "Y", T3_opt, region = paste0("1:1-", pm), cov = "multi_cov",
            pgen = "multi", pheno = "multi_pheno")
        run("T3_wide", "X", "Y", T3_opt, region = paste0("1:1-", pw), cov = "wide_cov",
            pgen = "wide", pheno = "wide_pheno")
        ref_fit("C.std", "T3_C", G, covar, S$C$x, S$C$y, total = TRUE)
        ref_fit("C.nostd", "T3_C_nostd", G, covar, S$C$x, S$C$y, standardize = FALSE, total = TRUE)
        ref_fit("multimodal", "T3_multi", Gm, covm, xm, ym, total = TRUE)
        ref_fit("wide", "T3_wide", Gw, cw, xw, yw, total = TRUE)
    }
    # T4 (reference part): the coloc package. abf rows against coloc.abf on full-precision
    # Wald statistics; susie and mixed rows against coloc.bf_bf on the printed SuSiE LBF.
    if (!length(.qp$failed) && !length(.qp$xpassed)) need("coloc")
    if (requireNamespace("coloc", quietly = TRUE)) {
        pp <- paste0("PP.H", 0:4)
        ds <- function(v) list(beta = setNames(v$beta, vid), varbeta = setNames(v$se^2, vid), snp = vid,
                               type = "quant", sdY = v$sdY, N = v$N)
        for (s in c("C", "D", "E")) check(paste0("T4.coloc_abf.", s), {
            w <- wald_data(s)
            r <- suppressWarnings(suppressMessages(invisible(utils::capture.output(
                ref <- coloc::coloc.abf(ds(w[[1]]), ds(w[[2]]), p1 = p1, p2 = p2, p12 = p12)))))
            mine <- unlist(abf_row(paste0("T4_", s))[pp]); theirs <- unname(ref$summary[paste0(pp, ".abf")])
            cat(sprintf("  coloc.abf %s: max |PP difference| %.2e (PP.H4 %.6g / %.6g)\n", s, max(abs(mine - theirs)),
                        mine[5], theirs[5]))
            stopifnot(ref$summary["nsnps"] == p)
            near(unname(mine), theirs, 1e-6)
            TRUE
        })
        for (s in c("C", "D")) check(paste0("T4.coloc_bf_bf.", s), {
            prefix <- paste0("T4_", s); co <- tab(prefix, "coloc"); co <- co[co$method %in% c("susie", "mixed"), ]
            stopifnot(nrow(co) > 0)
            worst <- 0
            for (i in seq_len(nrow(co))) {
                r <- row_pp(co, i, prefix, s)
                ref <- coloc::coloc.bf_bf(setNames(r$l1, vid), setNames(r$l2, vid), p1 = p1, p2 = p2, p12 = p12,
                                          trim_by_posterior = FALSE)$summary
                theirs <- unlist(as.data.frame(ref)[1, paste0(pp, ".abf")]); mine <- unlist(co[i, pp])
                worst <- max(worst, abs(mine - theirs))
                near_rel(unname(mine), unname(theirs))
                stopifnot(co$hit1[i] == ref$hit1, co$hit2[i] == ref$hit2)
            }
            cat(sprintf("  coloc.bf_bf %s: %d %s row(s), max |PP difference| %.2e\n", s, nrow(co),
                        paste(unique(co$method), collapse = "/"), worst))
            TRUE
        })
    }
}
finish_checks("susie_coloc")
