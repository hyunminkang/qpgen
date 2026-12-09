# Rscript --vanilla tests/mvsusie_scenarios.R bin/qpgentools
# mvSuSiE regression scenarios with fixed seeds (chosen after the implementation; the
# observed values are in the comments):
#   a  two causal variants in LD (r about 0.8), one per trait: the default start merges
#      them into one 'shared' signal, the start from the SuSiE credible sets separates them
#   b  one shared causal variant: both starts give the same shared signal
#   c  secondary signal behind a strong primary: found with the estimated residual
#      covariance, lost with the total covariance
#   d  a custom prior multiplied by 1e-8 or 1e8 gives the same fit
#   e  null region: diffuse leftover signals are in pip_any_all but not in pip_any
source(file.path(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
source(file.path(qp_tests_dir(), "testlib", "mvsusie_ref.R"))
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
test_workdir("mvsusie-scenarios-")

fit <- function(tag, p, extra = character()) {
    run_twotraits(exe, tag, c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno",
        "--region", paste0("1:1-", p), "--trait1", "X", "--trait2", "Y", "--mvsusie", extra))
    r <- lapply(c(sig = "signals", cs = "cs", snp = "snp"), function(s) read_out(tag, paste0(".mvsusie.", s, ".tsv.gz")))
    r$sets <- lapply(split(r$cs$variant, r$cs$signal_id), sort)
    r
}
variant <- function(j) sprintf("1:%d:A:C", j)
noise <- function(n) { e <- matrix(rnorm(2 * n), n); e[, 2] <- .3 * e[, 1] + sqrt(1 - .09) * e[, 2]; e }

# ---- a, b: n = 2000, p = 50, AR(1) 0.96, allele frequency 0.3; each trait has one
# causal variant with 4% of its variance (z about 9). a: a pair with |r - 0.8| < 0.03
# (trait X at the first, trait Y at the second); b: both traits at the first of the pair.
# Seeds 701-708 for a: the default start merges 701, 702, 704 and 705 (one credible
# set, p_shared 1) and separates the other four. With the coloc prior the SuSiE start
# wins in the four merged seeds (elbo_diff_starts 5.29, 3.62, 10.34, 8.03).
pair_data <- function(seed, shared) {
    set.seed(seed)
    n <- 2000; p <- 50
    G <- sim_geno(n, p, ar = 0.96, maf = c(.3, .3)); Xs <- scale(G); R <- cor(G)
    cand <- which(abs(R - 0.8) < 0.03 & row(R) < col(R), arr.ind = TRUE)
    k <- sample(nrow(cand), 1); first <- cand[k, 1]; second <- if (shared) first else cand[k, 2]
    e <- matrix(rnorm(2 * n), n)
    x <- sqrt(.04) * Xs[, first] + e[, 1]; y <- sqrt(.04) * Xs[, second] + e[, 2]
    ids <- write_plink1(G)
    write_table(data.frame(FID = 0, IID = ids, X = x, Y = y), "pheno")
    list(G = G, Y = cbind(x, y), p = p, causal = variant(c(first, second)))
}
reported <- function(r) r$sig[r$sig$status == "reported", ]
for (seed in c(701, 702, 704, 705)) {
    d <- pair_data(seed, shared = FALSE)
    both <- fit("both", d$p, c("--mvsusie-prior", "coloc"))
    cold <- fit("cold", d$p, c("--mvsusie-prior", "coloc", "--mvsusie-start", "default"))
    id <- paste0("a.merged.", seed)
    # guards the scenario: without the second start the two variants are one shared signal
    check(paste0(id, ".default_start_merges"), {
        r <- reported(cold)
        nrow(r) == 1 && r$p_shared > 0.9 && r$lfsr_trait1 < 0.05 && r$lfsr_trait2 < 0.05 &&
            all(cold$sig$start == "default") && all(cold$sig$start_status == "default_only") &&
            all(is.na(cold$sig$elbo_susie_start)) && all(is.na(r$susie_cs_disjoint))
    })
    check(paste0(id, ".susie_start_separates"), {
        r <- reported(both)
        stopifnot(all(both$sig$start == "susie"), all(both$sig$start_status == "ok"), both$sig$elbo_diff_starts[1] > 3,
                  both$sig$n_susie_cs_trait1[1] == 1, both$sig$n_susie_cs_trait2[1] == 1)
        near(both$sig$elbo_default_start[1], cold$sig$elbo[1], 1e-6)
        near(both$sig$elbo[1], both$sig$elbo_susie_start[1], 0)
        nrow(r) == 2 && all(r$p_shared < 0.1) && all(d$causal %in% both$cs$variant) &&
            !any(vapply(both$sets, function(z) all(d$causal %in% z), TRUE))
    })
    # each joint signal is linked to the SuSiE set of both traits, and those sets are disjoint;
    # the trait without an effect at a signal has a negative lbf_trait
    check(paste0(id, ".columns"), {
        r <- reported(both)
        all(r$susie_cs_trait1 == "1") && all(r$susie_cs_trait2 == "1") && all(r$susie_cs_disjoint == 1) &&
            all(pmin(r$lbf_trait1, r$lbf_trait2) < 0) && all(pmax(r$lbf_trait1, r$lbf_trait2) > 15) &&
            all(pmax(r$lfsr_trait1, r$lfsr_trait2) > 0.5) && all(pmin(both$cs$clfsr_trait1, both$cs$clfsr_trait2) < 0.05) &&
            min(both$snp$lfsr_trait1) < 0.5 && min(both$snp$lfsr_trait2) < 0.5
    })
    if (seed != 701) next
    # The same choice from the R reference, its start rebuilt from the SuSiE table.
    check("a.merged.701.reference", {
        tight <- c("--mvsusie-prior", "coloc", "--susie", "--susie-tol", "1e-8")
        ref_run <- fit("ref", d$p, tight)
        suff <- mvs_suff(d$G, d$Y)
        pat <- mvs_patterns(read_out("ref", ".mvsusie.prior.tsv.gz"))
        sets <- mvs_susie_sets(read_out("ref", ".susie.cs.tsv.gz"), variant(seq_len(d$p)), c("X", "Y"), suff$trait_sd)
        cold_ref <- mvs_fit(suff, pat$U, pat$w, est_resid = "full", tol = 1e-8)
        warm_ref <- mvs_fit(suff, pat$U, pat$w, est_resid = "full", tol = 1e-8, init = mvs_susie_start(sets, d$p))
        stopifnot(all(ref_run$sig$start == "susie"), sum(warm_ref$V > 1e-9) == sum(ref_run$sig$status != "inactive"),
                  tail(warm_ref$elbo, 1) > tail(cold_ref$elbo, 1) + 3)
        near(ref_run$sig$elbo_default_start[1], tail(cold_ref$elbo, 1), 1e-5)
        near(ref_run$sig$elbo_susie_start[1], tail(warm_ref$elbo, 1), 1e-5)
        near(sort(ref_run$sig$prior_variance), sort(warm_ref$V), 1e-6)
        near(ref_run$snp$pip_any, warm_ref$pip_any, 1e-6)
        near(c(ref_run$snp$lfsr_trait1, ref_run$snp$lfsr_trait2), c(warm_ref$snp_lfsr), 1e-6)
        TRUE
    })
    # Canonical prior: the second start does not help here (elbo_diff_starts -0.002);
    # the merged signal is still reported as shared, and susie_cs_disjoint marks it.
    check("a.merged.701.canonical_flagged", {
        canon <- fit("canon", d$p); r <- reported(canon)
        nrow(r) == 1 && r$p_shared > 0.9 && r$start == "default" && r$start_status == "ok" &&
            abs(r$elbo_diff_starts) < 0.1 && r$susie_cs_trait1 == "1" && r$susie_cs_trait2 == "1" && r$susie_cs_disjoint == 1
    })
    # SuSiE on unscaled genotypes gives the same start (coefficients converted by the
    # column SDs): compared after one sweep, where the start still shows.
    check("a.merged.701.no_standardize", {
        one <- c("--mvsusie-prior", "coloc", "--susie", "--mvsusie-start", "susie", "--mvsusie-max-iter", "1")
        std <- fit("std1", d$p, one); raw <- fit("raw1", d$p, c(one, "--susie-no-standardize"))
        cold1 <- fit("cold1", d$p, c(one[1:2], "--mvsusie-start", "default", "--mvsusie-max-iter", "1"))
        stopifnot(all(std$sig$start == "susie"), all(is.na(std$sig$elbo_default_start)),
                  abs(std$sig$elbo[1] - cold1$sig$elbo[1]) > 1)
        near_rel(raw$sig$prior_variance, std$sig$prior_variance, 1e-9, 1e-4)
        near(raw$sig$elbo[1], std$sig$elbo[1], 1e-3)
        # without --susie the SuSiE fits of the start follow --susie-no-standardize too
        hidden <- fit("raw1_hidden", d$p, c(setdiff(one, "--susie"), "--susie-no-standardize"))
        stopifnot(identical(hidden$sig$prior_variance, raw$sig$prior_variance), identical(hidden$sig$elbo, raw$sig$elbo),
                  identical(hidden$sig$start, raw$sig$start))
        TRUE
    })
}
# ---- b: shared control. Seeds 711 and 712: one credible set with p_shared 1 from
# either start (|elbo_diff_starts| < 1e-6); the two SuSiE sets share variants.
for (seed in c(711, 712)) {
    d <- pair_data(seed, shared = TRUE)
    both <- fit("both", d$p, c("--mvsusie-prior", "coloc"))
    cold <- fit("cold", d$p, c("--mvsusie-prior", "coloc", "--mvsusie-start", "default"))
    check(paste0("b.shared.", seed), {
        r <- reported(both)
        stopifnot(identical(both$sets, cold$sets), abs(both$sig$elbo_diff_starts[1]) < 1e-3, all(both$sig$start_status == "ok"))
        near(r$p_shared, reported(cold)$p_shared, 1e-6)
        nrow(r) == 1 && r$p_shared > 0.9 && d$causal[1] %in% both$cs$variant && r$susie_cs_trait1 == "1" &&
            r$susie_cs_trait2 == "1" && r$susie_cs_disjoint == 0 && r$lbf_trait1 > 15 && r$lbf_trait2 > 15 &&
            r$lfsr_trait1 < 0.05 && r$lfsr_trait2 < 0.05
    })
}

# ---- c: primary with 50% of the variance of trait 1 at variant 30, secondary at
# variant 90 with conditional z about 4.5; trait 2 is noise. In seeds 501-508 the
# secondary variant was in a credible set in 5 of 8 fits with 'estimate' (seeds
# 501, 504, 505, 506, 508) and in none with 'total'.
for (seed in c(501, 504, 505)) {
    set.seed(seed)
    n <- 2000; p <- 120
    G <- sim_geno(n, p, ar = 0.9); Xs <- scale(G); e <- noise(n)
    x <- sqrt(.5) * Xs[, 30] + 4.5 / sqrt(n) * sqrt(.5) * Xs[, 90] + sqrt(.5) * e[, 1]
    ids <- write_plink1(G)
    write_table(data.frame(FID = 0, IID = ids, X = x, Y = e[, 2]), "pheno")
    est <- fit("est", p)
    tot <- fit("tot", p, c("--mvsusie-residual", "total"))
    id <- paste0("c.secondary.", seed)
    check(paste0(id, ".estimate_finds"), length(est$sets) == 2 && variant(90) %in% est$cs$variant &&
          variant(30) %in% est$cs$variant && all(est$sig$residual_mode == "estimate"))
    # fitted residual variance of trait 1 near the simulated 0.5 (observed 0.491, 0.518, 0.495)
    check(paste0(id, ".residual_var"), abs(est$sig$residual_var_trait1[1] - .5) < .04 &&
          abs(est$sig$residual_var_trait2[1] - 1) < .02)
    check(paste0(id, ".total_misses"), length(tot$sets) == 1 && !variant(90) %in% tot$cs$variant &&
          all(tot$sig$residual_mode == "total") && all(tot$sig$residual_var_trait1 == 1) &&
          all(tot$sig$residual_var_trait2 == 1))

    # ---- d: the same fit from a prior file in other units (seed 501 only)
    if (seed == 501) {
        base <- read_out("est", ".mvsusie.prior.tsv.gz")
        for (unit in c(1e-8, 1e8)) {
            scaled <- base
            scaled[, c("var_trait1", "cov_12", "var_trait2")] <- scaled[, c("var_trait1", "cov_12", "var_trait2")] * unit
            write_table(scaled, "scaled.tsv")
            alt <- fit("scaled", p, c("--mvsusie-prior", "scaled.tsv"))
            id <- sprintf("d.prior_scale.%g", unit)
            check(paste0(id, ".fit"), {
                stopifnot(identical(alt$sig$status, est$sig$status), identical(alt$sig$niter, est$sig$niter),
                          identical(alt$sets, est$sets))
                near_rel(alt$sig$elbo, est$sig$elbo, 1e-7, 1e-9)
                near_rel(alt$sig$component_lbf, est$sig$component_lbf, 1e-7, 1e-9)
                for (col in c("pip_any", "pip_trait1", "pip_trait2", "pip_any_all", "mean_beta_trait1", "mean_beta_trait2"))
                    near(alt$snp[[col]], est$snp[[col]], 1e-8)
                TRUE
            })
            # prior_variance times the matrices of the prior file is the fitted prior covariance
            check(paste0(id, ".prior_variance"), near_rel(alt$sig$prior_variance * unit, est$sig$prior_variance, 1e-12, 1e-8))
        }
    }
}

# ---- e: null region, n = 1000, p = 300. Seed 603 leaves two diffuse signals
# (largest component lbf 0.0015) holding a total pip_any_all of 1.996; of seeds
# 601-606 only this one has leftover signals.
set.seed(603)
n <- 1000; p <- 300
G <- sim_geno(n, p, ar = 0.9); e <- noise(n)
ids <- write_plink1(G)
write_table(data.frame(FID = 0, IID = ids, X = e[, 1], Y = e[, 2]), "pheno")
null <- fit("null", p)
check("e.null.leftover_present", sum(null$sig$status == "low_purity") >= 1 && nrow(null$cs) == 0 &&
      max(null$sig$component_lbf) < 2 && all(null$sig$in_pip == 0))
check("e.null.pip_filtered", all(null$snp$pip_any == 0) && all(null$snp$pip_trait1 == 0) &&
      all(null$snp$pip_trait2 == 0) && all(null$snp$mean_beta_trait1 == 0) && sum(null$snp$pip_any_all) > 1)
all_signals <- fit("null_all", p, c("--mvsusie-pip-min-lbf", "0"))
check("e.null.min_lbf_0", {
    stopifnot(all(all_signals$sig$in_pip == (all_signals$sig$status != "inactive")))
    near(all_signals$snp$pip_any, null$snp$pip_any_all, 1e-10)
    near(all_signals$snp$pip_any_all, null$snp$pip_any_all, 1e-10)
    TRUE
})
finish_checks("mvsusie_scenarios")
