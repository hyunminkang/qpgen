# Rscript --vanilla tests/schema.R bin/qpgentools
# Output schema of region-assoc-twotraits: the header of every output file equals
# its golden line (tests/golden/headers/), every line of a file has the same number
# of fields whatever the region, the LBF files always have the requested number of
# lbf columns, numeric columns hold numbers or NA, and the locus file repeats what
# the method files report.
# A header change fails this test until the golden line is rewritten on purpose:
#   QPGEN_UPDATE_GOLDEN=1 Rscript --vanilla tests/schema.R bin/qpgentools
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "testlib", "fixture.R"))
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
golden_dir <- file.path(here, "golden", "headers")
update_golden <- nzchar(Sys.getenv("QPGEN_UPDATE_GOLDEN"))
test_workdir("schema-")

# Fixture: two signals of X (variants 30, 90), a slope and a direct effect on Y, and
# a covariate equal to variant 150 (loaded but unusable after adjustment).
set.seed(5201)
n <- 1200; p <- 200
G <- sim_geno(n, p, ar = 0.9, maf = c(0.1, 0.5))
sc <- function(j) as.numeric(scale(G[, j]))
e <- rnorm(n)
x <- 0.6 * sc(30) + 0.3 * sc(90) + e
y <- 0.3 * x + 0.35 * sc(60) + 0.4 * e + rnorm(n)
iid <- write_plink1(G)
write_table(data.frame(FID = 0, IID = iid, X = x, Y = y), "pheno")
write_table(data.frame(FID = 0, IID = iid, C1 = G[, 150]), "cov")

all_methods <- c("--susie", "--coloc", "--mvsusie", "--fmmr", "--output-lbf")
run <- function(prefix, extra = all_methods, region = "1:1-120", ok = TRUE)
    run_twotraits(exe, prefix, c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno",
                                 "--cov", "cov", "--region", region, "--trait1", "X", "--trait2", "Y", extra), ok = ok)
# golden name -> file suffix
files <- c(assoc = ".assoc.tsv.gz", susie.cs = ".susie.cs.tsv.gz", susie.effects = ".susie.effects.tsv.gz",
           susie.lbf = ".susie.lbf.tsv.gz", coloc = ".coloc.tsv.gz", coloc.snp = ".coloc.snp.tsv.gz",
           mvsusie.signals = ".mvsusie.signals.tsv.gz", mvsusie.cs = ".mvsusie.cs.tsv.gz", mvsusie.snp = ".mvsusie.snp.tsv.gz",
           mvsusie.prior = ".mvsusie.prior.tsv.gz", mvsusie.lbf = ".mvsusie.lbf.tsv.gz",
           mvsusie.patterns = ".mvsusie.patterns.tsv.gz",
           fmmr = ".fmmr.tsv.gz", fmmr.snp = ".fmmr.snp.tsv.gz", fmmr.cs = ".fmmr.cs.tsv.gz",
           fmmr.components = ".fmmr.components.tsv.gz", fmmr.lbf = ".fmmr.lbf.tsv.gz",
           status = ".status.tsv", locus = ".locus.tsv")
lines_of <- function(prefix, suffix) {
    path <- paste0(prefix, suffix)
    readLines(if (grepl("\\.gz$", path)) gzfile(path) else path)
}
split_fields <- function(lines) strsplit(lines, "\t", fixed = TRUE)
n_fields <- function(lines) lengths(split_fields(lines)) + grepl("\t$", lines)
table_of <- function(prefix, suffix) {
    l <- split_fields(lines_of(prefix, suffix))
    m <- if (length(l) > 1) do.call(rbind, l[-1]) else matrix(character(), 0, length(l[[1]]))
    colnames(m) <- sub("^#", "", l[[1]])
    as.data.frame(m, stringsAsFactors = FALSE, check.names = FALSE)
}
golden <- function(name, header) {
    path <- file.path(golden_dir, paste0(name, ".txt"))
    if (update_golden) {
        writeLines(header, path)
        return(TRUE)
    }
    if (!file.exists(path)) stop(sprintf("no golden header %s (QPGEN_UPDATE_GOLDEN=1 writes it)", path))
    want <- readLines(path)
    if (!identical(header, want)) {
        have <- strsplit(header, "\t", fixed = TRUE)[[1]]; ref <- strsplit(want, "\t", fixed = TRUE)[[1]]
        stop(sprintf("header of %s differs from %s: added [%s], removed [%s]%s", name, path,
                     paste(setdiff(have, ref), collapse = ","), paste(setdiff(ref, have), collapse = ","),
                     if (setequal(have, ref)) " (same columns, other order)" else ""))
    }
    TRUE
}

run("full")
run("small", region = "1:148-151")   # 4 variants, 3 usable: fewer than L
run("empty", region = "1:5000-6000") # header-only method files
run("colocprior", c("--mvsusie", "--mvsusie-prior", "coloc"))
run("score", "--score")

# ---- Golden headers -----------------------------------------------------------
for (name in names(files))
    check(paste0("golden.", name), golden(name, lines_of("full", files[[name]])[1]))
# headers that depend on an option: the prior patterns and the test statistic
check("golden.mvsusie.signals.coloc-prior", golden("mvsusie.signals.coloc-prior", lines_of("colocprior", ".mvsusie.signals.tsv.gz")[1]))
check("golden.assoc.score", golden("assoc.score", lines_of("score", ".assoc.tsv.gz")[1]))
if (update_golden) {
    cat("golden headers written to", golden_dir, "\n")
    quit(save = "no", status = 0)
}
check("golden.no_stray_file", setequal(sub("\\.txt$", "", list.files(golden_dir)),
                                       c(names(files), "mvsusie.signals.coloc-prior", "assoc.score")))

# ---- The same header and field count in every region ---------------------------
check("fields.constant", {
    for (name in names(files)) {
        ref <- lines_of("full", files[[name]])
        for (prefix in c("full", "small", "empty")) {
            l <- lines_of(prefix, files[[name]])
            if (!identical(l[1], ref[1])) stop(sprintf("%s%s: header differs from the full region", prefix, files[[name]]))
            if (any(n_fields(l) != n_fields(ref[1]))) stop(sprintf("%s%s: lines with another field count", prefix, files[[name]]))
        }
    }
    # header-only method files in the empty region; one row in the status and locus files per unit / run
    stopifnot(all(sapply(setdiff(names(files), c("mvsusie.prior", "status", "locus")),
                         function(name) length(lines_of("empty", files[[name]])) == 1)),
              length(lines_of("empty", ".status.tsv")) == 8, length(lines_of("empty", ".locus.tsv")) == 2,
              length(lines_of("score", ".locus.tsv")) == 2, length(lines_of("score", ".status.tsv")) == 2)
    # the locus files of different runs concatenate under one header
    length(unique(sapply(c("full", "small", "empty", "colocprior", "score"), function(p) lines_of(p, ".locus.tsv")[1]))) == 1
})

# ---- Pattern file: one row per signal of the signals file and prior pattern -------
check("patterns.rows", {
    for (prefix in c("full", "small", "colocprior")) {
        sg <- table_of(prefix, ".mvsusie.signals.tsv.gz"); pr <- table_of(prefix, ".mvsusie.prior.tsv.gz")
        pt <- table_of(prefix, ".mvsusie.patterns.tsv.gz"); each <- rep(seq_len(nrow(sg)), each = nrow(pr))
        keys <- c("trait1", "trait2", "region", "signal_id", "status", "prior_variance", "component_lbf")
        long <- unlist(lapply(seq_len(nrow(sg)), function(l) unlist(sg[l, paste0("p_pattern.", pr$name)])), use.names = FALSE)
        stopifnot(nrow(pt) == nrow(sg) * nrow(pr), nrow(sg) >= 1, all(pt[, keys] == sg[each, keys]),
                  identical(pt$pattern, rep(pr$name, nrow(sg))), identical(pt$prior_weight, rep(pr$weight, nrow(sg))),
                  identical(pt$p_pattern, long), identical(pt$pattern_lbf == "NA", pt$status == "inactive"))
    }
    TRUE
})

# ---- LBF files: always the requested number of columns --------------------------
check("lbf.width", {
    lbf_cols <- paste0("lbf.L", 1:10)
    for (prefix in c("full", "small", "empty")) for (name in c("susie.lbf", "mvsusie.lbf", "fmmr.lbf")) {
        t <- table_of(prefix, files[[name]])
        if (!identical(grep("^lbf\\.L", names(t), value = TRUE), lbf_cols)) stop(sprintf("%s %s: lbf columns", prefix, name))
    }
    s <- table_of("small", ".susie.lbf.tsv.gz"); m <- table_of("small", ".mvsusie.lbf.tsv.gz"); f <- table_of("small", ".fmmr.lbf.tsv.gz")
    usable <- s$variant != "1:150:A:C"
    stopifnot(nrow(s) == 8, nrow(m) == 3, nrow(f) == 12,
              # SuSiE fits min(L, loaded variants) effects; unusable variants have NA in every column
              all(s[usable, lbf_cols[1:4]] != "NA"), all(s[, lbf_cols[5:10]] == "NA"), all(s[!usable, lbf_cols] == "NA"),
              # mvSuSiE and FinemappingMR fit min(L, usable variants) effects
              all(m[, lbf_cols[1:3]] != "NA"), all(m[, lbf_cols[4:10]] == "NA"),
              all(f[, lbf_cols[1:3]] != "NA"), all(f[, lbf_cols[4:10]] == "NA"))
    full <- table_of("full", ".mvsusie.lbf.tsv.gz")
    all(full[, lbf_cols] != "NA")
})
run("unequal", c("--fmmr", "--output-lbf", "--fmmr-Lx", "3", "--fmmr-Ly", "6", "--mvsusie", "--susie-L", "4"))
check("lbf.requested", {
    f <- table_of("unequal", ".fmmr.lbf.tsv.gz"); m <- table_of("unequal", ".mvsusie.lbf.tsv.gz")
    stopifnot(identical(grep("^lbf\\.L", names(f), value = TRUE), paste0("lbf.L", 1:6)),
              identical(grep("^lbf\\.L", names(m), value = TRUE), paste0("lbf.L", 1:4)),
              all(f[f$signal_type == "exposure_effect", paste0("lbf.L", 4:6)] == "NA"),
              all(f[f$signal_type == "direct_outcome_effect", paste0("lbf.L", 1:6)] != "NA"))
    run("unequal_empty", c("--fmmr", "--output-lbf", "--fmmr-Lx", "3", "--fmmr-Ly", "6", "--mvsusie", "--susie-L", "4"), region = "1:5000-6000")
    identical(lines_of("unequal_empty", ".fmmr.lbf.tsv.gz"), lines_of("unequal", ".fmmr.lbf.tsv.gz")[1]) &&
        identical(lines_of("unequal_empty", ".mvsusie.lbf.tsv.gz"), lines_of("unequal", ".mvsusie.lbf.tsv.gz")[1])
})

# ---- Numeric columns hold numbers or NA ----------------------------------------
text_columns <- c("schema", "version", "git", "region", "trait1", "trait2", "trait", "method", "unit", "status", "reason", "message",
                  "settings", "variant", "ID", "CHROM", "ALLELE0", "ALLELE1", "TEST", "REF", "ALT", "hit1", "hit2", "lead_variant",
                  "exposure", "outcome", "fit_status", "start", "start_status", "residual_mode", "flags", "se_type", "lead_variant_x",
                  "signal_type", "component", "name", "susie_cs_trait1", "susie_cs_trait2", "cs_ids", "exposure_cs_ids",
                  "direct_outcome_cs_ids", "lead_variant1", "lead_variant2", "susie_status", "coloc_status", "coloc_method",
                  "mvsusie_status", "mvsusie_start", "mvsusie_start_status", "mvsusie_residual_mode", "fmmr_residual_mode",
                  "fmmr_fwd_status", "fmmr_fwd_fit_status", "fmmr_fwd_flags", "fmmr_fwd_se_type", "fmmr_rev_status",
                  "fmmr_rev_fit_status", "fmmr_rev_flags", "fmmr_rev_se_type", "preset", "preset_overrides", "residual_variance",
                  "settings_susie", "settings_coloc", "settings_mvsusie", "settings_fmmr", "pattern")
check("numeric.columns", {
    for (prefix in c("full", "small")) for (name in names(files)) {
        t <- table_of(prefix, files[[name]])
        for (col in setdiff(names(t), text_columns)) {
            v <- t[[col]][t[[col]] != "NA"]
            # the association file keeps the format of region-assoc, which prints nan for an unusable variant
            if (name == "assoc") v <- v[!v %in% c("nan", "-nan")]
            bad <- v[is.na(suppressWarnings(as.numeric(v))) | grepl("^-?(nan|inf)", v)]
            if (length(bad)) stop(sprintf("%s%s column %s: not a number: %s", prefix, files[[name]], col, bad[1]))
        }
        if (any(t == "")) stop(sprintf("%s%s: empty field", prefix, files[[name]]))
    }
    TRUE
})

# ---- Locus file against the method files ---------------------------------------
num <- function(x) suppressWarnings(as.numeric(x))
same_text <- function(a, b) identical(as.character(a), as.character(b))
check("locus.data", {
    lo <- table_of("full", ".locus.tsv"); as <- table_of("full", ".assoc.tsv.gz"); st <- table_of("full", ".status.tsv")
    yr <- cbind(resid(lm(x ~ G[, 150])), resid(lm(y ~ G[, 150])))
    stopifnot(lo$schema == "twotraits-locus-1", lo$trait1 == "X", lo$trait2 == "Y", lo$region == "1_1_120",
              num(lo$n) == n, num(lo$n_cov_df) == 1, num(lo$n_variants) == 120, num(lo$n_usable) == 120,
              same_text(lo$n, st$n[1]), same_text(lo$n_variants, st$n_variants[1]), same_text(lo$n_usable, st$n_usable[1]))
    near_rel(num(c(lo$trait_sd1, lo$trait_sd2, lo$trait_corr)), c(sd(yr[, 1]), sd(yr[, 2]), cor(yr[, 1], yr[, 2])), 1e-9, 1e-9)
    for (t in 1:2) {
        lp <- num(as[[paste0("LOG10P.", c("X", "Y")[t])]]); j <- which.max(lp)
        tstat <- num(as[[paste0("TSTAT.", c("X", "Y")[t])]])[j]
        stopifnot(lo[[paste0("lead_variant", t)]] == as$ID[j], same_text(lo[[paste0("lead_log10p", t)]], as[[paste0("LOG10P.", c("X", "Y")[t])]][j]))
        near_rel(num(lo[[paste0("lead_pve", t)]]), tstat^2 / (tstat^2 + n - 3), 1e-6, 1e-4)
    }
    g1 <- resid(lm(G[, match(lo$lead_variant1, as$ID)] ~ G[, 150])); g2 <- resid(lm(G[, match(lo$lead_variant2, as$ID)] ~ G[, 150]))
    near_rel(num(lo$lead_r2_12), cor(g1, g2)^2, 1e-7, 1e-4)
    TRUE
})
check("locus.susie_coloc", {
    lo <- table_of("full", ".locus.tsv"); cs <- table_of("full", ".susie.cs.tsv.gz"); ef <- table_of("full", ".susie.effects.tsv.gz")
    co <- table_of("full", ".coloc.tsv.gz")
    for (t in 1:2) {
        tr <- c("X", "Y")[t]; e1 <- ef[ef$trait == tr, ][1, ]
        stopifnot(num(lo[[paste0("susie_n_cs", t)]]) == length(unique(cs$cs_id[cs$trait == tr])), same_text(lo[[paste0("susie_n_cs", t)]], e1$n_cs),
                  same_text(lo[[paste0("susie_converged", t)]], e1$converged))
        near_rel(num(lo[[paste0("susie_resid_var_ratio", t)]]), num(e1$sigma2) / num(e1$var_y), 1e-6, 1e-5)
    }
    rows <- co[co$method == lo$coloc_method, ]; best <- rows[which.max(num(rows$PP.H4)), ]
    stopifnot(lo$susie_status == "ok", lo$coloc_status == "ok", lo$coloc_method == "susie", nrow(rows) >= 1,
              num(lo$coloc_n_pairs) == nrow(rows), same_text(lo$coloc_max_pp_h4, best$PP.H4), same_text(lo$coloc_pp_h3_at_max, best$PP.H3),
              same_text(lo$coloc_cs1_at_max, best$cs1), same_text(lo$coloc_cs2_at_max, best$cs2), lo$coloc_abf_pp_h4 == "NA")
    # signal_id joins the credible-set rows to the per-effect file and to coloc's idx1 / idx2
    key <- unique(paste(cs$trait, cs$cs_id, cs$signal_id)); ek <- paste(ef$trait, ef$cs_id, ef$signal_id)[ef$cs_id != "NA"]
    stopifnot(setequal(key, ek), all(paste("X", co$idx1[co$method == "susie"]) %in% paste(cs$trait, cs$signal_id)),
              all(paste("Y", co$idx2[co$method == "susie"]) %in% paste(cs$trait, cs$signal_id)))
    TRUE
})
check("locus.mvsusie", {
    lo <- table_of("full", ".locus.tsv"); sg <- table_of("full", ".mvsusie.signals.tsv.gz"); rep <- sg[sg$status == "reported", ]
    stopifnot(lo$mvsusie_status == "ok", num(lo$mvsusie_n_cs) == nrow(rep), nrow(rep) >= 1,
              num(lo$mvsusie_n_cs) == length(unique(table_of("full", ".mvsusie.cs.tsv.gz")$signal_id)),
              same_text(lo$mvsusie_niter, sg$niter[1]), same_text(lo$mvsusie_converged, sg$converged[1]),
              same_text(lo$mvsusie_start, sg$start[1]), same_text(lo$mvsusie_start_status, sg$start_status[1]),
              same_text(lo$mvsusie_elbo_diff_starts, sg$elbo_diff_starts[1]), same_text(lo$mvsusie_residual_mode, sg$residual_mode[1]),
              same_text(lo$mvsusie_resid_var1, sg$residual_var_trait1[1]), same_text(lo$mvsusie_resid_var2, sg$residual_var_trait2[1]),
              same_text(lo$mvsusie_resid_corr, sg$residual_corr[1]),
              same_text(lo$mvsusie_max_p_shared, rep$p_shared[which.max(num(rep$p_shared))]),
              same_text(lo$mvsusie_signal_at_max, rep$signal_id[which.max(num(rep$p_shared))]),
              num(lo$mvsusie_n_susie_cs_disjoint) == sum(num(rep$susie_cs_disjoint)))
    TRUE
})
check("locus.fmmr", {
    lo <- table_of("full", ".locus.tsv"); fm <- table_of("full", ".fmmr.tsv.gz")
    stopifnot(nrow(fm) == 2, fm$exposure == c("X", "Y"), same_text(lo$fmmr_rho, fm$rho[1]), same_text(lo$fmmr_residual_mode, fm$residual_mode[1]),
              same_text(lo$fmmr_rho, lo$trait_corr), lo$lead_variant1 == fm$lead_variant_x[1], lo$lead_variant2 == fm$lead_variant_x[2])
    for (d in 1:2) {
        pre <- paste0("fmmr_", c("fwd", "rev")[d], "_")
        for (col in c("fit_status", "gamma", "mr_slope", "corrected_se", "n_cs_b", "n_cs_a", "niter", "converged", "flags", "se_type",
                      "resid_var_x", "resid_var_y", "resid_corr"))
            if (!same_text(lo[[paste0(pre, col)]], fm[[col]][d])) stop(sprintf("%s%s: %s vs %s", pre, col, lo[[paste0(pre, col)]], fm[[col]][d]))
        stopifnot(lo[[paste0(pre, "status")]] == "ok")
    }
    TRUE
})
check("locus.settings", {
    lo <- table_of("full", ".locus.tsv"); st <- table_of("full", ".status.tsv")
    stopifnot(lo$preset == "none", lo$preset_overrides == "NA", lo$residual_variance == "method")
    for (m in c("susie", "coloc", "mvsusie", "fmmr"))
        stopifnot(same_text(lo[[paste0("settings_", m)]], st$settings[st$method == m][1]))
    grepl("prior_weights=0.142857/0.142857/0.714286", lo$settings_mvsusie, fixed = TRUE)
})
# Methods that were skipped or not requested: NA, with the status in its column.
check("locus.skipped", {
    lo <- table_of("empty", ".locus.tsv")
    status_cols <- c("susie_status", "coloc_status", "mvsusie_status", "fmmr_fwd_status", "fmmr_rev_status")
    keep <- c("schema", "trait1", "trait2", "region", "n", "n_cov_df", "n_variants", "n_usable", "trait_sd1", "trait_sd2", "trait_corr",
              status_cols, "preset", "residual_variance", grep("^settings_", names(lo), value = TRUE))
    stopifnot(all(lo[status_cols] == "skipped"), all(lo[setdiff(names(lo), keep)] == "NA"), num(lo$n_variants) == 0,
              all(lo[c("trait_sd1", "trait_sd2", "trait_corr")] != "NA"))
    sc <- table_of("score", ".locus.tsv")
    stopifnot(all(sc[c(status_cols, "preset", "residual_variance", "settings_susie", "settings_fmmr", "fmmr_rho", "coloc_method")] == "NA"),
              sc$lead_variant1 != "NA", sc$lead_pve1 != "NA", sc$lead_r2_12 != "NA")
    # one direction only: the other direction's columns are NA
    run("forward", c("--fmmr", "--fmmr-direction", "forward", "--susie", "--coloc", "--coloc-abf", "always"))
    fw <- table_of("forward", ".locus.tsv"); co <- table_of("forward", ".coloc.tsv.gz")
    stopifnot(fw$fmmr_fwd_status == "ok", fw$fmmr_fwd_gamma != "NA", all(fw[grep("^fmmr_rev_", names(fw))] == "NA"),
              fw$mvsusie_status == "NA", fw$settings_mvsusie == "NA",
              same_text(fw$coloc_abf_pp_h4, co$PP.H4[co$method == "abf"]), same_text(fw$coloc_abf_pp_h3, co$PP.H3[co$method == "abf"]),
              fw$coloc_method == "susie")
    TRUE
})

# A method that fails after writing its rows: header-only files, NA in the locus file.
run_twotraits(exe, "failed", c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno", "--cov", "cov",
                               "--region", "1:1-120", "--trait1", "X", "--trait2", "Y", all_methods),
              ok = 2, env = "QPGEN_DEBUG_FAIL=mvsusie:late")
check("locus.failed", {
    lo <- table_of("failed", ".locus.tsv"); ref <- table_of("full", ".locus.tsv")
    mv <- grep("^mvsusie_", names(lo), value = TRUE)
    stopifnot(lo$mvsusie_status == "failed", all(lo[setdiff(mv, "mvsusie_status")] == "NA"),
              identical(lo[setdiff(names(lo), mv)], ref[setdiff(names(ref), mv)]),
              length(lines_of("failed", ".mvsusie.signals.tsv.gz")) == 1)
    TRUE
})

# ---- Shared variant block and effect scales ------------------------------------
check("variant_block", {
    block <- c("REF", "ALT", "ALT_AF", "MAF", "ALT_AC", "AN", "n_genotyped", "n_fit")
    marg <- function(k) as.vector(t(outer(c("marginal_beta_", "marginal_se_", "marginal_log10p_"), k, paste0)))
    for (f in c(".mvsusie.cs.tsv.gz", ".mvsusie.snp.tsv.gz"))
        stopifnot(identical(tail(names(table_of("full", f)), 15), c(block, marg("trait1"), marg("trait2"), "geno_sd")))
    for (f in c(".fmmr.cs.tsv.gz", ".fmmr.snp.tsv.gz"))
        stopifnot(identical(tail(names(table_of("full", f)), 15), c(block, marg("x"), marg("y"), "geno_sd")))
    # geno_sd: SD of the covariate-adjusted genotype, the same in every file
    ms <- table_of("full", ".mvsusie.snp.tsv.gz"); fs <- table_of("full", ".fmmr.snp.tsv.gz"); cs <- table_of("full", ".susie.cs.tsv.gz")
    pos <- as.integer(sub("^1:([0-9]+):.*", "\\1", ms$variant))
    near_rel(num(ms$geno_sd), sapply(pos, function(j) sd(resid(lm(G[, j] ~ G[, 150])))), 1e-9, 1e-9)
    stopifnot(same_text(fs$geno_sd[fs$exposure == "X"], ms$geno_sd), same_text(fs$REF[fs$exposure == "X"], ms$REF),
              same_text(fs$marginal_beta_x[fs$exposure == "X"], ms$marginal_beta_trait1),
              same_text(fs$marginal_beta_x[fs$exposure == "Y"], ms$marginal_beta_trait2))
    near_rel(num(cs$geno_sd), num(ms$geno_sd)[match(cs$variant, ms$variant)], 1e-6, 1e-5)
    stopifnot(same_text(cs$signal_id, table_of("full", ".susie.effects.tsv.gz")$signal_id[
                  match(paste(cs$trait, cs$cs_id), paste(table_of("full", ".susie.effects.tsv.gz")$trait, table_of("full", ".susie.effects.tsv.gz")$cs_id))]),
              all(cs$REF == "A"), all(cs$ALT == "C"), num(cs$n_genotyped) == num(cs$AN) / 2,
              all(abs(num(cs$MAF) - pmin(num(cs$af), 1 - num(cs$af))) < 1e-9))
    # post_beta, post_sd: mu and sqrt(mu2 - mu^2) of the standardized design, per ALT allele
    near_rel(num(cs$post_beta) * num(cs$geno_sd), num(cs$mu), 1e-5, 1e-4)
    # mu and mu2 print with 6 digits and their difference cancels
    near_rel(num(cs$post_sd) * num(cs$geno_sd), sqrt(pmax(0, num(cs$mu2) - num(cs$mu)^2)), 1e-5, 2e-2)
    TRUE
})
run("nostd", c("--susie", "--susie-no-standardize"))
check("variant_block.no_standardize", {
    cs <- table_of("nostd", ".susie.cs.tsv.gz"); ref <- table_of("full", ".susie.cs.tsv.gz")
    # original genotype units: mu is already per allele; geno_sd does not depend on the option
    near_rel(num(cs$post_beta), num(cs$mu), 1e-9, 1e-9)
    near_rel(num(cs$post_sd), sqrt(pmax(0, num(cs$mu2) - num(cs$mu)^2)), 1e-5, 2e-2)
    both <- intersect(paste(cs$trait, cs$variant), paste(ref$trait, ref$variant))
    stopifnot(length(both) >= 2)
    same_text(cs$geno_sd[match(both, paste(cs$trait, cs$variant))], ref$geno_sd[match(both, paste(ref$trait, ref$variant))])
})
# One effect scale across the methods: per ALT allele = effect per SD * trait_sd / geno_sd.
check("effect_scale", {
    lo <- table_of("full", ".locus.tsv"); cs <- table_of("full", ".susie.cs.tsv.gz"); mc <- table_of("full", ".mvsusie.cs.tsv.gz")
    fc <- table_of("full", ".fmmr.cs.tsv.gz")
    lead <- lo$lead_variant1
    s <- cs[cs$trait == "X" & cs$variant == lead, ]; m <- mc[mc$variant == lead, ]
    f <- fc[fc$variant == lead & fc$exposure == "X" & fc$signal_type == "exposure_effect", ]
    stopifnot(nrow(s) == 1, nrow(m) == 1, nrow(f) == 1)
    per_allele <- c(susie = num(s$post_beta), mvsusie = num(m$beta_trait1),
                    fmmr = num(f$conditional_effect) * num(lo$trait_sd1) / num(f$geno_sd), marginal = num(s$beta))
    cat(sprintf("effect of %s on X per ALT allele: %s\n", lead, paste(names(per_allele), signif(per_allele, 6), collapse = ", ")))
    all(abs(per_allele / per_allele[["marginal"]] - 1) < 0.05)
})

finish_checks("schema")
