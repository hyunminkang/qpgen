# Rscript --vanilla tests/isolation.R bin/qpgentools
# Batch-run behaviour of region-assoc-twotraits: output files appear under their
# final names only when complete (also after a fatal error or a signal), a method
# the data do not allow is skipped with header-only files (exit status 0, or 2 with
# --strict), a method that fails leaves the other methods' files complete (exit
# status 2), and the status file has one row per requested method unit.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "testlib", "fixture.R"))
a <- test_args()
exe <- a$exe
need_tool("bgzip", "tabix")
test_workdir("isolation-")

# Fixture: two signals of X (variants 30, 90), a slope and a direct effect on Y,
# Z = 2 X + 1 (collinear with X), and a covariate equal to variant 150, which
# leaves that variant without variance after adjustment (loaded but unusable).
# K is constant and KC a linear function of the covariate: after the adjustment
# both are rounding noise, not exactly 0.
set.seed(4101)
n <- 2000; p <- 300
G <- sim_geno(n, p, ar = 0.9, maf = c(0.1, 0.5))
sc <- function(j) as.numeric(scale(G[, j]))
e <- rnorm(n)
x <- 0.5 * sc(30) + 0.25 * sc(90) + e
y <- 0.3 * x + 0.3 * sc(60) + 0.4 * e + rnorm(n)
iid <- write_plink1(G)
write_table(data.frame(FID = 0, IID = iid, X = x, Y = y, Z = 2 * x + 1, K = 3, KC = 0.1 + 0.7 * G[, 150]), "pheno")
write_table(data.frame(FID = 0, IID = iid, C1 = G[, 150]), "cov")

all_methods <- c("--susie", "--coloc", "--mvsusie", "--fmmr", "--output-lbf")
run <- function(prefix, extra = all_methods, trait2 = "Y", region = "1:1-120", ok = TRUE, env = character())
    run_twotraits(exe, prefix, c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno",
                                 "--cov", "cov", "--region", region, "--trait1", "X", "--trait2", trait2, extra),
                  ok = ok, env = env)
suffixes <- list(
    assoc = ".assoc.tsv.gz",
    susie = c(".susie.cs.tsv.gz", ".susie.effects.tsv.gz", ".susie.lbf.tsv.gz"),
    coloc = c(".coloc.tsv.gz", ".coloc.snp.tsv.gz"),
    mvsusie = paste0(".mvsusie.", c("signals", "cs", "snp", "lbf", "patterns", "prior"), ".tsv.gz"),
    fmmr = paste0(".fmmr", c("", ".snp", ".cs", ".components", ".lbf"), ".tsv.gz"))
lines_of <- function(prefix, suffix) readLines(gzfile(paste0(prefix, suffix)))
same <- function(p1, p2, methods) {
    for (s in unlist(suffixes[methods]))
        if (!identical(lines_of(p1, s), lines_of(p2, s))) stop(sprintf("%s%s differs from %s%s", p1, s, p2, s))
    TRUE
}
# Header-only files of a method (the mvSuSiE prior file keeps its rows); with 'ref',
# the headers equal those of a complete run.
header_only <- function(prefix, methods, ref = NULL) {
    for (s in setdiff(unlist(suffixes[methods]), ".mvsusie.prior.tsv.gz")) {
        l <- lines_of(prefix, s)
        if (length(l) != 1 || !startsWith(l, "#")) stop(sprintf("%s%s is not header-only (%d lines)", prefix, s, length(l)))
        if (!is.null(ref) && !identical(l, lines_of(ref, s)[1])) stop(sprintf("%s%s: header differs from %s", prefix, s, ref))
    }
    if ("mvsusie" %in% methods && length(lines_of(prefix, ".mvsusie.prior.tsv.gz")) != 8) stop("mvSuSiE prior file is incomplete")
    TRUE
}
status_of <- function(prefix) {
    path <- paste0(prefix, ".status.tsv")
    fields <- lengths(strsplit(readLines(path), "\t", fixed = TRUE))
    if (any(fields != 20)) stop(sprintf("%s: %s fields per line", path, paste(unique(fields), collapse = "/")))
    r <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    names(r)[1] <- sub("^#", "", names(r)[1])
    r
}
states <- function(prefix) {
    r <- status_of(prefix)
    setNames(paste(r$status, r$reason), paste(r$method, r$unit))
}
no_temporaries <- function() !length(list.files(pattern = "\\.tmp\\."))
log_has <- function(prefix, text) any(grepl(text, readLines(paste0(prefix, ".log")), fixed = TRUE))

# ---- A complete run and its status file ---------------------------------------
run("full")
check("full.status", {
    r <- status_of("full")
    stopifnot(identical(paste(r$method, r$unit), c("assoc .", "susie X", "susie Y", "coloc pair", "mvsusie joint", "fmmr X>Y", "fmmr Y>X")),
              all(r$status == "ok"), all(r$reason == "."), all(r$schema == "twotraits-status-1"),
              all(r$n == n), all(r$n_variants == 120), all(r$n_usable == 120), all(r$region == "1_1_120"),
              all(r$trait1 == "X"), all(r$trait2 == "Y"), all(is.finite(r$seconds)), all(is.finite(r$peak_gb_est)),
              all(nzchar(r$settings)))
    eff <- read_out("full", ".susie.effects.tsv.gz")
    sig <- read_out("full", ".mvsusie.signals.tsv.gz")
    fm <- read_out("full", ".fmmr.tsv.gz")
    stopifnot(r$niter[2:3] == eff$niter[match(c("X", "Y"), eff$trait)], r$n_cs[2:3] == eff$n_cs[match(c("X", "Y"), eff$trait)],
              r$n_cs[4] == nrow(read_out("full", ".coloc.tsv.gz")), r$niter[5] == sig$niter[1],
              r$n_cs[5] == sum(sig$status == "reported"), r$niter[6:7] == fm$niter, r$converged[6:7] == fm$converged,
              r$n_cs[6:7] == fm$n_cs_b + fm$n_cs_a, is.na(r$niter[1]), is.na(r$niter[4]))
    grepl("L=10;max_iter=1000;tol=0.0001", r$settings[2], fixed = TRUE) && grepl("prior=canonical;start=both", r$settings[5], fixed = TRUE) &&
        grepl("Lx=10;Ly=10;max_iter=1000;tol=0.0001;gamma_tol=0;min_exposure_z=0;start=reference;both_on_disagree=NA;se=standard;", r$settings[6], fixed = TRUE) && grepl(";robust=no$", r$settings[6]) && log_has("full", "Estimated peak memory") && no_temporaries()
})
# Methods that were not requested have no row.
run("susie_only", c("--susie", "--output-lbf"))
check("status.requested_only", identical(names(states("susie_only")), c("assoc .", "susie X", "susie Y")) &&
      same("susie_only", "full", c("assoc", "susie")))

# ---- Skips: the data do not allow a method ------------------------------------
# Collinear traits: SuSiE and coloc run; mvSuSiE and FinemappingMR are skipped.
run("collinear", trait2 = "Z")
run("collinear_ref", c("--susie", "--coloc", "--output-lbf"), trait2 = "Z")
check("skip.collinear", {
    st <- states("collinear")
    stopifnot(st[c("mvsusie joint", "fmmr X>Z", "fmmr Z>X")] == "skipped singular_trait_correlation",
              st[c("assoc .", "susie X", "susie Z", "coloc pair")] == "ok .",
              same("collinear", "collinear_ref", c("assoc", "susie", "coloc")),
              header_only("collinear", c("mvsusie", "fmmr"), ref = "full"),
              log_has("collinear", "Skipping mvSuSiE"), log_has("collinear", "Skipping FinemappingMR"))
    no_temporaries()
})
# With --strict the same run returns 2 after writing the same files.
run("collinear_strict", c(all_methods, "--strict"), trait2 = "Z", ok = 2)
check("skip.strict", identical(states("collinear_strict"), states("collinear")) &&
      same("collinear_strict", "collinear", c("assoc", "susie", "coloc", "mvsusie", "fmmr")))
# A correlation given by the user is used, with a warning and a reason in the status.
run("collinear_given", c("--mvsusie", "--fmmr", "--mvsusie-residual-corr", "0.5", "--fmmr-rho", "0.5"), trait2 = "Z", ok = NA)
check("skip.explicit_corr", {
    r <- status_of("collinear_given")
    all(r$reason[r$method != "assoc"] == "singular_traits_explicit_corr") && all(r$status %in% c("ok", "failed")) &&
        log_has("collinear_given", "the adjusted traits are collinear") && log_has("collinear_given", "--fmmr-rho 0.5")
})

# A region whose only variant is unusable, an empty region, and too many variants.
run("nousable", region = "1:150-150")
run("empty", region = "1:5000-6000")
run("toomany", c(all_methods, "--max-finemap-vars", "10"))
run("toomany_strict", c(all_methods, "--max-finemap-vars", "10", "--strict"), ok = 2)
check("skip.preflight", {
    for (case in list(c("nousable", "no_usable_variants", 1, 0), c("empty", "no_variants", 0, 0),
                      c("toomany", "too_many_variants", 120, 120), c("toomany_strict", "too_many_variants", 120, 120))) {
        r <- status_of(case[1])
        stopifnot(nrow(r) == 7, r$status[1] == "ok", all(r$status[-1] == "skipped"), all(r$reason[-1] == case[2]),
                  all(r$n_variants == as.integer(case[3])), all(r$n_usable == as.integer(case[4])),
                  header_only(case[1], c("susie", "coloc", "mvsusie", "fmmr")),
                  log_has(case[1], "Skipping the fine-mapping methods"),
                  length(lines_of(case[1], ".assoc.tsv.gz")) == 1 + as.integer(case[3]))
        # same headers as a complete run, the LBF files included (always the requested L columns)
        header_only(case[1], c("susie", "coloc", "mvsusie", "fmmr"), ref = "full")
    }
    same("toomany", "full", "assoc") && no_temporaries()
})

# A trait without variance after the covariate adjustment (constant, or a linear
# function of the covariate): the residual is rounding noise and the methods are skipped.
run("const", trait2 = "K")
run("lincov", trait2 = "KC")
check("skip.zero_variance_cov", {
    for (case in c("const", "lincov")) {
        r <- status_of(case)
        loc <- read.delim(paste0(case, ".locus.tsv"), check.names = FALSE)
        stopifnot(nrow(r) == 7, r$status[1] == "ok", all(r$status[-1] == "skipped"), all(r$reason[-1] == "zero_trait_variance"),
                  header_only(case, c("susie", "coloc", "mvsusie", "fmmr"), ref = "full"), is.na(loc$trait_sd2), is.na(loc$lead_variant2))
    }
    no_temporaries()
})

# ---- Failures: one method fails, the others are complete ----------------------
# Test hook QPGEN_DEBUG_FAIL=<method>[:late]: before the method starts, or after it
# has written its rows (the files are then started again as header-only).
for (method in c("coloc", "mvsusie", "fmmr")) for (late in c("", ":late")) {
    prefix <- paste0("fail_", method, sub(":", "_", late))
    run(prefix, ok = 2, env = paste0("QPGEN_DEBUG_FAIL=", method, late))
    check(paste0("fail.", method, late), {
        st <- states(prefix)
        failed <- startsWith(names(st), method)
        stopifnot(st[failed] == "failed debug_injected", st[!failed] == "ok .",
                  header_only(prefix, method, ref = "full"),
                  same(prefix, "full", setdiff(names(suffixes), method)))
        no_temporaries()
    })
}
# A failure of SuSiE: coloc depends on it, mvSuSiE falls back to its default start.
for (late in c("", ":late")) {
    prefix <- paste0("fail_susie", sub(":", "_", late))
    run(prefix, ok = 2, env = paste0("QPGEN_DEBUG_FAIL=susie", late))
    check(paste0("fail.susie", late), {
        st <- states(prefix)
        sig <- read_out(prefix, ".mvsusie.signals.tsv.gz")
        stopifnot(st[c("susie X", "susie Y")] == "failed debug_injected", st["coloc pair"] == "skipped dependency_skipped",
                  st[c("mvsusie joint", "fmmr X>Y", "fmmr Y>X")] == "ok .",
                  header_only(prefix, c("susie", "coloc"), ref = "full"), same(prefix, "full", c("assoc", "fmmr")),
                  nrow(sig) > 0, all(sig$start == "default"), all(sig$start_status == "susie_unavailable"))
        no_temporaries()
    })
}
# The SuSiE fits that run only for the mvSuSiE start: their failure has status rows
# and exit status 2; the joint fit falls back to its default start.
run("fail_susie_start", "--mvsusie", ok = 2, env = "QPGEN_DEBUG_FAIL=susie")
run("mv_only", "--mvsusie")
check("fail.susie_for_start", {
    st <- states("fail_susie_start")
    r <- status_of("fail_susie_start")
    sig <- read_out("fail_susie_start", ".mvsusie.signals.tsv.gz")
    stopifnot(identical(names(st), c("assoc .", "susie X", "susie Y", "mvsusie joint")),
              st[c("susie X", "susie Y")] == "failed debug_injected", st[c("assoc .", "mvsusie joint")] == "ok .",
              grepl("for the mvSuSiE start", r$message[2:3]), all(sig$start_status == "susie_unavailable"),
              !file.exists("fail_susie_start.susie.cs.tsv.gz"),
              identical(names(states("mv_only")), c("assoc .", "mvsusie joint")))
    no_temporaries()
})

# A real numerical failure: the degenerate exposure of tests/fmmr_residual.R (equal
# to one variant up to relative noise 1e-5) with --fmmr-residual estimate. SuSiE,
# coloc and mvSuSiE are complete and identical to a run without FinemappingMR.
set.seed(801)
nd <- 2000; pd <- 80
Gd <- sim_geno(nd, pd, ar = 0.9, maf = c(0.1, 0.5))
scd <- function(j) as.numeric(scale(Gd[, j]))
e1 <- rnorm(nd)
xd <- scd(20) + sqrt(0.007 / 0.5) * scd(60) + e1
yd <- 0.15 * xd + 0.3 * e1 + rnorm(nd)
iid_d <- write_plink1(Gd, prefix = "deg", pivar = "deg_idx")
write_table(data.frame(FID = 0, IID = iid_d, X = scd(20) + 1e-5 * xd, Y = yd), "deg.pheno")
run_deg <- function(prefix, extra, ok = TRUE)
    run_twotraits(exe, prefix, c("--pgen", "deg.bed", "--psam", "deg.psam", "--pivar", "deg_idx.gz", "--pheno", "deg.pheno",
                                 "--region", "1:1-100000", "--trait1", "X", "--trait2", "Y", extra), ok = ok)
run_deg("deg_all", c(all_methods, "--fmmr-residual", "estimate"), ok = 2)
run_deg("deg_ref", c("--susie", "--coloc", "--mvsusie", "--output-lbf"))
check("fail.fmmr_numerical", {
    st <- states("deg_all")
    fm <- read_out("deg_all", ".fmmr.tsv.gz")
    stopifnot(st["fmmr X>Y"] == "failed singular_residual_covariance", fm$fit_status[fm$exposure == "X"] == "failed",
              st[c("assoc .", "susie X", "susie Y", "coloc pair", "mvsusie joint")] == "ok .",
              same("deg_all", "deg_ref", c("assoc", "susie", "coloc", "mvsusie")),
              nrow(fm) == 2, nrow(read_out("deg_all", ".fmmr.snp.tsv.gz")) == 2 * pd,
              log_has("deg_all", "exit status 2"))
    for (s in unlist(suffixes)) stopifnot(system2("gzip", c("-t", paste0("deg_all", s))) == 0)
    no_temporaries()
})

# ---- Atomic output files ------------------------------------------------------
# A fatal error after the outputs were opened: neither final files nor temporaries
# are left, and a file of an earlier run under a final name is removed.
writeLines("stale", "fatal.fmmr.tsv.gz")
run_twotraits(exe, "fatal", c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno", "--cov", "cov",
                              "--region", "1:1-120", "--trait1", "X", "--trait2", "NOTATRAIT", all_methods), ok = 1)
check("atomic.fatal_error", identical(list.files(pattern = "^fatal\\."), "fatal.log") && no_temporaries())

# An input file that cannot be read stops the run before an output is opened: the
# files of an earlier run stay, and nothing else is written.
writeLines("earlier", "noinput.assoc.tsv.gz")
writeLines("earlier", "noinput.status.tsv")
for (case in list(c("--pheno", "NOPE", "--cov", "cov"), c("--pheno", "pheno", "--cov", "NOPE")))
    run_twotraits(exe, "noinput", c("--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", case,
                                    "--region", "1:1-120", "--trait1", "X", "--trait2", "Y", all_methods), ok = 1)
check("atomic.unreadable_input", identical(list.files(pattern = "^noinput\\."), c("noinput.assoc.tsv.gz", "noinput.log", "noinput.status.tsv")) &&
      identical(readLines("noinput.status.tsv"), "earlier") && log_has("noinput", "Cannot read the input file of --cov: NOPE") && no_temporaries())

# A rerun that fails while it opens its outputs: the status and locus files of the
# earlier run are removed first, so no status file is left next to a partial file set.
run("rerun", c("--susie", "--mvsusie"))
unlink("rerun.mvsusie.snp.tsv.gz")
dir.create("rerun.mvsusie.snp.tsv.gz")
run("rerun", c("--susie", "--mvsusie"), ok = 1)
check("atomic.stale_status", !file.exists("rerun.status.tsv") && !file.exists("rerun.locus.tsv") &&
      log_has("rerun", "Cannot open output file") && no_temporaries())
unlink("rerun.mvsusie.snp.tsv.gz", recursive = TRUE)

# SIGTERM while the run is at work: the process is killed once its temporaries exist.
# Files committed before the signal are complete; nothing else is left.
writeLines(c(
    'exe=$1; shift',
    '"$exe" region-assoc-twotraits "$@" --out killed > killed.log 2>&1 &',
    'pid=$!',
    'i=0',
    'while [ $i -lt 2000 ] && ! ls killed.*.tmp.* > /dev/null 2>&1; do i=$((i+1)); sleep 0.005; done',
    'sleep "$KILL_DELAY"',
    'if kill -TERM $pid 2> /dev/null; then sent=1; else sent=0; fi',
    'wait $pid',
    'echo "$sent $?"'), "kill.sh")
kill_run <- function(delay) {
    unlink(list.files(pattern = "^killed\\."))
    Sys.setenv(KILL_DELAY = delay)
    out <- system2("bash", c("kill.sh", exe, "--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz", "--pheno", "pheno",
                             "--cov", "cov", "--region", "1:1-300", "--trait1", "X", "--trait2", "Y", all_methods,
                             "--fmmr-samples", "3000000"), stdout = TRUE)
    as.integer(strsplit(tail(out, 1), " ")[[1]])
}
for (delay in c("0", "0.3")) {
    id <- paste0("atomic.sigterm_", delay)
    res <- kill_run(delay)
    left <- list.files(pattern = "^killed\\.")
    cat(sprintf("SIGTERM after %s s: signal sent %d, exit status %d, files left: %s\n", delay, res[1], res[2], paste(left, collapse = " ")))
    if (res[1] != 1 || res[2] == 0) {
        skip_check(id, "the run finished before the signal")
        next
    }
    check(id, {
        stopifnot(res[2] == 143, no_temporaries(), !file.exists("killed.status.tsv"),
                  !any(grepl("fmmr", left)))
        for (f in grep("\\.gz$", left, value = TRUE)) stopifnot(system2("gzip", c("-t", f)) == 0)
        # a file that is present is the complete file of the uninterrupted run
        if (file.exists("killed.assoc.tsv.gz")) stopifnot(length(lines_of("killed", ".assoc.tsv.gz")) == 301)
        TRUE
    })
}

# SIGINT and SIGHUP: the temporaries are removed and the process dies by the signal
# (not by a normal exit with status 128 + signal), so that a shell loop over loci
# stops at Ctrl-C. perl starts the run in the foreground and reports how it ended.
writeLines(c(
    'my ($sig, @cmd) = @ARGV;',
    'my $pid = fork();',
    'if (!$pid) { open(STDOUT, ">", "signalled.log"); open(STDERR, ">&STDOUT"); exec(@cmd) or exit(127); }',
    'my $i = 0;',
    'until (glob("signalled.*.tmp.*") || $i++ > 2000) { select(undef, undef, undef, 0.005); }',
    'select(undef, undef, undef, 0.1);',
    'my $sent = kill($sig, $pid);',
    'waitpid($pid, 0);',
    'printf("%d %d %d\\n", $sent, $? & 127, $? >> 8);'), "signal.pl")
for (sig in c("INT", "HUP")) {
    id <- paste0("atomic.sig", tolower(sig))
    if (!nzchar(Sys.which("perl"))) {
        skip_check(id, "perl is not on PATH")
        next
    }
    unlink(list.files(pattern = "^signalled\\."))
    out <- system2("perl", c("signal.pl", sig, exe, "region-assoc-twotraits", "--pgen", "sim.bed", "--psam", "sim.psam", "--pivar", "idx.gz",
                             "--pheno", "pheno", "--cov", "cov", "--region", "1:1-300", "--trait1", "X", "--trait2", "Y", all_methods,
                             "--fmmr-samples", "3000000", "--out", "signalled"), stdout = TRUE)
    res <- as.integer(strsplit(tail(out, 1), " ")[[1]]) # signal sent, signal that ended the run, exit status
    left <- list.files(pattern = "^signalled\\.")
    cat(sprintf("SIG%s: sent %d, ended by signal %d, exit status %d, files left: %s\n", sig, res[1], res[2], res[3], paste(left, collapse = " ")))
    if (res[1] != 1 || (res[2] == 0 && res[3] == 0)) {
        skip_check(id, "the run finished before the signal")
        next
    }
    check(id, res[2] == c(INT = 2, HUP = 1)[[sig]] && no_temporaries() && !file.exists("signalled.status.tsv"))
}
finish_checks("isolation")
