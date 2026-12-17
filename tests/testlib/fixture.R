# Shared helpers for the R tests. Source it before any setwd():
#   source(file.path(dirname(normalizePath(sub("^--file=", "",
#       grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "testlib", "fixture.R"))
# Exit codes: 0 pass, 1 fail, 77 skip (a prerequisite is missing).

qp_tests_dir <- function() {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
    dirname(normalizePath(f))
}

# QPGEN_TEST_RLIB: colon-separated R library paths searched before the default ones.
qp_use_test_rlib <- function(lib = Sys.getenv("QPGEN_TEST_RLIB")) {
    if (nzchar(lib)) .libPaths(c(strsplit(lib, ":", fixed = TRUE)[[1]], .libPaths()))
    invisible(.libPaths())
}

# args: <qpgentools> [--reference] [other words]; returns the binary, the flag and the rest.
test_args <- function(args = commandArgs(TRUE)) {
    if (!length(args)) stop("usage: Rscript --vanilla <test.R> <qpgentools> [--reference]")
    qp_use_test_rlib()
    list(exe = normalizePath(args[1], mustWork = TRUE), reference = "--reference" %in% args[-1],
         rest = setdiff(args[-1], "--reference"))
}

skip_test <- function(msg) {
    cat("SKIP:", msg, "\n")
    quit(save = "no", status = 77)
}

need_tool <- function(...) {
    for (tool in c(...)) if (!nzchar(Sys.which(tool))) skip_test(sprintf("'%s' is not on PATH", tool))
}

# Skips the test (exit 77) when an R package, or the requested version of it, is missing.
need <- function(pkg, version = NULL, min_version = NULL) {
    if (!requireNamespace(pkg, quietly = TRUE))
        skip_test(sprintf("R package %s is not installed (set QPGEN_TEST_RLIB)", pkg))
    v <- packageVersion(pkg)
    if (!is.null(version) && v != package_version(version))
        skip_test(sprintf("R package %s %s found, %s required", pkg, v, version))
    if (!is.null(min_version) && v < package_version(min_version))
        skip_test(sprintf("R package %s %s found, >= %s required", pkg, v, min_version))
    invisible(v)
}

# Creates a fresh temporary directory and makes it the working directory.
test_workdir <- function(tag) {
    work <- tempfile(tag)
    dir.create(work)
    setwd(work)
    invisible(work)
}

write_table <- function(x, path)
    write.table(x, path, quote = FALSE, sep = "\t", row.names = FALSE)

# PLINK1 .bed (missing code 1, sample count padded to a multiple of 4), .psam, and a
# bgzipped, tabix-indexed pivar (plain copy kept in '<pivar>'). G: integer n x p, NA allowed.
write_plink1 <- function(G, dir = ".", prefix = "sim", iid = NULL, pos = seq_len(ncol(G)),
                         chrom = 1, pivar = "idx") {
    n <- nrow(G); p <- ncol(G)
    if (is.null(iid)) iid <- sprintf("S%0*d", max(4L, nchar(n)), seq_len(n))
    writeLines(c("#FID\tIID", paste(0, iid, sep = "\t")), file.path(dir, paste0(prefix, ".psam")))
    pad <- (4L - n %% 4L) %% 4L
    codes <- matrix(c(3L, 2L, 0L)[G + 1L], n, p)
    codes[is.na(codes)] <- 1L
    if (pad) codes <- rbind(codes, matrix(0L, pad, p))
    r <- seq(1L, n + pad, 4L)
    bytes <- codes[r, , drop = FALSE] + 4L * codes[r + 1L, , drop = FALSE] +
        16L * codes[r + 2L, , drop = FALSE] + 64L * codes[r + 3L, , drop = FALSE]
    writeBin(c(as.raw(c(108, 27, 1)), as.raw(bytes)), file.path(dir, paste0(prefix, ".bed")))
    index <- seq_len(p)
    writeLines(c("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tINDEX",
                 paste(chrom, pos, paste0("v", index), "A", "C", ".", "PASS", ".", index, sep = "\t")),
               file.path(dir, pivar))
    gz <- file.path(dir, paste0(pivar, ".gz"))
    stopifnot(system2("bgzip", c("-c", file.path(dir, pivar)), stdout = gz) == 0,
              system2("tabix", c("-f", "-s", "1", "-b", "2", "-e", "2", gz)) == 0)
    invisible(iid)
}

# Genotypes from two AR(1) Gaussian-copula haplotypes. Random draws, in order: the
# allele frequencies, then the first and second haplotype, block by block. With
# block = p this reproduces the generators in the review scripts (one n*p draw per
# haplotype). proxy: offset within each block of a variant that gets a near-perfect
# copy at offset + 1 (discordance 'disc', +-1 steps), drawn after both haplotypes.
# The latent allele frequencies are returned in attr(G, "freq").
sim_geno <- function(n, p, ar = 0.95, maf = c(0.1, 0.5), block = p, proxy = NULL, disc = 0.005) {
    nb <- ceiling(p / block)
    freq <- runif(p, maf[1], maf[2])
    hap <- function() {
        H <- matrix(0, n, p)
        for (b in seq_len(nb)) {
            idx <- ((b - 1) * block + 1):min(b * block, p)
            z <- matrix(rnorm(n * length(idx)), n)
            for (k in seq_along(idx)[-1]) z[, k] <- ar * z[, k - 1] + sqrt(1 - ar^2) * z[, k]
            H[, idx] <- z
        }
        sweep(H, 2, qnorm(freq), "<")
    }
    G <- hap() + hap()
    if (!is.null(proxy)) for (b in seq_len(nb)) {
        j <- (b - 1) * block + proxy
        if (j + 1 <= p) {
            g <- G[, j]; flip <- runif(n) < disc
            g[flip] <- pmin(2, pmax(0, g[flip] + sample(c(-1, 1), sum(flip), TRUE)))
            G[, j + 1] <- g
        }
    }
    storage.mode(G) <- "integer"
    attr(G, "freq") <- freq
    G
}

# Runs 'qpgentools region-assoc-twotraits <args> --out prefix'; stops with the log
# when the exit status is not the expected one. ok: TRUE (status 0), FALSE (any
# non-zero status), the exact status expected, or NA (any). env: NAME=value
# strings. Returns the status.
run_twotraits <- function(exe, prefix, args, ok = TRUE, env = character()) {
    log <- paste0(prefix, ".log")
    s <- suppressWarnings(system2(exe, c("region-assoc-twotraits", args, "--out", prefix), stdout = log, stderr = log, env = env))
    wrong <- if (is.na(ok)) FALSE else if (is.numeric(ok)) s != ok else (s == 0) != ok
    if (wrong) stop(paste(c(sprintf("exit status %d", s), readLines(log)), collapse = "\n"))
    invisible(s)
}

# Reads '<prefix><suffix>' (e.g. suffix = ".fmmr.tsv.gz") and drops the '#' of the header.
read_out <- function(prefix, suffix) {
    r <- read.delim(paste0(prefix, suffix), check.names = FALSE)
    names(r)[1] <- sub("^#", "", names(r)[1])
    r
}

# Field counts of every line (header included) of a gzipped table.
field_counts <- function(path) {
    lines <- readLines(gzfile(path))
    lengths(strsplit(lines, "\t", fixed = TRUE)) + grepl("\t$", lines)
}

near <- function(x, y, tol = 1e-7) {
    stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)))
    err <- max(abs(x - y))
    if (err > tol) stop(sprintf("%s vs %s: max abs diff %.10g > %.10g",
                                deparse(substitute(x)), deparse(substitute(y)), err, tol))
}

# |a - b| <= abs_tol + rel_tol * max(|a|, |b|); outputs print with %.6g.
near_rel <- function(x, y, abs_tol = 1e-6, rel_tol = 1e-5) {
    stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)))
    bad <- abs(x - y) > abs_tol + rel_tol * pmax(abs(x), abs(y))
    if (any(bad)) stop(sprintf("%s vs %s: %d of %d differ, first %.10g vs %.10g",
                               deparse(substitute(x)), deparse(substitute(y)), sum(bad), length(x),
                               x[which(bad)[1]], y[which(bad)[1]]))
}

# TRUE when 'region-assoc-twotraits --help' lists the option.
has_option <- function(exe, opt) {
    if (is.null(.qp$options[[exe]]))
        .qp$options[[exe]] <- suppressWarnings(system2(exe, c("region-assoc-twotraits", "--help"),
                                                      stdout = TRUE, stderr = TRUE))
    any(grepl(paste0("^\\s*", opt, "\\s"), .qp$options[[exe]]))
}

# Named checks with expected failures. A check listed in expect_fail() that fails is
# reported as 'XFAIL <id>' and does not fail the test; one that passes is reported as
# 'XPASS <id>' and fails the test, so the fix that makes it pass must remove it from
# the list. finish_checks() exits 1 on any FAIL or XPASS.
.qp <- new.env()
.qp$xfail <- character()
.qp$failed <- character()
.qp$xpassed <- character()
.qp$xfailed <- character()
.qp$options <- list()

expect_fail <- function(ids) .qp$xfail <- unique(c(.qp$xfail, ids))

check <- function(id, expr) {
    msg <- tryCatch({
        ok <- expr
        if (is.logical(ok) && length(ok) && !anyNA(ok) && all(ok)) NULL
        else if (is.null(ok)) NULL
        else "condition is not TRUE"
    }, error = function(e) conditionMessage(e))
    xf <- id %in% .qp$xfail
    if (is.null(msg)) {
        if (xf) {
            cat(sprintf("XPASS %s: passes now; remove it from the expected failures\n", id))
            .qp$xpassed <- c(.qp$xpassed, id)
        } else cat(sprintf("ok %s\n", id))
    } else {
        msg <- gsub("\n", " | ", msg)
        if (xf) {
            cat(sprintf("XFAIL %s: %s\n", id, msg))
            .qp$xfailed <- c(.qp$xfailed, id)
        } else {
            cat(sprintf("FAIL %s: %s\n", id, msg))
            .qp$failed <- c(.qp$failed, id)
        }
    }
    invisible(is.null(msg))
}

# A check whose precondition does not hold: reported, neither passed nor failed.
skip_check <- function(id, msg) {
    cat(sprintf("SKIP %s: %s\n", id, msg))
    .qp$xfail <- setdiff(.qp$xfail, id)
}

finish_checks <- function(name) {
    unknown <- setdiff(.qp$xfail, c(.qp$xfailed, .qp$xpassed))
    if (length(unknown)) cat("note: expected failures not run:", paste(unknown, collapse = ", "), "\n")
    cat(sprintf("%s: %d failed, %d expected failures, %d unexpected passes\n", name,
                length(.qp$failed), length(.qp$xfailed), length(.qp$xpassed)))
    quit(save = "no", status = if (length(.qp$failed) || length(.qp$xpassed)) 1 else 0)
}
