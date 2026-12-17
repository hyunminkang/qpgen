# Large-region fixture generator for the validation runs (not part of the test suite).
# Rscript --vanilla tests/testlib/large_fixture.R <outdir> [n=20000] [p=1000] [seed=1]
#     [scenario=distinct] [pve_x=0.05] [pve_y=0.01] [gamma=0] [rho_e=0.3]
#     [block=60] [block_ar=0.995] [ar=0.9] [gap=5]
# Genotypes: two AR(1) Gaussian-copula haplotypes (latent correlation 'ar'), with
# one LD block of 'block' variants in the middle of the region whose latent
# correlation is 'block_ar' and allele frequencies are similar. The causal pair
# c1, c2 = c1 + gap lies inside the block.
# Scenarios (x = exposure / trait 1, y = outcome / trait 2):
#   shared   : c1 affects x and y
#   distinct : c1 affects x, c2 affects y (different variants in LD)
#   null     : c1 affects x only; y has no genetic effect
#   mr       : c1 affects x, y = gamma * x + noise
# Noise correlation rho_e; one covariate. Writes sim.bed/.psam, idx.gz (+ .tbi),
# pheno, cov and truth.rds (causal indices, LD between them, settings). Columns
# are generated and written in chunks, so n = 40000, p = 3000 needs < 1 GB.
args <- commandArgs(TRUE)
if (!length(args)) stop("usage: large_fixture.R <outdir> [key=value ...]")
out <- args[1]
opt <- list(n = 20000, p = 1000, seed = 1, scenario = "distinct", pve_x = 0.05, pve_y = 0.01,
            gamma = 0, rho_e = 0.3, block = 60, block_ar = 0.995, ar = 0.9, gap = 5)
for (kv in args[-1]) {
    k <- sub("=.*", "", kv); v <- sub("^[^=]*=", "", kv)
    if (!k %in% names(opt)) stop("unknown setting ", k)
    opt[[k]] <- if (is.character(opt[[k]])) v else as.numeric(v)
}
stopifnot(opt$scenario %in% c("shared", "distinct", "null", "mr"), opt$p >= opt$block + 2,
          opt$gap >= 1, opt$gap < opt$block / 2)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)
n <- opt$n; p <- opt$p
b0 <- floor((p - opt$block) / 2)          # block = variants b0+1 .. b0+block
c1 <- b0 + floor(opt$block / 3); c2 <- c1 + opt$gap
freq <- runif(p, 0.05, 0.5)
blk <- b0 + seq_len(opt$block)
freq[blk] <- runif(1, 0.2, 0.5) * runif(opt$block, 0.9, 1.1)   # similar frequencies: tight LD
thr <- qnorm(freq)
iid <- sprintf("S%06d", seq_len(n))
writeLines(c("#FID\tIID", paste(0, iid, sep = "\t")), file.path(out, "sim.psam"))
con <- file(file.path(out, "sim.bed"), "wb")
writeBin(as.raw(c(108, 27, 1)), con)
pad <- (4L - n %% 4L) %% 4L
r4 <- seq(1L, n + pad, 4L)
prev <- matrix(rnorm(2 * n), n, 2)        # latent state of both haplotypes
keep <- matrix(0L, n, 2, dimnames = list(NULL, c("c1", "c2")))
chunk <- 200
for (start in seq(1, p, by = chunk)) {
    cols <- start:min(p, start + chunk - 1)
    G <- matrix(0L, n, length(cols))
    for (h in 1:2) {
        z <- matrix(rnorm(n * length(cols)), n)
        for (k in seq_along(cols)) {
            j <- cols[k]
            a <- if (j > b0 && j <= b0 + opt$block && j > b0 + 1) opt$block_ar else opt$ar
            z[, k] <- if (j == 1) prev[, h] else a * (if (k == 1) prev[, h] else z[, k - 1]) + sqrt(1 - a^2) * z[, k]
        }
        prev[, h] <- z[, length(cols)]
        G <- G + sweep(z, 2, thr[cols], "<")
    }
    for (nm in c("c1", "c2")) { j <- get(nm); if (j %in% cols) keep[, nm] <- G[, match(j, cols)] }
    codes <- matrix(c(3L, 2L, 0L)[G + 1L], n)
    if (pad) codes <- rbind(codes, matrix(0L, pad, ncol(codes)))
    writeBin(as.raw(codes[r4, , drop = FALSE] + 4L * codes[r4 + 1L, , drop = FALSE] +
                    16L * codes[r4 + 2L, , drop = FALSE] + 64L * codes[r4 + 3L, , drop = FALSE]), con)
}
close(con)
idx <- seq_len(p)
writeLines(c("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tINDEX",
             paste(1, idx * 10, paste0("v", idx), "A", "C", ".", "PASS", ".", idx, sep = "\t")),
           file.path(out, "idx"))
gz <- file.path(out, "idx.gz")
stopifnot(system2("bgzip", c("-c", file.path(out, "idx")), stdout = gz) == 0,
          system2("tabix", c("-f", "-s", "1", "-b", "2", "-e", "2", gz)) == 0)

s1 <- as.numeric(scale(keep[, "c1"])); s2 <- as.numeric(scale(keep[, "c2"]))
C <- rnorm(n)
e1 <- rnorm(n); e2 <- opt$rho_e * e1 + sqrt(1 - opt$rho_e^2) * rnorm(n)
x <- sqrt(opt$pve_x) * s1 + sqrt(1 - opt$pve_x) * e1
gy <- switch(opt$scenario, shared = s1, distinct = s2, null = 0, mr = 0)
y <- opt$gamma * x + sqrt(opt$pve_y) * gy + sqrt(max(0, 1 - opt$pve_y)) * e2
write.table(data.frame(FID = 0, IID = iid, X = x + 0.5 * C, Y = y - 0.3 * C), file.path(out, "pheno"),
            quote = FALSE, sep = "\t", row.names = FALSE)
write.table(data.frame(FID = 0, IID = iid, C = C), file.path(out, "cov"), quote = FALSE, sep = "\t", row.names = FALSE)
saveRDS(c(opt, list(c1 = c1, c2 = c2, block = c(b0 + 1, b0 + opt$block), r_c1_c2 = cor(keep[, 1], keep[, 2]))),
        file.path(out, "truth.rds"))
cat(sprintf("%s: n %d, p %d, scenario %s, causal %d and %d (r %.3f), region 1:10-%d\n",
            out, n, p, opt$scenario, c1, c2, cor(keep[, 1], keep[, 2]), 10 * p))
