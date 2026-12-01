# Rscript --vanilla tests/fmmr_overlap.R bin/qpgentools [path/to/balr411/finemappingMR]
# End-to-end fixture with a complete-case intersection and a quantitative covariate.
args <- commandArgs(TRUE)
exe <- normalizePath(args[1], mustWork = TRUE)
reference <- if (length(args) > 1) normalizePath(args[2], mustWork = TRUE) else NULL
work <- tempfile("fmmr-test-")
dir.create(work)
setwd(work)
set.seed(29011)
n <- 600
p <- 24
iid <- sprintf("S%04d", seq_len(n))
G <- matrix(rbinom(n*p, 2, 0.35), n, p)
G[, 2] <- ifelse(runif(n) < .85, G[, 1], G[, 2])
C <- rnorm(n)
b <- .45*scale(G[, 1]) - .36*scale(G[, 4]) + .30*scale(G[, 8])
noise <- rnorm(n)
x <- as.numeric(b + C + noise)
y <- as.numeric(.4*b + .35*scale(G[, 6]) - .9*C + .65*noise + .75*rnorm(n))
x[1:12] <- NA
y[13:20] <- NA
table_out <- function(x, path)
    write.table(x, path, quote = FALSE, sep = "\t", row.names = FALSE)
table_out(data.frame(FID = 0, IID = iid, X = x, Y = y), "pheno")
table_out(data.frame(FID = 0, IID = iid, C = C), "cov")
writeLines(c("#FID\tIID", paste(0, iid, sep = "\t")), "sim.psam")
# The last two variants are a perfect LD proxy and an additional independent variant.
all_G <- cbind(G, G[, 1], rbinom(n, 2, .4))
pack <- function(g) {
    codes <- c(3, 2, 0)[g + 1]
    as.raw(drop(c(1, 4, 16, 64) %*% matrix(codes, 4)))
}
writeBin(c(as.raw(c(108, 27, 1)), as.raw(apply(all_G, 2, pack))), "sim.bed")
idx <- seq_len(ncol(all_G))
writeLines(c("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tINDEX",
             paste(1, idx, paste0("v", idx), "A", "C", ".", "PASS", ".", idx, sep = "\t")), "idx")
stopifnot(system2("bgzip", c("-c", "idx"), stdout = "idx.gz") == 0,
          system2("tabix", c("-s", "1", "-b", "2", "-e", "2", "idx.gz")) == 0)
run <- function(prefix, extra = character(), last = p, first = 1, ok = TRUE, covfile = "cov",
                pheno = "pheno", trait1 = "X", trait2 = "Y") {
    status <- system2(exe, c("region-assoc-twotraits", "--pgen", "sim.bed", "--psam", "sim.psam",
                     "--pivar", "idx.gz", "--pheno", pheno, "--cov", covfile,
                     "--region", sprintf("1:%d-%d", first, last), "--trait1", trait1, "--trait2", trait2,
                     "--fmmr", "--out", prefix, extra), stdout = paste0(prefix,".log"), stderr = paste0(prefix,".log"))
    if ((status == 0) != ok) stop(paste(readLines(paste0(prefix, ".log")), collapse = "\n"))
}
read_out <- function(prefix, which = "")
    read.delim(paste0(prefix, ".fmmr", which, ".tsv.gz"), check.names = FALSE)

run("base", c("--fmmr-samples", "15000"))
res <- read_out("base")
snps <- read_out("base", ".snp")
cs <- read_out("base", ".cs")
keep <- complete.cases(x, y)
residuals <- function(a) qr.resid(qr(cbind(1, C[keep])), as.matrix(a)[keep, , drop = FALSE])
g <- residuals(G)
xy <- residuals(cbind(x, y))
N <- sum(keep)
Z <- sqrt(N) * cor(g, xy)
rho <- cor(xy)[1, 2]
R <- cor(g)
stopifnot(res$n == N, res$nsnps == p, res$converged == 1, abs(res$rho-rho) < 1e-10,
          max(abs(Z-cbind(snps$z_x,snps$z_y))) < 1e-8,
          cs$variant[which.max(cs$alpha)] %in% snps[[1]],
          all(c("a","b") %in% cs[[1]]), res$gamma_total_var_conservative >= res$gamma_total_var)

# Reference comparisons for convergence at a specific sweep and for the final fit.
run("sweep", c("--fmmr-max-iter", "3"))
early <- read_out("sweep")

if (!is.null(reference)) {
    for (file in list.files(file.path(reference, "R"), "\\.R$", full.names = TRUE)) source(file)
    offset <- -sum(Z * solve(R, Z - rho * Z[,2:1])) / (2*(1-rho^2))
    # Upstream starts iter at 1 and stops just before max_iter.
    invisible(capture.output(ref3 <- finemappingMR_sampleOverlap(
        Z[,1], Z[,2], R, rho, N, N, num_samples = 2, max_iter = 4,
        conservative_total_variance = TRUE)))
    stopifnot(early$niter == 3, abs(early$elbo_shifted + offset - ref3$elbo[3]) < 1e-4)
    for (conservative in c(FALSE, TRUE)) {
        set.seed(272)
        invisible(capture.output(ref <- finemappingMR_sampleOverlap(
            Z[,1], Z[,2], R, rho, N, N, num_samples = 15000,
            conservative_total_variance = conservative)))
        pip <- function(probs, v) 1 - apply(1-probs[[1]][v[,1] > 1e-9,,drop=FALSE], 2, prod)
        var <- if (conservative) res$gamma_total_var_conservative else res$gamma_total_var
        stopifnot(abs(res$gamma-ref$res$gamma) < 1e-4,
                  abs(res$gamma_var-ref$res$gamma_var) < 1e-5,
                  abs(res$elbo_shifted + offset-tail(ref$elbo,1)) < 1e-4,
                  abs(var/ref$res$gamma_total_var - 1) < .05,
                  max(abs(snps$pip_b-pip(ref$alpha_b,ref$V_x))) < 1e-4,
                  max(abs(snps$pip_a-pip(ref$alpha_a,ref$V_y))) < 1e-4)
        cat(sprintf("R comparison: rho %.5f, gamma %.8f / %.8f, variance %.8f / %.8f\n",
                    rho, res$gamma, ref$res$gamma, var, ref$res$gamma_total_var))
    }
}

# The unit-diagonal LD likelihood stays defined for exact duplicate columns.
table_out(data.frame(FID=0, IID=iid, C=C, dosage=G[,2]), "cov2")
run("singular", c("--susie-no-standardize", "--fmmr-rho", "0"), last=p+2, covfile="cov2")
ss <- read_out("singular", ".snp")
rs <- read_out("singular")
stopifnot(nrow(ss) == p+1, abs(ss$pip_b[1]-ss$pip_b[p]) < 1e-9, rs$rho == 0,
          rs$gamma_total_var == rs$gamma_total_var_conservative)
sing_sets <- read_out("singular", ".cs")
sg <- qr.resid(qr(cbind(1, C[keep], G[keep,2])), all_G[keep,,drop=FALSE])
for (rows in split(sing_sets, interaction(sing_sets[[1]], sing_sets$effect, drop=TRUE))) {
    j <- as.integer(sub("1:([0-9]+):A:C", "\\1", rows$variant))
    stopifnot(abs(min(abs(cor(sg[,j,drop=FALSE]))) - rows$purity[1]) < 1e-8)
}

# Reversing the outcome sign also reverses rho and gamma; PIPs are invariant.
table_out(data.frame(FID=0, IID=iid, X=x, Y=-y), "flipped")
run("flip", pheno="flipped")
stopifnot(abs(read_out("flip")$gamma + res$gamma) < 1e-8,
          abs(read_out("flip")$rho + rho) < 1e-10,
          max(abs(read_out("flip", ".snp")$pip_b - snps$pip_b)) < 1e-7)

run("rint", c("--rint-after-adj", "--score", "--susie", "--coloc"))
transformed <- apply(xy, 2, function(v) qnorm((rank(v)-3/8)/(N+1/4)))
adj <- qr.resid(qr(cbind(1,C[keep])), transformed)
zs <- read_out("rint", ".snp")
stopifnot(abs(read_out("rint")$rho-cor(adj)[1,2]) < 1e-9,
          max(abs(sqrt(N)*cor(g,adj)-cbind(zs$z_x,zs$z_y))) < 1e-8)

# With no genetic association, the posterior for gamma returns to its prior.
null <- qr.resid(qr(cbind(1, C, G)), matrix(rnorm(n*2), n, 2))
table_out(data.frame(FID=0, IID=iid, X=null[,1], Y=null[,2]), "null")
run("uninformative", pheno="null")
rn <- read_out("uninformative")
stopifnot(rn$n_active_b == 0, rn$gamma == 0, rn$gamma_var == 1e6,
          rn$gamma_total_var == 1e6, nrow(read_out("uninformative", ".cs")) == 0)
run("empty", first=100, last=101)
stopifnot(nrow(read_out("empty")) == 0, nrow(read_out("empty", ".snp")) == 0)
run("singleton", c("--fmmr-max-iter", "1"), last=1)
stopifnot(nrow(read_out("singleton", ".snp")) == 1, read_out("singleton")$converged == 0)
run("bad", c("--fmmr-rho", "1"), ok=FALSE)
table_out(data.frame(FID=0, IID=iid, X=x, Y=x), "duplicate")
run("collinear", pheno="duplicate", ok=FALSE)
cat("FinemappingMR checks passed\n")
