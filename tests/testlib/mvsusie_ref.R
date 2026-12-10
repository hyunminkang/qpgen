# R reference for the paired mvSuSiE fit (mvsusie.cpp), on sufficient statistics.
# No package needed. Mirrors the binary: EM prior scale per signal, null check from
# sweep 11, pruned signals stay at V = 0, convergence on the published (pre-EM)
# objective, reported ELBO with the EM gain, PIPs over signals with V > 1e-9.
# est_resid = "full" is --mvsusie-residual estimate: Sigma = E[(Y-XB)'(Y-XB)]/n after
# every sweep, its gain added to the reported ELBO and to the stopping objective.
# mvs_eligible() and mvs_snp() give the SNP-level summaries of --mvsusie-pip-min-lbf.
# init is the warm start of mvsusie::fit (init_b, init_V); mvs_susie_start() builds it
# from the credible sets of the two independent SuSiE fits with the binary's merge rule
# (--mvsusie-start), and mvs_susie_sets() reads those sets from a '.susie.cs' table.
# Not in the binary, so not validated: est_resid = "diag", mixture-weight EM (est_w),
# non-uniform location prior (loc_w).

mvs_canonical <- function() {
    U <- list(trait1_only = diag(c(1, 0)), trait2_only = diag(c(0, 1)))
    for (r in c(0, .25, .5, .75, 1)) U[[paste0("shared_r", r)]] <- matrix(c(1, r, r, 1), 2)
    U
}

# Patterns from a '.mvsusie.prior.tsv.gz' style table (name, weight, var_trait1, cov_12, var_trait2).
mvs_patterns <- function(tab) {
    U <- lapply(seq_len(nrow(tab)), function(i)
        matrix(c(tab$var_trait1[i], tab$cov_12[i], tab$cov_12[i], tab$var_trait2[i]), 2))
    names(U) <- tab$name
    list(U = U, w = tab$weight)
}

.mvs_pinv <- function(U) {
    e <- eigen(U, symmetric = TRUE)
    k <- e$values > 1e-12 * max(e$values, 1e-300)
    list(inv = e$vectors[, k, drop = FALSE] %*% (t(e$vectors[, k, drop = FALSE]) / e$values[k]), rank = sum(k))
}
.mvs_lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }

# Sufficient statistics as the binary builds them: covariate-adjusted genotypes G
# (n x p) and traits Y (n x 2); columns centred and scaled to unit SD (n - 1);
# zero-variance columns are dropped (their indices in 'usable').
mvs_suff <- function(G, Y) {
    G <- as.matrix(G) * 1.0
    sdg <- apply(G, 2, sd)
    usable <- which(sdg > 0)
    Xs <- scale(G[, usable, drop = FALSE])
    Y <- scale(Y, scale = FALSE)
    trait_sd <- sqrt(colSums(Y^2) / (nrow(Y) - 1))
    Ys <- sweep(Y, 2, trait_sd, "/")
    list(XtX = crossprod(Xs), XtY = crossprod(Xs, Ys), YtY = crossprod(Ys), n = nrow(G),
         usable = usable, col_sd = sdg[usable], trait_sd = trait_sd, R = cor(Xs),
         corr = sum(Ys[, 1] * Ys[, 2]) / (nrow(G) - 1))
}

# One single-effect update at scale V. score: p x 2 (X'R), d = x_j'x_j (common).
.mvs_ser <- function(score, d, Sigma, V, U, logw, logpi, moments = TRUE) {
    p <- nrow(score); K <- length(U); Sd <- Sigma / d; Sdi <- solve(Sd); bhat <- score / d
    lb <- matrix(0, p, K); post <- vector("list", K)
    for (k in seq_len(K)) {
        A <- V * U[[k]]; Ti <- solve(A + Sd)
        lb[, k] <- logw[k] + 0.5 * (determinant(Sd)$modulus - determinant(A + Sd)$modulus) +
            0.5 * rowSums((bhat %*% (Sdi - Ti)) * bhat)
        post[[k]] <- list(M = A %*% Ti, S1 = A - A %*% Ti %*% A)
    }
    lbj <- apply(lb, 1, .mvs_lse)
    lbf <- .mvs_lse(lbj + logpi)
    if (!moments) return(list(lbf = lbf))
    loc <- exp(lbj + logpi - lbf); cond <- exp(lb - lbj)
    B <- matrix(0, p, 2); Ebb <- matrix(0, 2, 2); emq <- 0; emr <- 0
    first <- matrix(0, p, 2); second <- matrix(0, p, 2); zero <- matrix(0, p, 2)
    neg <- matrix(0, p, 2); pos <- matrix(0, p, 2); act <- numeric(p); trait_act <- matrix(0, p, 2)
    ll <- lb - rep(logw, each = p)
    for (k in seq_len(K)) {
        pk <- .mvs_pinv(U[[k]])
        if (!pk$rank) { zero <- zero + cond[, k]; next }
        mu <- bhat %*% t(post[[k]]$M); S1 <- post[[k]]$S1; jw <- loc * cond[, k]
        B <- B + jw * mu
        Ebb <- Ebb + crossprod(mu * jw, mu) + sum(jw) * S1
        emq <- emq + sum(jw * rowSums((mu %*% pk$inv) * mu)) + sum(jw) * sum(pk$inv * S1)
        emr <- emr + sum(jw) * pk$rank
        act <- act + cond[, k]
        for (t in 1:2) {
            if (U[[k]][t, t] <= 0) { zero[, t] <- zero[, t] + cond[, k]; next }
            trait_act[, t] <- trait_act[, t] + jw
            first[, t] <- first[, t] + cond[, k] * mu[, t]
            second[, t] <- second[, t] + cond[, k] * (mu[, t]^2 + S1[t, t])
            z <- mu[, t] / sqrt(S1[t, t])
            neg[, t] <- neg[, t] + cond[, k] * pnorm(-z); pos[, t] <- pos[, t] + cond[, k] * pnorm(z)
        }
    }
    m1 <- first / pmax(act, 1e-300)
    # single-trait log BF at the signal's variants (mvsusieR lbf_outcome): no location prior
    lbf_trait <- sapply(1:2, function(t) {
        tau <- d * V * sum(exp(logw) * sapply(U, function(u) u[t, t])) / Sigma[t, t]
        sum(loc * (0.5 * score[, t]^2 / (d * Sigma[t, t]) * tau / (1 + tau) - 0.5 * log1p(tau)))
    })
    list(lbf_trait = lbf_trait, clfsr = zero + pmin(neg, pos), lbf = lbf, lbf_variable = lbj, loc = loc, cond = cond, nonnull = loc * act, B = B,
         bxxb = d * Ebb, Vem = if (emr > 0) emq / emr else 0, emr = emr,
         pattern = colSums(loc * cond), lfsr = colSums(loc * (zero + pmin(neg, pos))),
         mean = m1, sd = sqrt(pmax(0, second / pmax(act, 1e-300) - m1^2)), trait_act = trait_act, ll = ll)
}

# Sigma: residual covariance of the standardized traits (default: their correlation).
mvs_fit <- function(s, U = mvs_canonical(), w = rep(1 / length(U), length(U)),
                    Sigma = matrix(c(1, s$corr, s$corr, 1), 2), L = 10, tol = 1e-3, max_iter = 1000,
                    init = NULL, est_resid = c("none", "full", "diag"), est_w = FALSE, loc_w = NULL,
                    warmup = 10, prior_tol = 1e-9) {
    est_resid <- match.arg(est_resid)
    keep <- w > 0; U <- U[keep]; w <- w[keep] / sum(w[keep])
    XtX <- s$XtX; XtY <- s$XtY; YtY <- s$YtY; n <- s$n
    p <- nrow(XtX); d <- mean(diag(XtX)); K <- length(U); L <- min(L, p)
    logpi <- if (is.null(loc_w)) rep(-log(p), p) else log(loc_w / sum(loc_w))
    V <- rep(1, L); B <- replicate(L, matrix(0, p, 2), simplify = FALSE)
    if (!is.null(init)) for (l in seq_len(min(L, length(init$B)))) { B[[l]] <- init$B[[l]]; V[l] <- init$V[l] }
    XB <- lapply(B, function(b) XtX %*% b); tot <- Reduce(`+`, XB)
    S <- vector("list", L); lbf <- numeric(L); KL <- numeric(L)
    bxxb <- replicate(L, matrix(0, 2, 2), simplify = FALSE)
    elbo <- numeric(0); prev <- -Inf; conv <- FALSE
    for (it in seq_len(max_iter)) {
        Si <- solve(Sigma); logw <- log(w); gain <- 0; pruned <- 0
        for (l in seq_len(L)) {
            if (V[l] == 0) next
            tot <- tot - XB[[l]]; score <- XtY - tot
            r <- .mvs_ser(score, d, Sigma, V[l], U, logw, logpi)
            Vnew <- r$Vem
            if (sum(r$nonnull) <= 0 || Vnew <= 0 ||
                (it > warmup && .mvs_ser(score, d, Sigma, Vnew, U, logw, logpi, FALSE)$lbf <= 0)) {
                pruned <- pruned + r$lbf
                V[l] <- 0; B[[l]][] <- 0; XB[[l]][] <- 0; lbf[l] <- 0; KL[l] <- 0; bxxb[[l]][] <- 0
                S[l] <- list(NULL)
            } else {
                B[[l]] <- r$B; XB[[l]] <- XtX %*% r$B; lbf[l] <- r$lbf; bxxb[[l]] <- r$bxxb; S[[l]] <- r
                KL[l] <- -r$lbf + sum(Si * crossprod(r$B, score)) - 0.5 * sum(Si * r$bxxb)
                ratio <- Vnew / V[l]; gain <- gain + 0.5 * r$emr * (ratio - 1 - log(ratio)); V[l] <- Vnew
            }
            tot <- tot + XB[[l]]
        }
        Bs <- Reduce(`+`, B)
        ERR <- YtY - crossprod(Bs, XtY) - crossprod(XtY, Bs) + crossprod(Bs, XtX %*% Bs)
        for (l in seq_len(L)) ERR <- ERR + bxxb[[l]] - crossprod(B[[l]], XB[[l]])
        ERR <- (ERR + t(ERR)) / 2
        if (est_w) for (rep in 1:50) {
            num <- numeric(K)
            for (l in which(V > 0)) {
                a <- S[[l]]$ll + rep(log(w), each = p); a <- exp(a - apply(a, 1, .mvs_lse))
                num <- num + colSums(S[[l]]$loc * a)
            }
            if (sum(num) <= 0) break
            wn <- pmax(num / sum(num), 1e-12); wn <- wn / sum(wn)
            done <- max(abs(wn - w)) < 1e-8; w <- wn
            if (done) break
        }
        el0 <- -n * log(2 * pi) - n / 2 * as.numeric(determinant(Sigma)$modulus) - 0.5 * sum(Si * ERR) - sum(KL)
        # The new Sigma maximizes the bound at this posterior; el0 + sgain is the bound at it.
        sgain <- 0
        if (est_resid != "none") {
            Sn <- if (est_resid == "full") ERR / n else diag(diag(ERR) / n)
            if (is.finite(det(Sn)) && det(Sn) > 1e-12) {
                sgain <- n / 2 * as.numeric(determinant(Sigma)$modulus - determinant(Sn)$modulus) -
                    0.5 * sum((solve(Sn) - Si) * ERR)
                Sigma <- Sn
            }
        }
        elbo <- c(elbo, el0 + gain + sgain)
        ref <- el0 + pruned + sgain
        if (it > 1 && ref - prev < tol) { conv <- TRUE; break }
        prev <- ref
    }
    live <- which(V > prior_tol)
    alpha <- nonnull <- lbfv <- matrix(0, L, p); pat <- matrix(NA, L, K, dimnames = list(NULL, names(U)))
    lfsr <- matrix(NA, L, 2); mean <- sd <- array(0, c(L, p, 2)); tact <- array(0, c(L, p, 2))
    lbf_trait <- matrix(NA, L, 2); clfsr <- array(1, c(L, p, 2)); assignment <- matrix(0, L, p)
    # log BF of the single effect under each pattern alone (no pattern weight):
    # lbf[l] = lse(log w + pattern_lbf[l, ]), pattern[l, ] = w * exp(pattern_lbf[l, ] - lbf[l])
    plbf <- matrix(NA, L, K, dimnames = list(NULL, names(U)))
    for (l in live) {
        r <- S[[l]]
        plbf[l, ] <- apply(r$ll + logpi, 2, .mvs_lse)
        nonnull[l, ] <- r$nonnull; alpha[l, ] <- r$nonnull / sum(r$nonnull); lbfv[l, ] <- r$lbf_variable
        pat[l, ] <- r$pattern; lfsr[l, ] <- r$lfsr; mean[l, , ] <- r$mean; sd[l, , ] <- r$sd; tact[l, , ] <- r$trait_act
        lbf_trait[l, ] <- r$lbf_trait; clfsr[l, , ] <- r$clfsr; assignment[l, ] <- r$loc
    }
    lbf[-live] <- 0
    f <- list(V = V, lbf = lbf, alpha = alpha, nonnull = nonnull, trait_active = tact, lbf_variable = lbfv,
              pattern = pat, pattern_lbf = plbf, lfsr = lfsr, lbf_trait = lbf_trait, clfsr = clfsr, assignment = assignment, mean = mean, sd = sd, elbo = elbo, niter = it, converged = conv,
              Sigma = Sigma, ERR = ERR, w = w, B = B)
    c(f, mvs_snp(f, s))
}

# SNP-level summaries over the signals in 'keep' (default: all fitted signals).
mvs_snp <- function(f, s, keep = which(f$V > 1e-9)) {
    pip <- function(q) 1 - apply(1 - q[keep, , drop = FALSE], 2, prod)
    pip1 <- pip(f$trait_active[, , 1]); pip2 <- pip(f$trait_active[, , 2]); pip_any <- pip(f$nonnull)
    list(pip_any = pip_any, pip_trait1 = pip1, pip_trait2 = pip2,
         pip_both = pmax(0, pmin(pmin(pip1, pip2), pip1 + pip2 - pip_any)),
         # per-variant lfsr as mvsusieR: 1 - max_l Pr(location = j) * (1 - conditional lfsr)
         snp_lfsr = sapply(1:2, function(t) pmax(1e-20, 1 - apply(
             rbind(0, (f$assignment * (1 - f$clfsr[, , t]))[keep, , drop = FALSE]), 2, max))),
         # posterior mean effect per ALT allele and trait unit
         mean_beta = sapply(1:2, function(t)
             colSums(f$nonnull[keep, , drop = FALSE] * f$mean[keep, , t]) * s$trait_sd[t] / s$col_sd))
}

# Signals counted in the binary's SNP-level PIPs: those with a pure credible set
# (also one that duplicates an earlier set) or component lbf >= min_lbf; 0 keeps all.
mvs_eligible <- function(f, R, min_lbf = 2, coverage = 0.95, min_abs_corr = 0.5) {
    live <- which(f$V > 1e-9)
    if (min_lbf <= 0) return(live)
    sort(union(as.integer(names(.mvs_sets(f, R, coverage, min_abs_corr))), live[f$lbf[live] >= min_lbf]))
}

# Credible sets as susieR (coverage, then purity on the genotype correlation).
mvs_cs <- function(f, R, coverage = 0.95, min_abs_corr = 0.5) {
    out <- .mvs_sets(f, R, coverage, min_abs_corr)
    out[!duplicated(out)]
}
.mvs_sets <- function(f, R, coverage, min_abs_corr) {
    out <- list()
    for (l in which(f$V > 1e-9)) {
        o <- order(f$alpha[l, ], decreasing = TRUE)
        k <- which(cumsum(f$alpha[l, o]) >= coverage - 1e-12)[1]
        set <- sort(o[seq_len(k)])
        if (min(abs(R[set, set])) >= min_abs_corr) out[[as.character(l)]] <- set
    }
    out
}

# Start of the joint fit from the credible sets of the two independent SuSiE fits.
# sets: list of list(trait, set = variant indices, b = posterior mean coefficients of
# all p variants, V = second moment of the effect, lbf), standardized genotypes and
# traits, in the order trait 1 then trait 2, each in credible-set order.
# Merge rule (as build_susie_start in mvsusie_region.cpp): trait-1 sets in descending
# lbf, each taking the unmerged trait-2 set that shares a variant with it and has the
# largest lbf; a merged slot has both columns, the larger V and the summed lbf. Slots
# in descending lbf, at most L.
mvs_susie_start <- function(sets, p, L = 10) {
    trait <- vapply(sets, function(z) z$trait, 1); lbf <- vapply(sets, function(z) z$lbf, 1)
    i1 <- which(trait == 1); i2 <- which(trait == 2)
    partner <- integer(length(sets)); taken <- logical(length(sets))
    for (i in i1[order(-lbf[i1])]) {
        hit <- i2[!taken[i2] & vapply(sets[i2], function(z) length(intersect(z$set, sets[[i]]$set)) > 0, TRUE)]
        if (length(hit)) { partner[i] <- hit[which.max(lbf[hit])]; taken[partner[i]] <- TRUE }
    }
    slots <- list()
    for (i in c(i1, i2[!taken[i2]])) {
        b <- matrix(0, p, 2); b[, trait[i]] <- sets[[i]]$b; V <- sets[[i]]$V; score <- lbf[i]
        if (partner[i]) { b[, 2] <- sets[[partner[i]]]$b; V <- max(V, sets[[partner[i]]]$V); score <- score + lbf[partner[i]] }
        slots[[length(slots) + 1]] <- list(b = b, V = V, lbf = score)
    }
    if (!length(slots)) return(NULL)
    o <- order(-vapply(slots, function(z) z$lbf, 1)); o <- o[seq_len(min(L, length(o)))]
    list(B = lapply(slots[o], function(z) z$b), V = vapply(slots[o], function(z) z$V, 1))
}

# The sets for mvs_susie_start() from the binary's '.susie.cs' table (standardized
# design). Only the members of each set are listed there, with six digits, so b and V
# miss the mass outside the set: a start close to the binary's, not equal to it.
mvs_susie_sets <- function(cs, variants, traits, trait_sd) {
    sets <- list()
    for (t in 1:2) for (id in sort(unique(cs$cs_id[cs$trait == traits[t]]))) {
        rows <- cs[cs$trait == traits[t] & cs$cs_id == id, ]
        j <- match(rows$variant, variants)
        b <- numeric(length(variants)); b[j] <- rows$alpha * rows$mu / trait_sd[t]
        sets[[length(sets) + 1]] <- list(trait = t, id = id, set = j, b = b,
                                         V = sum(rows$alpha * rows$mu2) / trait_sd[t]^2, lbf = rows$cs_lbf[1])
    }
    sets
}
