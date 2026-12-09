# Package-free R reference for FinemappingMR with an estimated residual covariance
# (--fmmr-residual estimate), ratio start, ELBO stopping rule (--fmmr-gamma-tol 0).
# Inputs as in the binary: z-scores of the adjusted traits, in-sample LD R, n, and the
# correlation r of the two adjusted traits.

fmr_log_bf <- function(v, prec, s2) {
    cv <- v / (1 + v * prec)
    -0.5 * log1p(v * prec) + 0.5 * cv * max(s2) + log(mean(exp((s2 - max(s2)) * 0.5 * cv)))
}

# Golden-section search on log V in [-30, 0], compared with the previous value and 0.
fmr_estimate_prior <- function(s2, prec, old) {
    if (max(s2) <= prec) return(0)
    ratio <- 0.61803398874989485; lo <- -30; hi <- 0
    u <- hi - ratio * (hi - lo); w <- lo + ratio * (hi - lo)
    fu <- fmr_log_bf(exp(u), prec, s2); fw <- fmr_log_bf(exp(w), prec, s2)
    while (hi - lo > 1e-7) {
        if (fu > fw) { hi <- w; w <- u; fw <- fu; u <- hi - ratio * (hi - lo); fu <- fmr_log_bf(exp(u), prec, s2) }
        else { lo <- u; u <- w; fu <- fw; w <- lo + ratio * (hi - lo); fw <- fmr_log_bf(exp(w), prec, s2) }
    }
    v <- exp((lo + hi) / 2); best <- fmr_log_bf(v, prec, s2)
    if (fmr_log_bf(old, prec, s2) > best) { v <- old; best <- fmr_log_bf(old, prec, s2) }
    if (best > 0) v else 0
}

fmr_family <- function(L, p)
    list(alpha = matrix(0, L, p), mu = matrix(0, L, p), mu2 = matrix(0, L, p), V = rep(.2, L), kl = numeric(L))

# One pass over the single effects of a family, given the score with the other family removed.
fmr_update <- function(f, score, prec, R) {
    p <- ncol(R)
    for (l in seq_along(f$V)) {
        s <- score - prec * drop(R %*% colSums(f$alpha[-l, , drop = FALSE] * f$mu[-l, , drop = FALSE]))
        f$V[l] <- fmr_estimate_prior(s^2, prec, f$V[l])
        if (f$V[l] == 0) { f$alpha[l, ] <- f$mu[l, ] <- f$mu2[l, ] <- 0; f$kl[l] <- 0; next }
        cv <- f$V[l] / (1 + prec * f$V[l])
        w <- exp((s^2 - max(s^2)) * 0.5 * cv); w <- w / sum(w)
        f$alpha[l, ] <- w; f$mu[l, ] <- cv * s; f$mu2[l, ] <- (cv * s)^2 + cv
        f$kl[l] <- 0.5 * (1 + log(cv / f$V[l]) - sum(w * f$mu2[l, ]) / f$V[l]) - sum(w[w > 0] * log(p * w[w > 0]))
    }
    f
}
fmr_mean <- function(f) colSums(f$alpha * f$mu)
# E[b'Rb]
fmr_quad <- function(f, R) {
    m <- fmr_mean(f); cm <- f$alpha * f$mu
    max(0, drop(m %*% R %*% m) + sum(f$alpha * f$mu2) - sum(cm * (cm %*% R)))
}
fmr_pip <- function(f) 1 - apply(1 - f$alpha[f$V > 1e-9, , drop = FALSE], 2, prod)

fmr_estimate <- function(zx, zy, R, n, r, L = 10, tol = 1e-4, max_iter = 1000, start_max_iter = 100) {
    p <- length(zx); rn <- sqrt(n); prior <- 1e6
    b <- fmr_family(min(L, p), p); a <- fmr_family(min(L, p), p)
    g <- 0; gv <- 0
    S <- matrix(c(1, r, r, 1), 2); O <- solve(S)
    gamma_update <- function() {
        if (max(b$V) == 0) { g <<- 0; gv <<- prior; return(invisible()) }
        bm <- fmr_mean(b); bb <- fmr_quad(b, R); ba <- sum(bm * drop(R %*% fmr_mean(a)))
        gv <<- 1 / (1 / prior + n * O[2, 2] * bb)
        g <<- gv * (rn * sum(bm * (O[2, 2] * zy + O[1, 2] * zx)) - n * O[1, 2] * bb - n * O[2, 2] * ba)
    }
    moments <- function() {
        bm <- fmr_mean(b); am <- fmr_mean(a); bb <- fmr_quad(b, R); ba <- sum(bm * drop(R %*% am))
        ym <- g * bm + am
        exx <- 1 - 2 * sum(bm * zx) / rn + bb
        eyy <- 1 - 2 * sum(ym * zy) / rn + (g^2 + gv) * bb + 2 * g * ba + fmr_quad(a, R)
        exy <- r - (sum(bm * zy) + sum(ym * zx)) / rn + g * bb + ba
        matrix(c(exx, exy, exy, eyy), 2)
    }
    # Exposure-only pass with its own residual variance.
    sx <- 1; previous <- -Inf
    for (it in seq_len(start_max_iter)) {
        b <- fmr_update(b, rn * zx / sx, n / sx, R)
        sx <- 1 - 2 * sum(fmr_mean(b) * zx) / rn + fmr_quad(b, R)
        e <- -0.5 * n * (log(sx) + 1) + sum(b$kl)
        if (abs(e - previous) < tol) break
        previous <- e
    }
    gamma_update()
    S <- moments(); O <- solve(S)
    previous <- -Inf; converged <- FALSE; trace <- numeric()
    for (iter in seq_len(max_iter)) {
        a <- fmr_update(a, rn * (O[2, 2] * zy + O[1, 2] * zx) - n * (O[2, 2] * g + O[1, 2]) * drop(R %*% fmr_mean(b)), n * O[2, 2], R)
        b <- fmr_update(b, rn * ((O[1, 1] + g * O[1, 2]) * zx + (O[1, 2] + g * O[2, 2]) * zy) -
                           n * (O[1, 2] + g * O[2, 2]) * drop(R %*% fmr_mean(a)),
                        n * (O[1, 1] + 2 * g * O[1, 2] + (g^2 + gv) * O[2, 2]), R)
        gamma_update()
        E <- moments(); S <- E; O <- solve(S)
        elbo <- -0.5 * n * (log(det(S)) + sum(O * E)) + sum(b$kl) + sum(a$kl) +
                0.5 * (1 + log(gv / prior) - (gv + g^2) / prior)
        trace <- c(trace, elbo)
        if (abs(previous - elbo) < tol) { converged <- TRUE; break }
        previous <- elbo
    }
    list(gamma = g, gamma_var = gv, resid_var_x = S[1, 1], resid_var_y = S[2, 2], resid_corr = S[1, 2] / sqrt(S[1, 1] * S[2, 2]),
         elbo = elbo, trace = trace, niter = iter, converged = converged, start_sweeps = it,
         pip_b = fmr_pip(b), pip_a = fmr_pip(a), V_b = b$V, V_a = a$V)
}
