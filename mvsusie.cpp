#include "mvsusie.h"
#include "qgenlib/qgen_error.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace mvsusie {
namespace {

using Eigen::Matrix2d;
using Eigen::MatrixXd;
using Eigen::Vector2d;
using Eigen::VectorXd;

constexpr double neg_inf = -std::numeric_limits<double>::infinity();
constexpr double prior_tol = 1e-9;

// In these coordinates the paired error covariance is I and each prior is
// diagonal. The same eigensystem works for every SNP, sample size and scale;
// in particular, singleton and rank-one patterns require no matrix inverse.
struct Geometry {
    Vector2d eigenvalues;
    Matrix2d rotations;     // coefficients in the whitened trait coordinates
    Matrix2d original_axes; // coefficients on the input phenotype scales
    Vector2d trait_variance;
    Eigen::Vector2i support;
    int rank;
    double log_weight;
};

std::vector<Geometry> prepare_prior(const std::vector<Pattern>& patterns, const Matrix2d& chol) {
    const Matrix2d whitening = chol.triangularView<Eigen::Lower>().solve(Matrix2d::Identity());
    double total = 0;
    for (const auto& pattern : patterns) total += pattern.weight;
    if (patterns.empty() || !std::isfinite(total) || total <= 0)
        error("mvSuSiE: the covariance mixture requires positive total prior weight");
    std::vector<Geometry> prior;
    bool has_signal = false;
    for (const auto& pattern : patterns) {
        const Matrix2d& U = pattern.covariance;
        if (!U.allFinite() || !U.isApprox(U.transpose()) || U.diagonal().minCoeff() < 0 ||
            !std::isfinite(pattern.weight) || pattern.weight < 0)
            error("mvSuSiE: invalid covariance pattern or weight for %s", pattern.name.c_str());
        Geometry g;
        g.trait_variance = U.diagonal();
        g.support = (g.trait_variance.array() > 0).cast<int>();
        g.log_weight = pattern.weight > 0 ? std::log(pattern.weight / total) : neg_inf;
        const double s1 = std::sqrt(U(0, 0)), s2 = std::sqrt(U(1, 1));
        Matrix2d root = Matrix2d::Zero();
        root(0, 0) = s1;
        root(1, 1) = s2;
        g.rank = g.support.sum();
        if (g.rank < 2) {
            if (U(0, 1) != 0)
                error("mvSuSiE: zero prior variance with nonzero covariance in %s", pattern.name.c_str());
        } else {
            double corr = (U(0, 1) / s1) / s2;
            if (std::abs(corr) > 1.0 + 32 * std::numeric_limits<double>::epsilon())
                error("mvSuSiE: covariance pattern %s is not positive semidefinite", pattern.name.c_str());
            if (std::abs(corr) >= 1.0 - 2 * std::numeric_limits<double>::epsilon()) {
                corr = std::copysign(1., corr);
                g.rank = 1;
            }
            root(1, 0) = s2 * corr;
            root(1, 1) = s2 * std::sqrt((1.0 - corr) * (1.0 + corr));
        }

        // Factor the rectangular root, rather than dropping small eigenvalues
        // relative to the largest variance. A diagonal (1,1e-20) shape still
        // supports both traits. Recover the small singular value from det
        // when a numerical SVD loses its relative accuracy.
        Eigen::JacobiSVD<Matrix2d> svd(whitening * root, Eigen::ComputeFullU | Eigen::ComputeFullV);
        g.rotations = svd.matrixU();
        g.original_axes.setZero();
        g.eigenvalues.setZero();
        for (int a = 0; a < g.rank; ++a) {
            double value = svd.singularValues()(a);
            if (a == 1)
                value = (root(0, 0) / svd.singularValues()(0)) * root(1, 1) / (chol(0, 0) * chol(1, 1));
            g.eigenvalues(a) = value * value;
            if (!(value > 0) || !std::isfinite(g.eigenvalues(a)) || g.eigenvalues(a) == 0)
                error("mvSuSiE: covariance pattern %s exceeds the representable scale", pattern.name.c_str());
            g.original_axes.col(a) = (root * svd.matrixV().col(a)) / value;
        }
        if (g.rank && pattern.weight > 0) has_signal = true;
        prior.push_back(g);
    }
    if (!has_signal) error("mvSuSiE: at least one non-null covariance pattern needs positive weight");
    return prior;
}

struct GaussianUpdate {
    Vector2d mean;
    Vector2d variance;
    double lbf;
};

GaussianUpdate update_pattern(const Geometry& g, const Vector2d& score, double d, double scale) {
    // score = X_j'R on the whitened scale and d = X_j'X_j.
    GaussianUpdate u;
    const Vector2d rotated = g.rotations.transpose() * score;
    u.lbf = 0.0;
    for (int a = 0; a < 2; ++a) {
        const double prior_var = scale * g.eigenvalues[a];
        const double ratio = prior_var * d;
        u.variance[a] = prior_var / (1.0 + ratio);
        u.mean[a] = u.variance[a] * rotated[a];
        u.lbf += 0.5 * (u.mean[a] * rotated[a] - std::log1p(ratio));
    }
    return u;
}

// A change of scale in the M step needs a fresh integrated likelihood for
// the comparison to a scale of zero. The model averages over both SNP and
// covariance component before taking its log.
double signal_lbf(const MatrixXd& score, const Eigen::ArrayXd& d, double scale,
                  const std::vector<Geometry>& prior, int n_usable) {
    VectorXd logbf = VectorXd::Constant(d.size(), neg_inf);
    VectorXd row(prior.size());
    for (int j = 0; j < d.size(); ++j) {
        if (d(j) == 0) continue;
        const Vector2d x = score.row(j).transpose();
        for (int k = 0; k < row.size(); ++k)
            row(k) = prior[k].log_weight + update_pattern(prior[k], x, d(j), scale).lbf;
        const double peak = row.maxCoeff();
        logbf(j) = peak + std::log((row.array() - peak).exp().sum());
    }
    const double peak = logbf.maxCoeff();
    return peak + std::log((logbf.array() - peak).exp().sum() / n_usable);
}

void clear_signal(Result& res, int l) {
    res.location.alpha.row(l).setZero();
    res.location.lbf_variable.row(l).setZero();
    res.location.lbf(l) = 0;
    res.pattern_prob.row(l).setConstant(std::numeric_limits<double>::quiet_NaN());
    res.pattern_lbf.row(l).setConstant(std::numeric_limits<double>::quiet_NaN());
    res.lfsr.row(l).setConstant(std::numeric_limits<double>::quiet_NaN());
    res.lbf_trait.row(l).setZero();
    res.assignment.row(l).setZero();
    for (int t = 0; t < 2; ++t) {
        res.clfsr[t].row(l).setOnes();
        res.mean[t].row(l).setZero();
        res.sd[t].row(l).setZero();
        res.trait_alpha[t].row(l).setZero();
    }
}

// E step at the current scale, followed by the published rank-weighted EM
// update. b holds posterior mean coefficients including location uncertainty and
// second_moment the matching E[b'b] weighted by x_j'x_j, both in whitened
// phenotype units. Reported moments are on the original Y scale.
struct SweepCorrections {
    double pruned_logbf = 0.0;
    double em_elbo_gain = 0.0;
};

// Returns false when a posterior moment is not finite.
bool update_signal(Result& res, int l, const MatrixXd& score, const Eigen::ArrayXd& d,
                   const std::vector<Geometry>& prior, const Matrix2d& chol, int n_usable, bool check_null,
                   MatrixXd& b, VectorXd& nonnull, Matrix2d& second_moment, SweepCorrections& corrections) {
    const int p = score.rows(), K = prior.size();
    const double scale = res.location.V(l);
    auto lbf = res.location.lbf_variable.row(l);
    lbf.setConstant(neg_inf);
    MatrixXd log_weights(K, p);
    MatrixXd pattern_logbf = MatrixXd::Constant(K, p, neg_inf); // the same without the pattern weight
    const Vector2d residual_variance = chol.rowwise().squaredNorm();
    // prior variance of each trait's coefficient, averaged over the patterns
    Vector2d trait_prior = Vector2d::Zero();
    for (const Geometry& g : prior)
        if (g.log_weight > neg_inf) trait_prior += std::exp(g.log_weight) * scale * g.trait_variance;
    for (int j = 0; j < p; ++j) {
        if (d(j) == 0) continue;
        const Vector2d x = score.row(j).transpose();
        for (int k = 0; k < K; ++k) {
            pattern_logbf(k, j) = update_pattern(prior[k], x, d(j), scale).lbf;
            log_weights(k, j) = prior[k].log_weight + pattern_logbf(k, j);
        }
        const double peak = log_weights.col(j).maxCoeff();
        lbf(j) = peak + std::log((log_weights.col(j).array() - peak).exp().sum());
    }
    for (int k = 0; k < K; ++k) {
        const double top = pattern_logbf.row(k).maxCoeff();
        res.pattern_lbf(l, k) = top + std::log((pattern_logbf.row(k).array() - top).exp().sum() / n_usable);
    }
    const double peak = lbf.maxCoeff();
    VectorXd location = (lbf.array() - peak).exp().transpose();
    const double denominator = location.sum();
    location /= denominator;
    res.location.lbf(l) = peak + std::log(denominator / n_usable);
    res.assignment.row(l) = location.transpose();
    res.lbf_trait.row(l).setZero();
    for (int t = 0; t < 2; ++t) res.clfsr[t].row(l).setOnes();

    res.pattern_prob.row(l).setZero();
    res.lfsr.row(l).setZero();
    b.setZero();
    nonnull.setZero();
    second_moment.setZero();
    double em_quadratic = 0, em_rank = 0;
    for (int j = 0; j < p; ++j) {
        if (d(j) == 0) continue;
        const Vector2d x = score.row(j).transpose();
        const Vector2d x_original = chol * x;
        for (int t = 0; t < 2; ++t) {
            const double tau = d(j) * trait_prior(t) / residual_variance(t);
            const double z2 = x_original(t) * x_original(t) / (d(j) * residual_variance(t));
            res.lbf_trait(l, t) += location(j) * 0.5 * (z2 * tau / (1 + tau) - std::log1p(tau));
        }
        Vector2d first = Vector2d::Zero(), second = Vector2d::Zero();
        Vector2d neg = Vector2d::Zero(), pos = Vector2d::Zero(), zero = Vector2d::Zero();
        Vector2d activity = Vector2d::Zero();
        double active = 0;
        for (int k = 0; k < K; ++k) {
            const Geometry& g = prior[k];
            const double conditional = std::exp(log_weights(k, j) - lbf(j));
            const double joint = location(j) * conditional;
            res.pattern_prob(l, k) += joint;
            if (conditional == 0) continue;
            if (!g.rank) {
                zero.array() += conditional;
                continue;
            }
            const GaussianUpdate u = update_pattern(g, x, d(j), scale);
            active += conditional;
            Vector2d raw_mean = g.original_axes * u.mean;
            Vector2d raw_var = g.original_axes.array().square().matrix() * u.variance;
            for (int t = 0; t < 2; ++t) {
                if (!g.support(t)) raw_mean(t) = raw_var(t) = 0.0;
            }
            first += conditional * raw_mean;
            second += conditional * (raw_var + raw_mean.cwiseAbs2());
            const Vector2d rotated_mean = g.rotations * u.mean;
            b.row(j) += joint * rotated_mean.transpose();
            second_moment += (joint * d(j)) * (rotated_mean * rotated_mean.transpose() +
                                               g.rotations * u.variance.asDiagonal() * g.rotations.transpose());
            em_rank += joint * g.rank;
            for (int a = 0; a < 2; ++a) {
                if (g.eigenvalues(a) > 0)
                    em_quadratic += joint * (u.mean(a) * u.mean(a) + u.variance(a)) / g.eigenvalues(a);
            }
            for (int t = 0; t < 2; ++t) {
                if (!g.support(t)) {
                    zero(t) += conditional;
                } else {
                    activity(t) += joint;
                    const double signed_z = raw_mean(t) / std::sqrt(2.0 * raw_var(t));
                    neg(t) += 0.5 * conditional * std::erfc(signed_z);
                    pos(t) += 0.5 * conditional * std::erfc(-signed_z);
                }
            }
        }
        nonnull(j) = location(j) * active;
        for (int t = 0; t < 2; ++t) {
            const double mu = active > 0 ? first(t) / active : 0;
            res.mean[t](l, j) = mu;
            res.sd[t](l, j) = active > 0 ? std::sqrt(std::max(0.0, second(t) / active - mu * mu)) : 0;
            res.trait_alpha[t](l, j) = activity(t);
            res.clfsr[t](l, j) = zero(t) + std::min(neg(t), pos(t));
            res.lfsr(l, t) += location(j) * res.clfsr[t](l, j);
        }
    }
    res.location.V(l) = em_rank > 0 ? em_quadratic / em_rank : 0;
    const double mass = nonnull.sum();
    if (!std::isfinite(res.location.V(l)) || !std::isfinite(mass) || !res.lfsr.row(l).allFinite() ||
        !res.lbf_trait.row(l).allFinite())
        return false;
    if (mass <= 0 || res.location.V(l) <= 0 ||
        (check_null && signal_lbf(score, d, res.location.V(l), prior, n_usable) <= 0)) {
        corrections.pruned_logbf += res.location.lbf(l);
        res.location.V(l) = 0;
        b.setZero();
        nonnull.setZero();
        second_moment.setZero();
        clear_signal(res, l);
    } else {
        const double ratio = res.location.V(l) / scale;
        corrections.em_elbo_gain += 0.5 * em_rank * (ratio - 1.0 - std::log(ratio));
        res.location.alpha.row(l) = nonnull.transpose() / mass;
    }
    return true;
}

} // namespace

Result fit(susie::SusieDesign& design, const MatrixXd& Y, const MatrixXd& XtY,
           const std::vector<Pattern>& patterns, const FitOptions& options) {
    const int n = design.n(), p = design.p(), n_usable = p - design.n_unusable();
    if (n < 2 || n_usable < 1 || Y.rows() != n || Y.cols() != 2 || XtY.rows() != p || XtY.cols() != 2 ||
        !Y.allFinite() || !XtY.allFinite() || options.L < 1 || options.max_iter < 1 ||
        !std::isfinite(options.tol) || options.tol <= 0)
        error("mvSuSiE: invalid two-trait data or fit options");
    const int L = std::min(options.L, n_usable);
    const int n_init = static_cast<int>(options.init_b.size());
    if (n_init > L || options.init_V.size() != n_init)
        error("mvSuSiE: the start has %d signals and %d prior scales for %d slots", n_init,
              static_cast<int>(options.init_V.size()), L);
    for (int l = 0; l < n_init; ++l) {
        const MatrixXd& start = options.init_b[l];
        if (start.rows() != p || start.cols() != 2 || !start.allFinite() || !(options.init_V(l) > 0) ||
            !std::isfinite(options.init_V(l)))
            error("mvSuSiE: invalid start for signal %d", l + 1);
    }

    // State between updates is kept in the units of Y, so that the residual
    // covariance may change from one sweep to the next. Whitened quantities are
    // formed at use.
    Matrix2d sigma = options.residual_covariance;
    const Matrix2d YtY = Y.transpose() * Y;
    Matrix2d chol, whiten;
    std::vector<Geometry> prior;
    MatrixXd XtW;
    double null_ll = 0;
    auto set_residual = [&](const Matrix2d& value) {
        Eigen::LLT<Matrix2d> llt(value);
        if (!value.allFinite() || !value.isApprox(value.transpose()) || llt.info() != Eigen::Success) return false;
        sigma = value;
        chol = llt.matrixL();
        whiten = chol.triangularView<Eigen::Lower>().solve(Matrix2d::Identity());
        prior = prepare_prior(patterns, chol);
        XtW.noalias() = XtY * whiten.transpose();
        null_ll = -n * (std::log(2.0 * std::acos(-1.0)) + std::log(chol(0, 0) * chol(1, 1))) -
                  0.5 * (whiten * YtY * whiten.transpose()).trace();
        return true;
    };
    if (!set_residual(sigma)) error("mvSuSiE: paired residual covariance must be positive definite");

    Result out;
    auto& loc = out.location;
    loc.V = VectorXd::Ones(L); // initial prior variance scalar of MashRegression
    loc.alpha = MatrixXd::Zero(L, p);
    loc.lbf_variable = MatrixXd::Zero(L, p);
    loc.lbf = VectorXd::Zero(L);
    out.pattern_prob = MatrixXd::Zero(L, patterns.size());
    out.pattern_lbf = MatrixXd::Constant(L, patterns.size(), std::numeric_limits<double>::quiet_NaN());
    out.lfsr = MatrixXd::Zero(L, 2);
    out.lbf_trait = MatrixXd::Zero(L, 2);
    out.assignment = MatrixXd::Zero(L, p);
    for (int t = 0; t < 2; ++t) {
        out.clfsr[t] = MatrixXd::Ones(L, p);
        out.mean[t] = MatrixXd::Zero(L, p);
        out.sd[t] = MatrixXd::Zero(L, p);
        out.trait_alpha[t] = MatrixXd::Zero(L, p);
    }

    // With X'X each two-trait update is one p-by-p product instead of two
    // n-by-p products, which pays only while p < 2n. Use the Gram cached in
    // the design in that range; build a new one (n*p^2 flops, p^2 doubles,
    // threaded level-3 BLAS) only for p <= n and p <= gram_max_p.
    const bool use_gram = (design.has_XtX() && p < 2 * static_cast<long long>(n)) || (p <= n && p <= gram_max_p);
    const MatrixXd& projection = use_gram ? design.XtX() : design.X();
    const int rows = projection.rows();
    // Unstandardized design: X D^-1 and D^-1 X'X D^-1 are applied as products
    // with D^-1 (the inverse column SDs), so no scaled copy of X or X'X is made.
    const bool scaled = options.col_sd.size() > 0;
    Eigen::ArrayXd inv_sd, scaled_xtx;
    if (scaled) {
        if (options.col_sd.size() != p || !options.col_sd.allFinite() || options.col_sd.minCoeff() < 0)
            error("mvSuSiE: invalid column scales of the design");
        inv_sd = (options.col_sd.array() > 0).select(options.col_sd.array().inverse(), 0.0);
        scaled_xtx = design.xtx() * inv_sd.square();
    }
    const Eigen::ArrayXd& xtx = scaled ? scaled_xtx : design.xtx();
    const auto project = [&](const MatrixXd& coefficients, MatrixXd& result) {
        if (!scaled) {
            result.noalias() = projection * coefficients;
            return;
        }
        const MatrixXd per_allele = inv_sd.matrix().asDiagonal() * coefficients;
        result.noalias() = projection * per_allele;
        if (use_gram) result = inv_sd.matrix().asDiagonal() * result;
    };
    // b[l]: posterior mean coefficients; projected[l] = X'X b[l] (Gram) or X b[l];
    // bxxb[l] = E[b_l' X'X b_l].
    std::vector<MatrixXd> projected(L, MatrixXd::Zero(rows, 2));
    std::vector<MatrixXd> b(L, MatrixXd::Zero(p, 2));
    std::vector<Matrix2d> bxxb(L, Matrix2d::Zero());
    for (int l = 0; l < n_init; ++l) {
        b[l] = options.init_b[l];
        for (int j = 0; j < p; ++j)
            if (design.xtx()(j) == 0) b[l].row(j).setZero();
        loc.V(l) = options.init_V(l);
        project(b[l], projected[l]);
    }
    MatrixXd any_snp = MatrixXd::Zero(p, L);
    VectorXd b_at_partial = VectorXd::Zero(L);
    MatrixXd b_whitened(p, 2);
    Matrix2d second_moment;
    double previous_reference_elbo = neg_inf;
    bool warned_singular = false;
    for (int i = 0; i < options.max_iter; ++i) {
        SweepCorrections corrections;
        MatrixXd total = MatrixXd::Zero(rows, 2);
        for (const auto& effect : projected) total += effect;
        for (int l = 0; l < L; ++l) {
            if (loc.V(l) == 0) continue;
            total -= projected[l];
            MatrixXd score;
            if (use_gram)
                score = XtY - total;
            else
                score = design.crossprod(Y - total);
            if (scaled && !use_gram) score = inv_sd.matrix().asDiagonal() * score;
            const MatrixXd score_whitened = score * whiten.transpose();
            VectorXd nonnull(p);
            if (!update_signal(out, l, score_whitened, xtx, prior, chol, n_usable, i >= 10, b_whitened,
                               nonnull, second_moment, corrections)) {
                if (!options.soft_fail) error("mvSuSiE: non-finite posterior moment in signal %d", l + 1);
                out.failure = "non-finite posterior moment in signal " + std::to_string(l + 1);
                return out;
            }
            any_snp.col(l) = nonnull;
            b_at_partial(l) = (b_whitened.array() * (XtW - score_whitened).array()).sum();
            b[l].noalias() = b_whitened * chol.transpose();
            bxxb[l] = chol * second_moment * chol.transpose();
            project(b[l], projected[l]);
            total += projected[l];
        }

        // Cancel each single-effect expected quadratic in E[log likelihood]
        // against the same term in its KL. Remaining cross-effect terms use
        // the fitted means. As in the reference, each KL uses the prior scale
        // of that sweep's E-step (before its EM hyperparameter update).
        Matrix2d cross_effects = Matrix2d::Zero();
        for (int l = 0; l < L; ++l) {
            const MatrixXd& factor = use_gram ? b[l] : projected[l];
            cross_effects.noalias() += factor.transpose() * (total - projected[l]);
        }
        double objective = null_ll + loc.lbf.sum() + b_at_partial.sum() -
                           0.5 * (whiten * cross_effects * whiten.transpose()).trace();

        // Expected residual cross-product at this sweep's posterior.
        MatrixXd b_sum = MatrixXd::Zero(p, 2);
        for (const auto& effect : b) b_sum += effect;
        const Matrix2d fitted_cross = b_sum.transpose() * XtY;
        Matrix2d rss = YtY - fitted_cross - fitted_cross.transpose();
        if (use_gram)
            rss.noalias() += b_sum.transpose() * total;
        else
            rss.noalias() += total.transpose() * total;
        for (int l = 0; l < L; ++l) {
            rss += bxxb[l];
            if (use_gram)
                rss.noalias() -= b[l].transpose() * projected[l];
            else
                rss.noalias() -= projected[l].transpose() * projected[l];
        }
        out.expected_rss = 0.5 * (rss + rss.transpose());

        // The new residual covariance maximizes the bound at this posterior (the
        // KL terms do not depend on it), so adding its gain keeps the ELBO monotone.
        double residual_gain = 0.0;
        if (options.estimate_residual) {
            const Matrix2d previous_inverse = whiten.transpose() * whiten;
            const double previous_logdet = 2.0 * std::log(chol(0, 0) * chol(1, 1));
            const Matrix2d next = out.expected_rss / n;
            if (next.determinant() > 1e-12 && set_residual(next)) {
                residual_gain = 0.5 * n * (previous_logdet - 2.0 * std::log(chol(0, 0) * chol(1, 1))) -
                                0.5 * ((whiten.transpose() * whiten - previous_inverse) * out.expected_rss).trace();
            } else {
                if (!warned_singular)
                    warning("mvSuSiE: the estimated residual covariance is singular at iteration %d; keeping the previous value", i + 1);
                warned_singular = true;
            }
        }

        // The published stopping calculation uses the pre-EM scale. On the
        // sweep that prunes a slot the R implementation retains its old scalar
        // BF in the KL, then trims it before the next sweep (commit 9f28916,
        // single_effect_model.R). Preserve that convergence decision. For the
        // reported ELBO, use the fitted EM scales and genuine zero-effect KLs.
        const double ref_elbo = objective + residual_gain + corrections.pruned_logbf;
        const double fitted_elbo = objective + residual_gain + corrections.em_elbo_gain;
        if (!std::isfinite(fitted_elbo) || !std::isfinite(ref_elbo)) {
            if (!options.soft_fail) error("mvSuSiE: non-finite ELBO at iteration %d", i + 1);
            out.failure = "non-finite ELBO at iteration " + std::to_string(i + 1);
            return out;
        }
        loc.elbo.push_back(fitted_elbo);
        loc.niter = i + 1;
        if (i > 0 && ref_elbo - previous_reference_elbo < options.tol) {
            loc.converged = true;
            break;
        }
        previous_reference_elbo = ref_elbo;
    }
    out.residual_covariance = sigma;
    for (int l = 0; l < L; ++l) {
        if (loc.V(l) <= prior_tol) {
            clear_signal(out, l);
            any_snp.col(l).setZero();
        }
    }
    loc.pip.resize(p);
    for (int j = 0; j < p; ++j) {
        double log_absent = 0.0;
        for (int l = 0; l < L; ++l) log_absent += std::log1p(-std::min(1.0, any_snp(j, l)));
        loc.pip(j) = -std::expm1(log_absent);
    }
    out.active = any_snp.transpose();
    return out;
}

} // namespace mvsusie
