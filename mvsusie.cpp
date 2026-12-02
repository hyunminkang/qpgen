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
    res.lfsr.row(l).setConstant(std::numeric_limits<double>::quiet_NaN());
    res.outcome_lbf.row(l).setZero();
    for (int t = 0; t < 2; ++t) {
        res.mean[t].row(l).setZero();
        res.sd[t].row(l).setZero();
        res.trait_alpha[t].row(l).setZero();
    }
}

// E step at the current scale, followed by the published rank-weighted EM
// update. b stores posterior mean coefficients including location uncertainty,
// in whitened phenotype units. Reported moments are on the original Y scale.
struct SweepCorrections {
    double pruned_logbf = 0.0;
    double em_elbo_gain = 0.0;
};

void update_signal(Result& res, int l, const MatrixXd& score, const Eigen::ArrayXd& d,
                   const std::vector<Geometry>& prior, const Matrix2d& chol, int n_usable, bool check_null,
                   MatrixXd& b, VectorXd& nonnull, SweepCorrections& corrections) {
    const int p = score.rows(), K = prior.size();
    const double scale = res.location.V(l);
    auto lbf = res.location.lbf_variable.row(l);
    lbf.setConstant(neg_inf);
    MatrixXd log_weights(K, p);
    MatrixXd marginal(K, 2);
    Vector2d marginal_peak = Vector2d::Constant(neg_inf);
    MatrixXd marginal_logbf = MatrixXd::Constant(p, 2, neg_inf);
    const Vector2d residual_variance = chol.rowwise().squaredNorm();
    for (int j = 0; j < p; ++j) {
        if (d(j) == 0) continue;
        const Vector2d x = score.row(j).transpose();
        const Vector2d x_original = chol * x;
        for (int k = 0; k < K; ++k) {
            const Geometry& g = prior[k];
            log_weights(k, j) = g.log_weight + update_pattern(g, x, d(j), scale).lbf;
            for (int t = 0; t < 2; ++t) {
                const double v = scale * g.trait_variance(t) / residual_variance(t);
                const double shrink = v / (1 + d(j) * v);
                marginal(k, t) =
                    g.log_weight + 0.5 * (shrink * x_original(t) * x_original(t) / residual_variance(t) -
                                          std::log1p(d(j) * v));
            }
        }
        const double peak = log_weights.col(j).maxCoeff();
        lbf(j) = peak + std::log((log_weights.col(j).array() - peak).exp().sum());
        for (int t = 0; t < 2; ++t) {
            const double peak_t = marginal.col(t).maxCoeff();
            marginal_logbf(j, t) = peak_t + std::log((marginal.col(t).array() - peak_t).exp().sum());
            marginal_peak(t) = std::max(marginal_peak(t), marginal_logbf(j, t));
        }
    }
    const double peak = lbf.maxCoeff();
    VectorXd location = (lbf.array() - peak).exp().transpose();
    const double denominator = location.sum();
    location /= denominator;
    res.location.lbf(l) = peak + std::log(denominator / n_usable);
    for (int t = 0; t < 2; ++t)
        res.outcome_lbf(l, t) =
            marginal_peak(t) +
            std::log((marginal_logbf.col(t).array() - marginal_peak(t)).exp().sum() / n_usable);

    res.pattern_prob.row(l).setZero();
    res.lfsr.row(l).setZero();
    b.setZero();
    nonnull.setZero();
    double em_quadratic = 0, em_rank = 0;
    for (int j = 0; j < p; ++j) {
        if (d(j) == 0) continue;
        const Vector2d x = score.row(j).transpose();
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
            b.row(j) += joint * (g.rotations * u.mean).transpose();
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
            res.lfsr(l, t) += location(j) * (zero(t) + std::min(neg(t), pos(t)));
        }
    }
    res.location.V(l) = em_rank > 0 ? em_quadratic / em_rank : 0;
    const double mass = nonnull.sum();
    if (!std::isfinite(res.location.V(l)) || !std::isfinite(mass) || !res.lfsr.row(l).allFinite())
        error("mvSuSiE: non-finite posterior moment in signal %d", l + 1);
    if (mass <= 0 || res.location.V(l) <= 0 ||
        (check_null && signal_lbf(score, d, res.location.V(l), prior, n_usable) <= 0)) {
        corrections.pruned_logbf += res.location.lbf(l);
        res.location.V(l) = 0;
        b.setZero();
        nonnull.setZero();
        clear_signal(res, l);
    } else {
        const double ratio = res.location.V(l) / scale;
        corrections.em_elbo_gain += 0.5 * em_rank * (ratio - 1.0 - std::log(ratio));
        res.location.alpha.row(l) = nonnull.transpose() / mass;
    }
}

} // namespace

Result fit(susie::SusieDesign& design, const MatrixXd& Y, const MatrixXd& XtY,
           const std::vector<Pattern>& patterns, const FitOptions& options) {
    const int n = design.n(), p = design.p(), n_usable = p - design.n_unusable();
    if (n < 2 || n_usable < 1 || Y.rows() != n || Y.cols() != 2 || XtY.rows() != p || XtY.cols() != 2 ||
        !Y.allFinite() || !XtY.allFinite() || options.L < 1 || options.max_iter < 1 ||
        !std::isfinite(options.tol) || options.tol <= 0)
        error("mvSuSiE: invalid two-trait data or fit options");
    const Matrix2d& sigma = options.residual_covariance;
    Eigen::LLT<Matrix2d> llt(sigma);
    if (!sigma.allFinite() || !sigma.isApprox(sigma.transpose()) || llt.info() != Eigen::Success)
        error("mvSuSiE: paired residual covariance must be positive definite");
    const Matrix2d chol = llt.matrixL();
    const std::vector<Geometry> prior = prepare_prior(patterns, chol);
    const Matrix2d whiten = chol.triangularView<Eigen::Lower>().solve(Matrix2d::Identity());
    const MatrixXd W = Y * whiten.transpose();
    const MatrixXd XtW = XtY * whiten.transpose();
    const int L = std::min(options.L, n_usable);
    Result out;
    auto& loc = out.location;
    loc.V = VectorXd::Ones(L); // initial prior variance scalar of MashRegression
    loc.alpha = MatrixXd::Zero(L, p);
    loc.lbf_variable = MatrixXd::Zero(L, p);
    loc.lbf = VectorXd::Zero(L);
    out.pattern_prob = MatrixXd::Zero(L, patterns.size());
    out.lfsr = MatrixXd::Zero(L, 2);
    out.outcome_lbf = MatrixXd::Zero(L, 2);
    for (int t = 0; t < 2; ++t) {
        out.mean[t] = MatrixXd::Zero(L, p);
        out.sd[t] = MatrixXd::Zero(L, p);
        out.trait_alpha[t] = MatrixXd::Zero(L, p);
    }

    // A new symmetric Gram costs about n*p^2 flops and p^2 doubles. For
    // each two-trait update it saves two n-by-p products (8*n*p flops)
    // at a cost of one p-by-p product (4*p^2). Build one only if that
    // work pays off within the ten EM warm-up sweeps. This keeps large
    // paired loci close to n=p on the matrix-free path.
    const int warmup = std::min(10, options.max_iter);
    const double savings = (8.0 * n * p - 4.0 * p * p) * L * warmup;
    const bool use_gram =
        savings > 0 && (design.has_XtX() || (p <= n && static_cast<double>(n) * p * (p + 1.0) <= savings));
    const MatrixXd& projection = use_gram ? design.XtX() : design.X();
    const int rows = projection.rows();
    std::vector<MatrixXd> projected(L, MatrixXd::Zero(rows, 2));
    std::vector<MatrixXd> b(L, MatrixXd::Zero(p, 2));
    MatrixXd any_snp = MatrixXd::Zero(p, L);
    VectorXd b_at_partial = VectorXd::Zero(L);
    const double null_ll =
        -n * (std::log(2.0 * std::acos(-1.0)) + std::log(chol(0, 0) * chol(1, 1))) - 0.5 * W.squaredNorm();
    double previous_reference_elbo = neg_inf;
    for (int i = 0; i < options.max_iter; ++i) {
        SweepCorrections corrections;
        MatrixXd total = MatrixXd::Zero(rows, 2);
        for (const auto& effect : projected) total += effect;
        for (int l = 0; l < L; ++l) {
            if (loc.V(l) == 0) continue;
            total -= projected[l];
            MatrixXd score;
            if (use_gram)
                score = XtW - total;
            else
                score = design.crossprod(W - total);
            VectorXd nonnull(p);
            update_signal(out, l, score, design.xtx(), prior, chol, n_usable, i >= 10, b[l], nonnull,
                          corrections);
            any_snp.col(l) = nonnull;
            b_at_partial(l) = (b[l].array() * (XtW - score).array()).sum();
            projected[l].noalias() = projection * b[l];
            total += projected[l];
        }

        // Cancel each single-effect expected quadratic in E[log likelihood]
        // against the same term in its KL. Remaining cross-effect terms use
        // the fitted means. As in the reference, each KL uses the prior scale
        // of that sweep's E-step (before its EM hyperparameter update).
        double objective = null_ll + loc.lbf.sum() + b_at_partial.sum();
        for (int l = 0; l < L; ++l) {
            const MatrixXd& factor = use_gram ? b[l] : projected[l];
            objective -= 0.5 * (factor.array() * (total - projected[l]).array()).sum();
        }
        // The published stopping calculation uses the pre-EM scale. On the
        // sweep that prunes a slot the R implementation retains its old scalar
        // BF in the KL, then trims it before the next sweep (commit 9f28916,
        // single_effect_model.R). Preserve that convergence decision. For the
        // reported ELBO, use the fitted EM scales and genuine zero-effect KLs.
        const double ref_elbo = objective + corrections.pruned_logbf;
        const double fitted_elbo = objective + corrections.em_elbo_gain;
        if (!std::isfinite(fitted_elbo) || !std::isfinite(ref_elbo))
            error("mvSuSiE: non-finite ELBO at iteration %d", i + 1);
        loc.elbo.push_back(fitted_elbo);
        loc.niter = i + 1;
        if (i > 0 && ref_elbo - previous_reference_elbo < options.tol) {
            loc.converged = true;
            break;
        }
        previous_reference_elbo = ref_elbo;
    }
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
    return out;
}

} // namespace mvsusie
