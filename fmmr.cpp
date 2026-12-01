// FinemappingMR, sections 8.3.1-8.3.4. Specialization to n_x = n_y
// and in-sample LD. Reference: balr411/finemappingMR, commit 6c8be9c.
#include "fmmr.h"
#include "qgenlib/qgen_error.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <utility>

namespace fmmr {
namespace {
using Eigen::ArrayXd;
using Eigen::MatrixXd;
using Eigen::VectorXd;

constexpr double gamma_prior_variance = 1e6;

// All predictors have unit diagonal in R, so a single effect has one
// conditional posterior variance shared by every possible causal SNP.
double log_bf(double prior, double precision, const ArrayXd& score_sq) {
    const double variance = prior / (1.0 + prior * precision);
    const double peak = score_sq.maxCoeff();
    return -0.5 * std::log1p(prior * precision) + 0.5 * variance * peak
         + std::log(((score_sq - peak) * (0.5 * variance)).exp().mean());
}

double estimate_prior(const ArrayXd& score_sq, double precision, double old_prior) {
    if (score_sq.maxCoeff() <= precision) return 0.0;
    // Maximize the uniform-mixture marginal likelihood on the reference's
    // log variance interval [-30, 0], comparing with the previous fit and null.
    constexpr double ratio = 0.61803398874989485;
    double lo = -30, hi = 0;
    double a = hi - ratio * (hi - lo), b = lo + ratio * (hi - lo);
    double fa = log_bf(std::exp(a), precision, score_sq);
    double fb = log_bf(std::exp(b), precision, score_sq);
    while (hi - lo > 1e-7) {
        if (fa > fb) {
            hi = b; b = a; fb = fa;
            a = hi - ratio * (hi - lo);
            fa = log_bf(std::exp(a), precision, score_sq);
        } else {
            lo = a; a = b; fa = fb;
            b = lo + ratio * (hi - lo);
            fb = log_bf(std::exp(b), precision, score_sq);
        }
    }
    double prior = std::exp((lo + hi) * 0.5);
    double best = log_bf(prior, precision, score_sq);
    const double old = log_bf(old_prior, precision, score_sq);
    if (old > best) { prior = old_prior; best = old; }
    return best > 0 ? prior : 0.0;
}

struct Effects {
    susie::SusieFit posterior{};
    VectorXd mean, ld_mean, neg_kl, cond_var;
    MatrixXd projected; // R times each component's posterior mean

    Effects(int L, int p, bool output_lbf)
        : mean(VectorXd::Zero(p)), ld_mean(VectorXd::Zero(p)),
          neg_kl(VectorXd::Zero(L)), cond_var(VectorXd::Zero(L)),
          projected(MatrixXd::Zero(p, L)) {
        posterior.alpha = MatrixXd::Zero(L, p);
        posterior.mu = MatrixXd::Zero(L, p);
        posterior.mu2 = MatrixXd::Zero(L, p);
        posterior.lbf = VectorXd::Zero(L);
        if (output_lbf) posterior.lbf_variable.resize(L, p);
        posterior.V = VectorXd::Constant(L, 0.2);
    }

    // Given the score after removing the OTHER family of effects, update this
    // family's components one at a time, conditioning on all its other rows.
    void update(const VectorXd& family_score, double precision, const MatrixXd& ld) {
        auto& s = posterior;
        const int p = ld.rows();
        for (int l = 0; l < s.V.size(); ++l) {
            mean.array() -= (s.alpha.row(l).array() * s.mu.row(l).array()).transpose();
            ld_mean -= projected.col(l);
            VectorXd score = family_score - precision * ld_mean;
            ArrayXd score_sq = score.array().square();
            const double v = estimate_prior(score_sq, precision, s.V(l));
            s.V(l) = v;
            if (v == 0) {
                s.alpha.row(l).setZero();
                s.mu.row(l).setZero();
                s.mu2.row(l).setZero();
                if (s.lbf_variable.size()) s.lbf_variable.row(l).setZero();
                projected.col(l).setZero();
                s.lbf(l) = cond_var(l) = neg_kl(l) = 0;
                continue;
            }
            const double var = v / (1.0 + precision * v);
            cond_var(l) = var;
            ArrayXd weights = ((score_sq - score_sq.maxCoeff()) * (0.5 * var)).exp();
            weights /= weights.sum();
            const ArrayXd mu = var * score.array();
            const ArrayXd mu2 = mu.square() + var;
            s.alpha.row(l) = weights.transpose();
            s.mu.row(l) = mu.transpose();
            s.mu2.row(l) = mu2.transpose();
            s.lbf(l) = log_bf(v, precision, score_sq);
            if (s.lbf_variable.size()) {
                // Log likelihood ratio for the SER alternative at each SNP
                // against zero effect, before averaging over variant identity.
                s.lbf_variable.row(l) =
                    (0.5 * var * score_sq - 0.5 * std::log1p(v * precision)).transpose();
            }
            VectorXd component = (weights * mu).matrix();
            projected.col(l).noalias() = ld * component;
            mean += component;
            ld_mean += projected.col(l);

            double kl = 0.5 * (1.0 + std::log(var / v) - (weights * mu2).sum() / v);
            for (int j = 0; j < p; ++j)
                if (weights(j) > 0) kl -= weights(j) * std::log(p * weights(j));
            neg_kl(l) = kl;
        }
    }

    // E[b' R b] = E[b]'R E[b] + sum of the component variance contributions.
    double expected_quadratic() const {
        const auto& s = posterior;
        double q = mean.dot(ld_mean);
        for (int l = 0; l < s.V.size(); ++l) {
            q += (s.alpha.row(l).array() *
                  (s.mu2.row(l).array() - s.mu.row(l).array() * projected.col(l).transpose().array())).sum();
        }
        return std::max(q, 0.0);
    }
};

// Each Monte Carlo draw has at most L nonzeros (repeat indices add). Sparse
// contractions avoid a dense p x p product for each draw of the MR slope.
using Draw = std::vector<std::pair<int, double>>;

class Sampler {
    const Effects& effects;
    std::vector<int> active;
    std::vector<std::discrete_distribution<int>> variants;
    std::normal_distribution<double> normal;
public:
    explicit Sampler(const Effects& e) : effects(e) {
        for (int l = 0; l < e.posterior.V.size(); ++l) {
            if (e.posterior.V(l) <= 0) continue;
            active.push_back(l);
            VectorXd prob = e.posterior.alpha.row(l).transpose();
            variants.emplace_back(prob.data(), prob.data() + prob.size());
        }
    }

    Draw draw(std::mt19937& rng) {
        Draw out;
        out.reserve(active.size());
        for (size_t i = 0; i < active.size(); ++i) {
            int l = active[i], j = variants[i](rng);
            double beta = effects.posterior.mu(l, j) + std::sqrt(effects.cond_var(l)) * normal(rng);
            out.emplace_back(j, beta);
        }
        return out;
    }
};

double ld_product(const Draw& x, const MatrixXd& ld, const Draw& y) {
    double value = 0;
    for (const auto& a : x)
        for (const auto& b : y)
            value += a.second * ld(a.first, b.first) * b.second;
    return value;
}

// Use conditional expectations for means when available, and joint draws
// for equal-tail intervals of each nonlinear quantity.
struct PosteriorSamples {
    std::vector<double> draws;
    long double sum = 0;

    void add(double draw, double expected) {
        draws.push_back(draw);
        sum += expected;
    }

    void add(double draw) { add(draw, draw); }

    PosteriorSummary summarize() {
        if (draws.empty()) {
            const double na = std::numeric_limits<double>::quiet_NaN();
            return {na, na, na};
        }
        std::sort(draws.begin(), draws.end());
        auto quantile = [&](double prob) {
            const double index = prob * (draws.size() - 1);
            const size_t lo = static_cast<size_t>(index);
            const size_t hi = static_cast<size_t>(std::ceil(index));
            return draws[lo] + (index - lo) * (draws[hi] - draws[lo]);
        };
        return {static_cast<double>(sum / draws.size()), quantile(0.025), quantile(0.975)};
    }
};

// P(a'Ra > gamma^2 b'Rb | b,a). Fold about zero first so we can use
// upper-tail probabilities when the whole interval lies in a normal tail.
double prob_direct_larger(double aa, double bb, double gamma_mean, double gamma_var) {
    if (aa == 0) return 0;
    if (bb == 0) return 1;
    const double limit = std::sqrt(aa) / std::sqrt(bb);
    const double center = std::abs(gamma_mean);
    const double scale = std::sqrt(2 * gamma_var);
    if (limit >= center)
        return 0.5 * (std::erf((limit - center) / scale) + std::erf((limit + center) / scale));
    return 0.5 * (std::erfc((center - limit) / scale) - std::erfc((center + limit) / scale));
}
} // namespace

Result fit(const VectorXd& zx, const VectorXd& zy, const MatrixXd& ld,
           int n, double rho, const Options& opt) {
    const int p = zx.size();
    const double complement = (1.0 - rho) * (1.0 + rho);
    const double q = n / complement;
    const VectorXd bx = (std::sqrt(n) / complement) * (zx - rho * zy);
    const VectorXd ay = (std::sqrt(n) / complement) * (zy - rho * zx);
    Effects b(std::min(p, opt.Lx), p, opt.output_lbf);
    Effects a(std::min(p, opt.Ly), p, opt.output_lbf);
    Result out{};
    double g = 0, var = 0;
    double previous = -std::numeric_limits<double>::infinity();

    for (int i = 0; i < opt.max_iter; ++i) {
        const double cross = q * (g - rho);
        const double precision = n + q * ((g - rho) * (g - rho) + var);
        a.update(ay - cross * b.ld_mean, q, ld);
        b.update(bx + g * ay - cross * a.ld_mean, precision, ld);
        const double bb = b.expected_quadratic();
        const double ba = b.mean.dot(a.ld_mean);
        var = 1.0 / (1.0 / gamma_prior_variance + q * bb);
        g = var * (b.mean.dot(ay) + q * (rho * bb - ba));

        // Drop the data-only Z' R^{-1} Z terms. This preserves ELBO changes
        // and lets the individual-data score implementation use singular LD.
        const double g_kl = 0.5 * (1.0 + std::log(var / gamma_prior_variance)
                                  - (var + g*g) / gamma_prior_variance);
        const double b_precision = n + q * ((g - rho) * (g - rho) + var);
        out.elbo = b.mean.dot(bx) + (a.mean + g * b.mean).dot(ay)
                 - 0.5 * (b_precision * bb + q * a.expected_quadratic())
                 - q * (g - rho) * ba + b.neg_kl.sum() + a.neg_kl.sum() + g_kl;
        if (!std::isfinite(out.elbo)) error("FinemappingMR: non-finite ELBO at iteration %d", i + 1);
        out.iterations = i + 1;
        if (std::abs(previous - out.elbo) < opt.tol) {
            out.converged = true;
            break;
        }
        previous = out.elbo;
    }

    std::mt19937 rng(opt.seed);
    // Keep the SNP draws used for the one-step gamma uncertainty reproducible.
    std::seed_seq slope_seed{opt.seed, 1};
    std::mt19937 slope_rng(slope_seed);
    std::normal_distribution<double> normal;
    Sampler sample_b(b), sample_a(a);
    double mean = 0, m2 = 0, sum_var = 0;
    PosteriorSamples exposure, mediated, direct_var, cross, total, direct_share;
    double direct_larger_sum = 0;
    for (int k = 0; k < opt.samples; ++k) {
        const Draw beta = sample_b.draw(rng);
        const Draw direct = sample_a.draw(rng);
        const double bb = std::max(0.0, ld_product(beta, ld, beta));
        const double ba = ld_product(beta, ld, direct);
        double by = 0;
        for (const auto& e : beta) by += e.second * ay(e.first);
        const double cond_var = 1.0 / (1.0 / gamma_prior_variance + q * bb);
        const double cond_mean = cond_var * (by + q * (rho * bb - ba));
        sum_var += cond_var;
        const double delta = cond_mean - mean;
        mean += delta / (k + 1.0);
        m2 += delta * (cond_mean - mean);

        const double aa = std::max(0.0, ld_product(direct, ld, direct));
        // In singular LD, cancellation in the sparse sums can violate the
        // covariance bound by roundoff. Respect it in the variance report.
        const double cov_bound = std::sqrt(bb) * std::sqrt(aa);
        const double cov_ba = std::min(cov_bound, std::max(-cov_bound, ba));
        const double gamma = cond_mean + std::sqrt(cond_var) * normal(slope_rng);
        const double med = gamma * gamma * bb;
        const double cross_term = 2 * gamma * cov_ba;
        const double med_expected = (cond_mean * cond_mean + cond_var) * bb;
        const double cross_expected = 2 * cond_mean * cov_ba;
        exposure.add(bb);
        direct_var.add(aa);
        mediated.add(med, med_expected);
        cross.add(cross_term, cross_expected);
        // The sum is a positive semidefinite quadratic. Roundoff in nearly
        // cancelling pathways can put a draw just below zero.
        total.add(std::max(0.0, med + aa + cross_term), std::max(0.0, med_expected + aa + cross_expected));
        if (aa + med > 0) direct_share.add(aa / (aa + med));
        direct_larger_sum += prob_direct_larger(aa, bb, cond_mean, cond_var);
    }
    out.gamma = g;
    out.gamma_var = var;
    out.total_var = (sum_var + m2) / opt.samples;
    out.conservative_var = (sum_var / complement + m2) / opt.samples;
    out.exposure_local_var = exposure.summarize();
    out.outcome_mediated_var = mediated.summarize();
    out.outcome_direct_var = direct_var.summarize();
    out.outcome_cross_term = cross.summarize();
    out.outcome_local_var = total.summarize();
    out.direct_pathway_share = direct_share.summarize();
    out.prob_direct_gt_mediated = direct_larger_sum / opt.samples;
    b.posterior.pip = susie::reported_pip(b.posterior.alpha, b.posterior.V);
    a.posterior.pip = susie::reported_pip(a.posterior.alpha, a.posterior.V);
    out.exposure = std::move(b.posterior);
    out.direct = std::move(a.posterior);
    out.exposure_conditional_variance = std::move(b.cond_var);
    out.direct_conditional_variance = std::move(a.cond_var);
    return out;
}
} // namespace fmmr
