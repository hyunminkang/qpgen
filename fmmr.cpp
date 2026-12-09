// FinemappingMR, sections 8.3.1-8.3.4. Specialization to n_x = n_y
// and in-sample LD. Reference: balr411/finemappingMR, commit 6c8be9c.
#include "fmmr.h"
#include "qgenlib/qgen_error.h"
#include <algorithm>
#include <cmath>
#include <cstring>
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
        // No component left: remove the roundoff of the running sums.
        if ((s.V.array() == 0).all()) {
            mean.setZero();
            ld_mean.setZero();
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

// Residual::estimate: noise covariance Sigma of the two traits and its inverse.
struct Noise {
    double sxx = 1, syy = 1, sxy = 0;
    double oxx = 1, oyy = 1, oxy = 0, logdet = 0;

    // False, with the state unchanged, when Sigma is not safely positive definite.
    bool set(double xx, double yy, double xy) {
        if (!(xx > 1e-6 && yy > 1e-6 && 1.0 - xy * xy / (xx * yy) > 1e-8)) return false;
        const double det = xx * yy - xy * xy;
        sxx = xx; syy = yy; sxy = xy;
        oxx = yy / det; oyy = xx / det; oxy = -xy / det;
        logdet = std::log(det);
        return true;
    }
};

const char* const failure_elbo = "non-finite ELBO";
const char* const failure_noise = "residual covariance not positive definite";

// One variational state: the two effect families and the slope posterior N(g, var).
struct Fit {
    Effects b, a;
    double g = 0, var = 0;
    double elbo = std::numeric_limits<double>::quiet_NaN();
    int iterations = 0;
    bool converged = false, failed = false;
    const char* failure = nullptr;
    Noise noise{}; // Residual::estimate only

    void fail(const char* reason) {
        failed = true;
        failure = reason;
    }
};

// ELBO rule plus the slope criteria of Options::gamma_tol, over successive sweeps.
struct StopRule {
    double previous = -std::numeric_limits<double>::infinity();
    double step_previous = std::numeric_limits<double>::infinity();

    bool stop(const Fit& f, double g_old, int i, const Options& opt) {
        const double step = std::abs(f.g - g_old);
        bool stop = std::abs(previous - f.elbo) < opt.tol;
        if (stop && opt.gamma_tol > 0) {
            const double sd = std::sqrt(f.var);
            stop = step <= opt.gamma_tol * sd;
            // Geometric extrapolation of the slope change still to come; needs
            // two earlier steps and a step above roundoff.
            if (stop && i >= 2 && step > 1e-8 * sd) {
                const double ratio = step / step_previous;
                stop = ratio < 1 && step * ratio / (1 - ratio) <= opt.gamma_rem_tol * sd;
            }
        }
        previous = f.elbo;
        step_previous = step;
        return stop;
    }
};

struct Model {
    const MatrixXd& ld;
    const VectorXd& bx;
    const VectorXd& ay;
    double n, q, rho;
};

// The slope update. With every exposure prior variance at 0 the slope has
// exactly its prior, without roundoff left in the exposure means.
void update_gamma(Fit& f, const Model& m, double bb) {
    if (f.b.posterior.V.maxCoeff() == 0) {
        f.g = 0;
        f.var = gamma_prior_variance;
        return;
    }
    const double ba = f.b.mean.dot(f.a.ld_mean);
    f.var = 1.0 / (1.0 / gamma_prior_variance + m.q * bb);
    f.g = f.var * (f.b.mean.dot(m.ay) + m.q * (m.rho * bb - ba));
}

// Sweeps in the reference order (direct effects, exposure effects, slope)
// from the state in f, until the stopping rule holds or max_iter is reached.
void run(Fit& f, const Model& m, const Options& opt, const char* label) {
    Effects& a = f.a;
    Effects& b = f.b;
    double& g = f.g;
    double& var = f.var;
    StopRule rule;
    for (int i = 0; i < opt.max_iter; ++i) {
        const double g_old = g;
        const double cross = m.q * (g - m.rho);
        const double precision = m.n + m.q * ((g - m.rho) * (g - m.rho) + var);
        a.update(m.ay - cross * b.ld_mean, m.q, m.ld);
        b.update(m.bx + g * m.ay - cross * a.ld_mean, precision, m.ld);
        const double bb = b.expected_quadratic();
        update_gamma(f, m, bb);
        const double ba = b.mean.dot(a.ld_mean);

        // Drop the data-only Z' R^{-1} Z terms. This preserves ELBO changes
        // and lets the individual-data score implementation use singular LD.
        const double g_kl = 0.5 * (1.0 + std::log(var / gamma_prior_variance)
                                  - (var + g*g) / gamma_prior_variance);
        const double b_precision = m.n + m.q * ((g - m.rho) * (g - m.rho) + var);
        f.elbo = b.mean.dot(m.bx) + (a.mean + g * b.mean).dot(m.ay)
               - 0.5 * (b_precision * bb + m.q * a.expected_quadratic())
               - m.q * (g - m.rho) * ba + b.neg_kl.sum() + a.neg_kl.sum() + g_kl;
        f.iterations = i + 1;
        if (!std::isfinite(f.elbo)) {
            f.fail(failure_elbo);
            return;
        }
        if (rule.stop(f, g_old, i, opt)) {
            f.converged = true;
            return;
        }
        if ((i + 1) % 1000 == 0)
            notice("FinemappingMR (%s start): sweep %d, gamma %.6g, ELBO %.6f", label, i + 1, g, f.elbo);
    }
}

// Residual::estimate. Same sweeps for a general noise covariance Sigma (inverse
// Omega), followed by Sigma <- expected residual covariance. The updates equal
// those of run() when Sigma = [[1,rho],[rho,1]].
struct EstModel {
    const MatrixXd& ld;
    const VectorXd& zx;
    const VectorXd& zy;
    double n, rn, sample_r;
};

void update_gamma_est(Fit& f, const EstModel& m, double bb) {
    if (f.b.posterior.V.maxCoeff() == 0) {
        f.g = 0;
        f.var = gamma_prior_variance;
        return;
    }
    const Noise& s = f.noise;
    const double ba = f.b.mean.dot(f.a.ld_mean);
    f.var = 1.0 / (1.0 / gamma_prior_variance + m.n * s.oyy * bb);
    f.g = f.var * (m.rn * f.b.mean.dot(s.oyy * m.zy + s.oxy * m.zx) - m.n * s.oxy * bb - m.n * s.oyy * ba);
}

// Expected residual second moments per sample, traits scaled to unit variance.
struct Moments {
    double xx, yy, xy;
};

Moments residual_moments(const Fit& f, const EstModel& m, double bb) {
    const Effects& a = f.a;
    const Effects& b = f.b;
    const double g = f.g;
    const double ba = b.mean.dot(a.ld_mean);
    const VectorXd y_mean = g * b.mean + a.mean;
    return {1.0 - 2.0 * b.mean.dot(m.zx) / m.rn + bb,
            1.0 - 2.0 * y_mean.dot(m.zy) / m.rn + (g * g + f.var) * bb + 2.0 * g * ba + a.expected_quadratic(),
            m.sample_r - (b.mean.dot(m.zy) + y_mean.dot(m.zx)) / m.rn + g * bb + ba};
}

void run_est(Fit& f, const EstModel& m, const Options& opt, const char* label) {
    Effects& a = f.a;
    Effects& b = f.b;
    Noise& s = f.noise;
    double& g = f.g;
    StopRule rule;
    for (int i = 0; i < opt.max_iter; ++i) {
        const double g_old = g;
        a.update(m.rn * (s.oyy * m.zy + s.oxy * m.zx) - m.n * (s.oyy * g + s.oxy) * b.ld_mean, m.n * s.oyy, m.ld);
        b.update(m.rn * ((s.oxx + g * s.oxy) * m.zx + (s.oxy + g * s.oyy) * m.zy) - m.n * (s.oxy + g * s.oyy) * a.ld_mean,
                 m.n * (s.oxx + 2 * g * s.oxy + (g * g + f.var) * s.oyy), m.ld);
        const double bb = b.expected_quadratic();
        update_gamma_est(f, m, bb);
        const Moments e = residual_moments(f, m, bb);
        f.iterations = i + 1;
        if (!s.set(e.xx, e.yy, e.xy)) {
            f.fail(std::isfinite(e.xx) && std::isfinite(e.yy) && std::isfinite(e.xy) ? failure_noise : failure_elbo);
            return;
        }
        const double g_kl = 0.5 * (1.0 + std::log(f.var / gamma_prior_variance)
                                  - (f.var + g*g) / gamma_prior_variance);
        // Full Gaussian term at the new Sigma; not comparable with run()'s shifted ELBO.
        f.elbo = -0.5 * m.n * (s.logdet + s.oxx * e.xx + 2 * s.oxy * e.xy + s.oyy * e.yy)
               + b.neg_kl.sum() + a.neg_kl.sum() + g_kl;
        if (!std::isfinite(f.elbo)) {
            f.fail(failure_elbo);
            return;
        }
        if (rule.stop(f, g_old, i, opt)) {
            f.converged = true;
            return;
        }
        if ((i + 1) % 1000 == 0)
            notice("FinemappingMR (%s start): sweep %d, gamma %.6g, ELBO %.6f", label, i + 1, g, f.elbo);
    }
}
} // namespace

const char* start_name(Start start) {
    switch (start) {
        case Start::both: return "both";
        case Start::ratio: return "ratio";
        case Start::zero: return "zero";
        default: return "reference";
    }
}

Result fit(const VectorXd& zx, const VectorXd& zy, const MatrixXd& ld,
           int n, double rho, double sample_r, const Options& opt) {
    const int p = zx.size();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double complement = (1.0 - rho) * (1.0 + rho);
    const double q = n / complement;
    const VectorXd bx = (std::sqrt(n) / complement) * (zx - rho * zy);
    const VectorXd ay = (std::sqrt(n) / complement) * (zy - rho * zx);
    const Model model{ld, bx, ay, static_cast<double>(n), q, rho};
    const bool estimate = opt.residual == Residual::estimate;
    const double rn = std::sqrt(n);
    const EstModel est_model{ld, zx, zy, static_cast<double>(n), rn, sample_r};
    auto sweeps = [&](Fit& f, const char* label) {
        if (estimate) run_est(f, est_model, opt, label);
        else run(f, model, opt, label);
    };
    Result out{};
    out.gamma_alt = out.elbo_alt = nan;
    out.resid_var_x = out.resid_var_y = out.resid_corr = nan;
    out.conservative_se = estimate || opt.se == Se::conservative ||
                          (opt.se == Se::automatic && std::abs(rho) >= 0.5);
    const double lead_abs = zx.cwiseAbs().maxCoeff(&out.lead);

    Fit chosen{Effects(std::min(p, opt.Lx), p, opt.output_lbf), Effects(std::min(p, opt.Ly), p, opt.output_lbf)};
    out.start = opt.start;
    if (estimate && !chosen.noise.set(1, 1, rho)) {
        chosen.fail(failure_noise);
    } else if (opt.start == Start::reference) {
        sweeps(chosen, "reference");
    } else {
        // Exposure-only pass: with the slope at rho, no slope variance and no
        // direct effects, the exposure update has score sqrt(n) z_x and precision n.
        // Residual::estimate also updates the exposure's residual variance there.
        const VectorXd sx = std::sqrt(n) * zx;
        Effects& b = chosen.b;
        double previous = -std::numeric_limits<double>::infinity();
        double resid_x = 1;
        while (out.start_iterations < opt.start_max_iter) {
            double elbo;
            ++out.start_iterations;
            if (estimate) {
                b.update(sx / resid_x, n / resid_x, ld);
                resid_x = 1.0 - 2.0 * b.mean.dot(zx) / rn + b.expected_quadratic();
                if (resid_x <= 1e-6) {
                    chosen.fail(failure_noise);
                    break;
                }
                elbo = -0.5 * n * (std::log(resid_x) + 1.0) + b.neg_kl.sum();
            } else {
                b.update(sx, n, ld);
                elbo = b.mean.dot(sx) - 0.5 * n * b.expected_quadratic() + b.neg_kl.sum();
            }
            if (!std::isfinite(elbo)) {
                chosen.fail(failure_elbo);
                break;
            }
            if (std::abs(elbo - previous) < opt.tol) {
                out.start_converged = true;
                break;
            }
            previous = elbo;
        }
        if (!chosen.failed) {
            Fit zero = chosen; // g = 0, var = 0
            if (estimate) {
                // Slope from Sigma = [[1,rho],[rho,1]], then the first Sigma of each start.
                const double bb = b.expected_quadratic();
                update_gamma_est(chosen, est_model, bb);
                for (Fit* f : {&chosen, &zero}) {
                    const Moments e = residual_moments(*f, est_model, bb);
                    if (!f->noise.set(e.xx, e.yy, e.xy)) f->fail(failure_noise);
                }
            } else {
                update_gamma(chosen, model, b.expected_quadratic());
            }
            auto start_from = [&](Fit& f, const char* label) {
                if (!f.failed) sweeps(f, label);
            };
            if (opt.start == Start::zero) {
                chosen = std::move(zero);
                start_from(chosen, "zero");
            } else {
                out.start = Start::ratio;
                start_from(chosen, "ratio");
                if (opt.start == Start::both) {
                    start_from(zero, "zero");
                    // The dropped ELBO terms are the same for both fits.
                    const bool take_zero = !zero.failed && (chosen.failed || zero.elbo > chosen.elbo + 1e-6);
                    if (take_zero) {
                        std::swap(chosen, zero);
                        out.start = Start::zero;
                    }
                    if (!zero.failed) {
                        out.gamma_alt = zero.g;
                        out.elbo_alt = zero.elbo;
                        out.converged_alt = zero.converged;
                    }
                }
            }
        }
    }

    Effects& b = chosen.b;
    Effects& a = chosen.a;
    const double g = chosen.g, var = chosen.var;
    out.elbo = chosen.elbo;
    out.iterations = chosen.iterations;
    out.converged = chosen.converged;
    out.failed = chosen.failed;
    out.failure = chosen.failure;
    if (out.failed) {
        out.status = "failed";
        out.gamma = out.gamma_var = out.total_var = out.conservative_var = out.elbo = nan;
        out.exposure_local_var = out.outcome_mediated_var = out.outcome_direct_var = {nan, nan, nan};
        out.outcome_cross_term = out.outcome_local_var = out.direct_pathway_share = {nan, nan, nan};
        out.prob_direct_gt_mediated = nan;
        return out;
    }
    if (b.posterior.V.maxCoeff() == 0) out.status = "no_exposure_signal";
    else if (!out.converged) out.status = "max_iter";
    else if (lead_abs < opt.min_exposure_z) out.status = "weak_exposure";
    else out.status = "converged";

    // Constants of the slope's conditional posterior given the SNP effects.
    const Noise& noise = chosen.noise;
    const VectorXd est_ay = estimate ? VectorXd(rn * (noise.oyy * zy + noise.oxy * zx)) : VectorXd();
    const VectorXd& s_ay = estimate ? est_ay : ay;
    const double s_q = estimate ? n * noise.oyy : q;
    const double s_rho = estimate ? -noise.oxy / noise.oyy : rho;
    const double s_complement = estimate ? 1.0 - noise.sxy * noise.sxy / (noise.sxx * noise.syy) : complement;
    out.resid_var_x = noise.sxx;
    out.resid_var_y = noise.syy;
    out.resid_corr = estimate ? noise.sxy / std::sqrt(noise.sxx * noise.syy) : rho;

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
        for (const auto& e : beta) by += e.second * s_ay(e.first);
        const double cond_var = 1.0 / (1.0 / gamma_prior_variance + s_q * bb);
        const double cond_mean = cond_var * (by + s_q * (s_rho * bb - ba));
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
    out.conservative_var = (sum_var / s_complement + m2) / opt.samples;
    // Two converged starts at different slopes: the reported fit is one of two modes.
    out.starts_disagree = out.converged && out.converged_alt && std::isfinite(out.gamma_alt) &&
                          std::abs(g - out.gamma_alt) > std::sqrt(out.total_var);
    if (out.starts_disagree && !opt.keep_disagree && !std::strcmp(out.status, "converged"))
        out.status = "starts_disagree";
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
