#pragma once

#include "susie_utils.h"

namespace fmmr {

// ratio:     exposure effects from an exposure-only pass, slope from the model's
//            own update with no direct effects
// zero:      the same exposure effects, slope 0
// both:      fit from ratio and from zero, keep the higher ELBO
// reference: all effects and the slope at 0 (the R package's start)
enum class Start { both, ratio, zero, reference };

const char* start_name(Start start);

struct Options {
    int Lx = 10, Ly = 10;
    int max_iter = 10000, samples = 1000, seed = 1;
    double tol = 1e-4;
    bool output_lbf = false; // retain each family's L x p SNP log Bayes factors
    Start start = Start::both;
    int start_max_iter = 100; // sweeps of the exposure-only pass
    // Besides the ELBO rule, a sweep must change the slope by at most gamma_tol
    // posterior SDs, with an extrapolated remaining change of at most
    // gamma_rem_tol SDs. gamma_tol = 0 leaves the ELBO rule alone.
    double gamma_tol = 1e-3, gamma_rem_tol = 0.05;
    double min_exposure_z = 6; // weak_exposure below this lead |z_x|; 0 disables
};

// Posterior mean and equal-tail 95% interval.
struct PosteriorSummary {
    double mean, low, high;
};

// Single-locus, fully overlapping quantitative traits. The two SuSiE
// posteriors describe b (exposure) and a (direct outcome effect), respectively.
struct Result {
    susie::SusieFit exposure{}, direct{};
    double gamma, gamma_var, total_var, conservative_var;
    double elbo;
    int iterations;
    bool converged;
    // Conditional on SNP identity, each component has the same variance at
    // every SNP because the in-sample LD has unit diagonal.
    Eigen::VectorXd exposure_conditional_variance, direct_conditional_variance;
    // Variances on the adjusted, standardized trait scales, integrating the
    // slope conditional on the two families of SNP effects.
    PosteriorSummary exposure_local_var, outcome_mediated_var, outcome_direct_var;
    PosteriorSummary outcome_cross_term, outcome_local_var;
    PosteriorSummary direct_pathway_share; // direct / (direct + mediated), before covariance
    double prob_direct_gt_mediated;

    // failed (non-finite ELBO; no posterior is returned), no_exposure_signal
    // (every exposure prior variance is 0), max_iter, weak_exposure, converged;
    // the first that applies.
    const char* status;
    bool failed;
    Start start;          // start of the reported fit
    int start_iterations; // sweeps of the exposure-only pass (0 for reference)
    bool start_converged;
    // The fit from the other start (Start::both only, otherwise NaN / false).
    double gamma_alt, elbo_alt;
    bool converged_alt;
    int lead; // variant with the largest |z_x|
};

Result fit(const Eigen::VectorXd& zx, const Eigen::VectorXd& zy,
           const Eigen::MatrixXd& ld, int n, double rho, const Options& opt);

}
