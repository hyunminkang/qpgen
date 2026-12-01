#pragma once

#include "susie_utils.h"

namespace fmmr {

struct Options {
    int Lx = 10, Ly = 10;
    int max_iter = 1000, samples = 1000, seed = 1;
    double tol = 1e-4;
    bool output_lbf = false; // retain each family's L x p SNP log Bayes factors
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
};

Result fit(const Eigen::VectorXd& zx, const Eigen::VectorXd& zy,
           const Eigen::MatrixXd& ld, int n, double rho, const Options& opt);

}
