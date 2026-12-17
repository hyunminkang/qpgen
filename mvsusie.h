#ifndef QPGEN_MVSUSIE_H
#define QPGEN_MVSUSIE_H

#include "susie_utils.h"
#include <string>

namespace mvsusie {

struct Pattern {
    std::string name;
    double weight;
    Eigen::Matrix2d covariance;
};

struct FitOptions {
    int L = 10;
    int max_iter = 1000;
    double tol = 1e-3;
    // Starting (or, without estimate_residual, fixed) residual covariance.
    Eigen::Matrix2d residual_covariance = Eigen::Matrix2d::Identity();
    // Replace the residual covariance by E[(Y - XB)'(Y - XB)] / n after every sweep.
    bool estimate_residual = false;
    // Warm start: slot l < init_b.size() starts from posterior mean coefficients
    // init_b[l] (p x 2, units of Y and of the design) and prior scale init_V(l), in
    // the units of the patterns given to fit(). Other slots start at 0 and 1.
    std::vector<Eigen::MatrixXd> init_b;
    Eigen::VectorXd init_V;
    // Return a non-finite posterior moment or ELBO in Result::failure instead of
    // calling error(); the other fields of that Result are then not usable.
    bool soft_fail = false;
    // Empty: the design is standardized. Otherwise the SD (n - 1) of every design
    // column (0 for an unusable one): the fit then runs on the standardized
    // columns without forming them, and XtY, init_b and the results are in their units.
    Eigen::VectorXd col_sd;
};

struct Result {
    // Location-only SuSiE fields used by qpgen's CS and PIP routines.
    susie::SusieFit location{};
    Eigen::MatrixXd pattern_prob;    // signal x covariance pattern
    // signal x covariance pattern: log BF of the single effect when it has that
    // pattern alone (uniform location prior, the prior scale of the last update,
    // no pattern weight). With normalised weights w,
    //   location.lbf(l) = log sum_k w_k exp(pattern_lbf(l,k)),
    //   pattern_prob(l,k) = w_k exp(pattern_lbf(l,k) - location.lbf(l)).
    // Also filled for a pattern of weight 0; NaN for a signal that is switched off.
    Eigen::MatrixXd pattern_lbf;
    Eigen::MatrixXd mean[2], sd[2];  // signal x SNP, conditional on its location
    Eigen::MatrixXd trait_alpha[2];  // Pr(location=j, coefficient for trait t is nonzero)
    Eigen::MatrixXd lfsr;            // signal x trait, location-averaged local false sign rate
    // signal x trait: location-weighted single-trait log BF of the partial residuals
    // at the variants of the signal (no location prior; mvsusieR's lbf_outcome)
    Eigen::MatrixXd lbf_trait;
    Eigen::MatrixXd assignment;      // signal x SNP, Pr(location=j), null patterns included
    Eigen::MatrixXd clfsr[2];        // signal x SNP, local false sign rate given location=j
    Eigen::MatrixXd active;          // signal x SNP, Pr(location=j, some coefficient is nonzero)
    Eigen::Matrix2d residual_covariance; // fixed value, or the estimate after the last sweep
    Eigen::Matrix2d expected_rss;    // E[(Y - XB)'(Y - XB)] after the last sweep
    std::string failure;             // set only with FitOptions::soft_fail
};

// fit() builds a new X'X only up to this many variants (and only for p <= n);
// an X'X already cached in the design is used for any p < 2n. Provisional.
constexpr int gram_max_p = 10000;

// Paired complete data. Y is centered and covariance shapes and residual
// covariance must be on the scale of Y and of the design supplied here.
Result fit(susie::SusieDesign& design, const Eigen::MatrixXd& Y, const Eigen::MatrixXd& XtY,
           const std::vector<Pattern>& patterns, const FitOptions& options);

} // namespace mvsusie
#endif
