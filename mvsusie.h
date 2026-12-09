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
    Eigen::Matrix2d residual_covariance = Eigen::Matrix2d::Identity();
};

struct Result {
    // Location-only SuSiE fields used by qpgen's CS and PIP routines.
    susie::SusieFit location{};
    Eigen::MatrixXd pattern_prob;    // signal x covariance pattern
    Eigen::MatrixXd mean[2], sd[2];  // signal x SNP, conditional on its location
    Eigen::MatrixXd trait_alpha[2];  // Pr(location=j, coefficient for trait t is nonzero)
    Eigen::MatrixXd lfsr;            // signal x trait, location-averaged local false sign rate
    Eigen::MatrixXd outcome_lbf;     // signal x trait, single-trait profile of partial residuals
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
