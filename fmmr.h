#pragma once

#include "susie_utils.h"

namespace fmmr {

struct Options {
    int Lx = 10, Ly = 10;
    int max_iter = 1000, samples = 1000, seed = 1;
    double tol = 1e-4;
};

// Single-locus, fully overlapping quantitative traits. The two SuSiE
// posteriors describe b (exposure) and a (direct outcome effect), respectively.
struct Result {
    susie::SusieFit exposure{}, direct{};
    double gamma, gamma_var, total_var, conservative_var;
    double elbo;
    int iterations;
    bool converged;
};

Result fit(const Eigen::VectorXd& zx, const Eigen::VectorXd& zy,
           const Eigen::MatrixXd& ld, int n, double rho, const Options& opt);

}
