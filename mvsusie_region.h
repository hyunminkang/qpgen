#pragma once

#include "assoc_utils.h"
#include "mvsusie.h"

#include <limits>
#include <string>

namespace mvsusie {

// 'canonical' (or an empty string) selects the published seven-pattern, uniform
// two-trait prior. 'coloc' selects single-trait patterns with weights p1/s and
// p2/s and nine uncorrelated shared patterns of weight p12/(9s) each, s = p1 +
// p2 + p12, whose variance ratio var_trait2/var_trait1 runs from 1e-4 to 1e4
// (larger variance 1). Anything else is the path of a pattern table.
std::vector<Pattern> read_prior(const std::string& spec, double p1 = 1e-4, double p2 = 1e-4, double p12 = 5e-6);

struct RegionOutputs {
    htsFile* signals = nullptr;
    htsFile* sets = nullptr;
    htsFile* snps = nullptr;
    htsFile* prior = nullptr;
    htsFile* lbf = nullptr;

    void open(const std::string& prefix, bool output_lbf);
    void close(const std::string& prefix);
};

// Y contains the two centered, covariate-adjusted traits in the specified order;
// XtY is design.X()'Y. Standardize traits for fitting and back-transform effects
// to adjusted trait units per ALT allele for output.
struct RegionOptions {
    double coverage = 0.95, purity = 0.5;
    // Start (options.estimate_residual) or fixed value of the residual covariance
    // of the standardized traits. A NaN correlation selects the correlation of the
    // adjusted traits on the common sample set.
    Eigen::Vector2d residual_var = Eigen::Vector2d::Ones();
    double residual_corr = std::numeric_limits<double>::quiet_NaN();
    std::string residual_mode = "total"; // reported label: estimate, total or fixed
    // SNP-level summaries use signals with a credible set or component lbf >= this; 0 = all.
    double pip_min_lbf = 0;
    // default: one fit from the null start. susie: one fit started from the merged
    // credible sets of the independent SuSiE fits. both: the two fits, the one
    // with the higher ELBO is reported. Without a usable SuSiE start the default
    // start is used and start_status says why.
    std::string start = "default";
};

// Independent SuSiE fits of the two traits on the same samples and variant columns
// (for the second start and the susie_cs_* columns). fits is null when they were
// not run or could not be used.
struct SusieFits {
    const std::vector<susie::SusieResult>* fits = nullptr; // [trait1, trait2], fitted to y
    Eigen::VectorXd col_sd; // SD (n - 1) of the columns of the design SuSiE was fitted on
};

void run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const std::vector<Pattern>& patterns, const FitOptions& options, const RegionOptions& region_options,
                const SusieFits& susie_fits = SusieFits());

} // namespace mvsusie
