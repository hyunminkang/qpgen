#pragma once

#include "assoc_utils.h"
#include "mvsusie.h"

namespace mvsusie {

// An empty path selects the published seven-pattern, uniform two-trait prior.
std::vector<Pattern> read_prior(const std::string& path);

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
// to adjusted trait units per ALT allele for output. A NaN residual_corr selects
// the correlation of the adjusted traits on the common sample set.
void run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const std::vector<Pattern>& patterns, const FitOptions& options,
                double coverage, double purity, double residual_corr);

} // namespace mvsusie
