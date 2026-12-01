#pragma once

#include "assoc_utils.h"
#include "fmmr.h"

namespace fmmr {

struct RegionOutputs {
    htsFile* summary = nullptr;
    htsFile* snps = nullptr;
    htsFile* sets = nullptr;
    htsFile* components = nullptr;
    htsFile* lbf = nullptr;

    void open(const std::string& prefix, bool output_lbf);
    void close(const std::string& prefix);
};

// The two phenotype columns and marginal statistics follow the command-line trait order.
void run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const Options& options, const std::string& direction, double rho, double coverage, double purity);

} // namespace fmmr
