#pragma once

#include "assoc_utils.h"
#include "fmmr.h"
#include "method_status.h"
#include <vector>
#include "qpgen_utils.h"
#include "twotrait_output.h"
#include <limits>
#include <string>

namespace fmmr {

struct RegionOutputs {
    htsFile* summary = nullptr;
    htsFile* snps = nullptr;
    htsFile* sets = nullptr;
    htsFile* components = nullptr;
    htsFile* lbf = nullptr;

    // Written under temporary names; close() renames them to the final ones.
    static std::vector<std::string> paths(const std::string& prefix, bool output_lbf); // final names
    void open(const std::string& prefix, bool output_lbf);
    void close(const std::string& prefix);
    void restart(); // empty every file again (after a failure part-way through)

    TextOutput files[5];
};

// What the locus file copies from one direction; the values are those written to
// the summary file (.fmmr.tsv.gz). Counts are -1 where that file has NA.
struct DirectionSummary {
    int exposure = 0; // 0: trait1 -> trait2 (forward), 1: trait2 -> trait1 (reverse)
    std::string fit_status, flags, se_type, residual_mode;
    double rho = std::numeric_limits<double>::quiet_NaN();
    double gamma = std::numeric_limits<double>::quiet_NaN();
    double mr_slope = std::numeric_limits<double>::quiet_NaN();
    double corrected_se = std::numeric_limits<double>::quiet_NaN();
    double resid_var_x = std::numeric_limits<double>::quiet_NaN();
    double resid_var_y = std::numeric_limits<double>::quiet_NaN();
    double resid_corr = std::numeric_limits<double>::quiet_NaN();
    int niter = -1, converged = -1, n_cs_b = -1, n_cs_a = -1;
};

// The two phenotype columns and marginal statistics follow the command-line trait order.
// Returns one status per requested direction. A direction whose fit failed has NA
// rows and state FAILED; when the data do not allow the model (or preflight is a
// skipped or failed status of the caller, copied to every direction) the files are
// header-only. rho: the user's value, or NaN for the sample correlation.
// summaries: one entry per direction that has a row in the summary file.
std::vector<UnitStatus> run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const Options& options, const std::string& direction, double rho, double coverage, double purity,
                const UnitStatus* preflight = nullptr, std::vector<DirectionSummary>* summaries = nullptr);

} // namespace fmmr
