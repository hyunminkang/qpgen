#pragma once

#include "assoc_utils.h"
#include "mvsusie.h"
#include "method_status.h"
#include "qpgen_utils.h"
#include "twotrait_output.h"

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
    htsFile* patterns = nullptr;

    static constexpr const char* default_patterns_suffix = ".mvsusie.patterns.tsv.gz";
    // Written under temporary names; close() renames them to the final ones.
    // patterns_suffix: --mvsusie-patterns-suffix.
    static std::vector<std::string> paths(const std::string& prefix, bool output_lbf,
                                          const std::string& patterns_suffix = default_patterns_suffix); // final names
    void open(const std::string& prefix, bool output_lbf, const std::string& patterns_suffix = default_patterns_suffix);
    void close(const std::string& prefix);
    void restart(); // empty every file again (after a failure part-way through)

    TextOutput files[6];
};

// Y contains the two centered, covariate-adjusted traits in the specified order;
// XtY is design.X()'Y. Standardize traits for fitting and back-transform effects
// to adjusted trait units per ALT allele for output. The design may be
// unstandardized (--susie-no-standardize): the fit then uses its column SDs and
// gives the results of the standardized design without a copy of X.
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

// What the locus file copies from the joint fit; the values are those written to
// the signals file. filled is false when the files are header-only.
struct RegionSummary {
    bool filled = false;
    int n_cs = 0, niter = 0, converged = 0;
    double elbo = std::numeric_limits<double>::quiet_NaN();
    std::string start, start_status, residual_mode;
    double elbo_diff_starts = std::numeric_limits<double>::quiet_NaN();
    double residual_var[2] = {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    double residual_corr = std::numeric_limits<double>::quiet_NaN();
    // over the reported credible sets: the largest p_shared and its signal_id
    // (NaN, 0 without a set), and the number of sets with susie_cs_disjoint = 1
    // (-1 when the SuSiE fits were not available)
    double max_p_shared = std::numeric_limits<double>::quiet_NaN();
    int signal_at_max = 0, n_susie_cs_disjoint = -1;
};

// Returns the status of the joint fit. When the data do not allow it, the fit
// fails, or preflight is a skipped or failed status of the caller, the signal,
// set, SNP, pattern and LBF files are header-only (the prior file keeps its rows).
UnitStatus run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const std::vector<Pattern>& patterns, const FitOptions& options, const RegionOptions& region_options,
                const SusieFits& susie_fits = SusieFits(), const UnitStatus* preflight = nullptr,
                RegionSummary* summary = nullptr);

} // namespace mvsusie
