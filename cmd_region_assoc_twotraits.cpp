// [Experimental] region-assoc-twotraits
//
// Two-trait companion of region-assoc. Both traits come from the same phenotype
// file and are analyzed on the same samples (complete cases), so the genotype
// design, X'X and the marginal statistics are computed once and shared.
//
//   default   : marginal association of both traits (same output as region-assoc)
//   --susie   : SuSiE fine-mapping of each trait (standard SuSiE only)
//   --mvsusie : a single joint fit of the paired traits with a fixed mixture prior
//   --coloc   : coloc.susie colocalization on top of the two SuSiE fits
//               (requires --susie), with coloc.abf's single-signal Bayes factors
//               for a trait without a credible set
//
// The colocalization follows coloc::coloc.susie / coloc::coloc.bf_bf of the R
// package coloc:
//   C. Wallace (2021), "A more accurate method for colocalisation analysis
//   allowing for multiple causal variants", PLoS Genet 17(9):e1009440.
// For every pair (credible set of trait 1, credible set of trait 2), the
// per-variant log Bayes factors of the two single effects defining the sets
// (rows of SuSiE's lbf_variable) are combined into the posterior probabilities
// of the five coloc hypotheses H0..H4.
//
//   --fmmr    : bidirectional single-locus FinemappingMR,
//               using individual-data scores and the sample-overlap likelihood.

#include "qgenlib/params.h"
#include "qgenlib/tsv_reader.h"
#include "qgenlib/qgen_utils.h"
#include "qgenlib/phred_helper.h"
#include "qgenlib/hts_utils.h"
#include "assoc_utils.h"
#include "susie_utils.h"
#include "mvsusie_region.h"
#include "fmmr_region.h"
#include "twotrait_output.h"
#include "blas_threads.h"
#include "qpgen_utils.h"
#include "qpgen.h"
#include "qpgen_version.h" // generated at build time (cmake/qpgen_version.cmake)
#include "method_status.h"
#include "pheno.h"
#include "Eigen/Dense"
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <new>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <sys/stat.h>
#include <unistd.h>

namespace {

// ---- coloc.bf_bf, for one pair of single effects -----------------------------

// log(sum(exp(x))), as coloc:::logsum
double coloc_logsum(const std::vector<double>& x) {
    if ( x.empty() ) return -std::numeric_limits<double>::infinity();
    const double mx = *std::max_element(x.begin(), x.end());
    if ( !std::isfinite(mx) ) return mx;
    double s = 0;
    for(double v : x) s += std::exp(v - mx);
    return mx + std::log(s);
}

// log(exp(x) - exp(y)), as coloc:::logdiff. x >= y holds mathematically where it
// is used; a rounding-level negative difference is treated as 0 (-inf).
double coloc_logdiff(double x, double y) {
    const double mx = std::max(x, y);
    if ( !std::isfinite(mx) ) return -std::numeric_limits<double>::infinity();
    const double d = std::exp(x - mx) - std::exp(y - mx);
    return ( d > 0 ) ? mx + std::log(d) : -std::numeric_limits<double>::infinity();
}

struct ColocPairResult {
    double pp[5];                   // PP.H0 .. PP.H4
    // prior-free log sums: PP is proportional to 1, p1 e^H1, p2 e^H2, p1 p2 e^H3, p12 e^H4
    double lsum[4];                 // lsum.H1 .. lsum.H4
    std::vector<double> snp_pp_h4;  // per-variant P(variant is the shared causal variant | H4)
    int32_t hit1, hit2;             // index (into the lbf vectors) of the largest lbf of each trait
};

// l1, l2: natural-log Bayes factors of the same variants for one single effect of
// each trait. p1, p2, p12: per-variant prior probabilities that a variant is
// causal for trait 1 only, trait 2 only, or both. Mirrors coloc:::combine.abf.
ColocPairResult coloc_bf_pair(const std::vector<double>& l1, const std::vector<double>& l2,
                              double p1, double p2, double p12) {
    const size_t m = l1.size();
    std::vector<double> lsum(m);
    for(size_t i = 0; i < m; ++i) lsum[i] = l1[i] + l2[i];
    const double ls1 = coloc_logsum(l1);
    const double ls2 = coloc_logsum(l2);
    const double ls12 = coloc_logsum(lsum);

    ColocPairResult res;
    res.lsum[0] = ls1;
    res.lsum[1] = ls2;
    res.lsum[2] = coloc_logdiff(ls1 + ls2, ls12);
    res.lsum[3] = ls12;
    double labf[5];
    labf[0] = 0.0;
    labf[1] = std::log(p1) + res.lsum[0];
    labf[2] = std::log(p2) + res.lsum[1];
    labf[3] = std::log(p1) + std::log(p2) + res.lsum[2];
    labf[4] = std::log(p12) + res.lsum[3];
    const double denom = coloc_logsum(std::vector<double>(labf, labf + 5));

    for(int32_t h = 0; h < 5; ++h) res.pp[h] = std::exp(labf[h] - denom);
    res.snp_pp_h4.resize(m);
    for(size_t i = 0; i < m; ++i) res.snp_pp_h4[i] = std::exp(lsum[i] - ls12);
    res.hit1 = (int32_t)(std::max_element(l1.begin(), l1.end()) - l1.begin());
    res.hit2 = (int32_t)(std::max_element(l2.begin(), l2.end()) - l2.begin());
    return res;
}

// %.<digits>g, with NA for NaN and Inf / -Inf as R reads them
std::string fmt_num(double v, int digits = 6) {
    if ( std::isnan(v) ) return "NA";
    if ( std::isinf(v) ) return v > 0 ? "Inf" : "-Inf";
    char buf[40];
    snprintf(buf, sizeof(buf), "%.*g", digits, v);
    return buf;
}

// post_beta, post_sd: posterior mean and SD of the effect given the variant, per ALT
// allele (mu and mu2 are per unit of the SuSiE design column)
const char* const SUSIE_CS_HEADER =
    "#trait\tvariant\tpip\tcs_id\talpha\tregion\tn_region_vars\tcs_size\tcs_lbf\tvar_lbf\tmu\tmu2\taf\tn\tbeta\tse\tlog10p"
    "\tsignal_id\tpost_beta\tpost_sd\tREF\tALT\tMAF\tALT_AC\tAN\tn_genotyped\tgeno_sd\n";
const char* const SUSIE_LBF_HEADER = "#trait\tvariant\tregion\tn_region_vars\taf\tpip"; // + L lbf columns
const char* const SUSIE_EFFECTS_HEADER =
    "#trait\tregion\tn\tn_region_vars\tn_usable\tsignal_id\tstatus\tcs_id\tprior_variance\teffect_lbf\tlead_variant\tlead_alpha"
    "\tcandidate_set_size\tcoverage\tmin_abs_ld\tduplicate_of\tniter\tconverged\telbo\tsigma2\tvar_y\tresidual_mode\tn_active\tn_cs\n";
const char* const COLOC_HEADER =
    "#trait1\ttrait2\tregion\tnsnps\tcs1\tcs2\tidx1\tidx2\thit1\thit2\tcs1_size\tcs2_size\tn_shared\tPP.H0\tPP.H1\tPP.H2\tPP.H3\tPP.H4"
    "\tmethod\tstatus\tn_cs1\tn_cs2\tp1\tp2\tp12\tlsum.H1\tlsum.H2\tlsum.H3\tlsum.H4\tprior_odds.H4_H3\tprior_odds.H4_H1\n";
const char* const COLOC_SNP_HEADER = "#variant\tmethod\tcs1\tcs2\tidx1\tidx2\tlbf1\tlbf2\tSNP.PP.H4\n";
// one row per requested method unit; bump STATUS_SCHEMA with any change of the columns
const char* const STATUS_SCHEMA = "twotraits-status-1";
const char* const STATUS_HEADER =
    "#schema\tversion\tgit\tregion\ttrait1\ttrait2\tmethod\tunit\tstatus\treason\tmessage\tn\tn_variants\tn_usable"
    "\tniter\tconverged\tn_cs\tseconds\tpeak_gb_est\tsettings\n";

// one row per run; bump LOCUS_SCHEMA with any change of the columns
const char* const LOCUS_SCHEMA = "twotraits-locus-1";
const char* const LOCUS_HEADER =
    "#schema\ttrait1\ttrait2\tregion\tn\tn_cov_df\tn_variants\tn_usable\ttrait_sd1\ttrait_sd2\ttrait_corr"
    "\tlead_variant1\tlead_log10p1\tlead_pve1\tlead_variant2\tlead_log10p2\tlead_pve2\tlead_r2_12"
    "\tsusie_status\tsusie_n_cs1\tsusie_n_cs2\tsusie_converged1\tsusie_converged2\tsusie_resid_var_ratio1\tsusie_resid_var_ratio2"
    "\tcoloc_status\tcoloc_method\tcoloc_n_pairs\tcoloc_max_pp_h4\tcoloc_pp_h3_at_max\tcoloc_cs1_at_max\tcoloc_cs2_at_max"
    "\tcoloc_abf_pp_h4\tcoloc_abf_pp_h3"
    "\tmvsusie_status\tmvsusie_n_cs\tmvsusie_niter\tmvsusie_converged\tmvsusie_start\tmvsusie_start_status"
    "\tmvsusie_elbo_diff_starts\tmvsusie_n_susie_cs_disjoint\tmvsusie_residual_mode\tmvsusie_resid_var1\tmvsusie_resid_var2"
    "\tmvsusie_resid_corr\tmvsusie_max_p_shared\tmvsusie_signal_at_max"
    "\tfmmr_rho\tfmmr_residual_mode"
    "\tfmmr_fwd_status\tfmmr_fwd_fit_status\tfmmr_fwd_gamma\tfmmr_fwd_mr_slope\tfmmr_fwd_corrected_se\tfmmr_fwd_n_cs_b\tfmmr_fwd_n_cs_a"
    "\tfmmr_fwd_niter\tfmmr_fwd_converged\tfmmr_fwd_flags\tfmmr_fwd_se_type\tfmmr_fwd_resid_var_x\tfmmr_fwd_resid_var_y\tfmmr_fwd_resid_corr"
    "\tfmmr_rev_status\tfmmr_rev_fit_status\tfmmr_rev_gamma\tfmmr_rev_mr_slope\tfmmr_rev_corrected_se\tfmmr_rev_n_cs_b\tfmmr_rev_n_cs_a"
    "\tfmmr_rev_niter\tfmmr_rev_converged\tfmmr_rev_flags\tfmmr_rev_se_type\tfmmr_rev_resid_var_x\tfmmr_rev_resid_var_y\tfmmr_rev_resid_corr"
    "\tpreset\tpreset_overrides\tresidual_variance\tsettings_susie\tsettings_coloc\tsettings_mvsusie\tsettings_fmmr\n";

// The single answer of coloc for the locus file: the row with the largest PP.H4
// among the susie rows, else among the mixed rows, else the abf row.
struct ColocLocus {
    int32_t rank = 0, n_pairs = 0; // rank: 3 susie, 2 mixed, 1 abf, 0 none
    std::string method = "NA", pp_h4 = "NA", pp_h3 = "NA", cs1 = "NA", cs2 = "NA", abf_pp_h4 = "NA", abf_pp_h3 = "NA";
    double best = -1;
};

// Test hook: QPGEN_DEBUG_FAIL=<method> makes that method (susie, coloc, mvsusie or
// fmmr) fail before it starts, <method>:late after it has written its rows.
void debug_fail(const char* method, bool late) {
    const char* want = std::getenv("QPGEN_DEBUG_FAIL");
    if ( want && std::string(want) == std::string(method) + (late ? ":late" : "") )
        throw std::runtime_error("debug_injected");
}

// status-file reason of an exception caught around one method
const char* exception_reason(const std::exception& e) {
    if ( dynamic_cast<const std::bad_alloc*>(&e) ) return "out_of_memory";
    return std::strcmp(e.what(), "debug_injected") ? "exception" : "debug_injected";
}

double seconds_since(const std::chrono::steady_clock::time_point& start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

} // namespace

int32_t cmd_region_assoc_twotraits(int32_t argc, char **argv)
{
    std::string pgenf;      // PLINK2 genotype file
    std::string psamf;      // PLINK2 sample file
    std::string pivarf;     // PLINK2 indexed pvar file, compatible with PgenIdxReader
    std::string pgenlistf;  // CHROM BEG END PGEN PSAM PIVAR containing the list of region-specific BED files
    std::string phef;
    std::string covf;
    std::string cov_names;       // covariates to use (--cov-names); empty = all
    std::string cat_cov_names;   // categorical covariates (--cat-cov-names)
    int32_t max_cat_levels = 10; // REGENIE's --maxCatLevels
    std::string outf;
    std::string samplef;
    std::string loco1f;     // REGENIE step-1 LOCO predictions (.loco file) of trait 1
    std::string loco2f;     // REGENIE step-1 LOCO predictions (.loco file) of trait 2
    std::string predf;      // REGENIE step-1 *_pred.list: [pheno_id] [path_to_loco] per line

    // the two traits and the variants to be tested
    std::string trait1;
    std::string trait2;
    std::string region;
    double min_af = 0.0;
    double max_af = 1.0;
    double min_ac = 0.0;
    double max_ac = 1e9;

    int32_t jump_thres_bp = 1000000;
    int32_t max_allowed_vars = 1000000; // Maximum number of variants to store at once in memory
    int32_t max_finemap_vars = 20000;   // fine-mapping is skipped above this many variants (X'X is p x p)
    bool strict = false;                // ignored options are errors; a skipped method gives exit status 2
    int32_t icol_pivar_idx = 9;
    std::string pheno_format("regenie");
    std::string cov_format("regenie");
    std::string colname_pheno_sample("pheno"); // column name for the sample IDs in the phenotype file
    std::string colname_geno_sample("geno");   // column name for the sample IDs in the genotype file
    bool rint_before_adj = false; // Perform rank-based inverse normal transformation before covariate adjustment
    bool rint_after_adj = false;  // Perform rank-based inverse normal transformation after covariate adjustment
    bool score_test = false;      // REGENIE-style score test instead of the Wald t-test
    int32_t n_threads = 0;        // BLAS/LAPACK threads for the SuSiE linear algebra (0 = library default)
    std::string missing_str("NA"); // comma-separated strings marking missing phenotype/covariate values

    // SuSiE fine-mapping options (standard SuSiE only)
    bool run_susie = false;
    int32_t susie_L = 10;
    int32_t susie_max_iter = 1000;
    double susie_coverage = 0.95;
    double susie_min_abs_corr = 0.5;
    double susie_tol = 1e-4;
    bool susie_no_standardize = false;
    std::string susie_residual = "estimate"; // estimate, or total = fixed at var(y)
    bool output_lbf = false; // also write per-variant log Bayes factors

    bool do_mvsusie = false;
    mvsusie::FitOptions mv_options;
    std::string mv_prior_path;
    std::string mv_corr_arg;
    std::string mv_residual = "estimate"; // estimate, or total = fixed at the covariance of the adjusted traits
    std::string mv_residual_var_arg;      // V1,V2: fixed residual variances of the standardized traits
    mvsusie::RegionOptions mv_region;
    mv_region.start = "both";
    mv_region.pip_min_lbf = 2;

    bool do_fmmr = false;
    fmmr::Options fmmr_opt;
    std::string fmmr_direction = "both";
    std::string fmmr_start = "reference";
    std::string fmmr_on_disagree = "mask";
    std::string fmmr_se = "standard";
    bool fmmr_robust = false;
    std::string fmmr_residual = "total";
    std::string fmmr_rho_arg;
    double fmmr_rho = std::numeric_limits<double>::quiet_NaN();

    // coloc.susie options
    bool run_coloc = false;
    double coloc_p1 = 1e-4;   // prior P(variant causal for trait 1 only)
    double coloc_p2 = 1e-4;   // prior P(variant causal for trait 2 only)
    double coloc_p12 = 5e-6;  // prior P(variant causal for both traits)
    std::string coloc_abf = "fallback"; // single-signal ABF rows: fallback, always or never
    double coloc_abf_prior_sd = 0.15;   // prior SD of the per-allele effect, in units of the trait SD

    // suffix for the output files
    std::string assoc_suffix = ".assoc.tsv.gz";
    std::string susie_cs_suffix = ".susie.cs.tsv.gz";
    std::string susie_lbf_suffix = ".susie.lbf.tsv.gz";
    std::string susie_effects_suffix = ".susie.effects.tsv.gz";
    std::string coloc_suffix = ".coloc.tsv.gz";
    std::string coloc_snp_suffix = ".coloc.snp.tsv.gz";
    std::string status_suffix = ".status.tsv";
    std::string locus_suffix = ".locus.tsv";
    std::string mv_patterns_suffix = mvsusie::RegionOutputs::default_patterns_suffix;

    // cross-method settings
    std::string compare_preset = "none";      // none or harmonised
    std::string residual_variance = "method"; // method (per-method defaults), estimate or total

    bool space_delim = false; // space- instead of tab-delimited input tables

    // the help text names the BLAS/LAPACK backend actually loaded at run time
    const std::string threads_desc = "Number of threads for the BLAS/LAPACK linear algebra of SuSiE (X'X) (default: 0 = library default). Linked backend: " + blas_threads::backend();

    paramList pl;

    BEGIN_LONG_PARAMS(longParameters)
    LONG_PARAM_GROUP("Input Options", NULL)
    LONG_STRING_PARAM("pgen", &pgenf, "Input PLINK2 genotype file")
    LONG_STRING_PARAM("psam", &psamf, "Input PLINK2 sample file")
    LONG_STRING_PARAM("pivar", &pivarf, "Input PLINK2 index pvar file (bgzipped and tabix)")
    LONG_STRING_PARAM("pgen-list", &pgenlistf, "Input file containing CHROM BEG END PGEN PSAM PIVAR")
    LONG_STRING_PARAM("pheno", &phef, "Input phenotype matrix containing both traits")
    LONG_STRING_PARAM("sample", &samplef, "Input file containing sample IDs to be used. Useful when different IDs are used in pgen and pheno files")
    LONG_STRING_PARAM("cov", &covf, "Input covariate matrix (optional)")
    LONG_STRING_PARAM("loco1", &loco1f, "REGENIE step-1 LOCO predictions (.loco file) of trait 1. Must be given together with --loco2; same LOCO adjustment as --pred")
    LONG_STRING_PARAM("loco2", &loco2f, "REGENIE step-1 LOCO predictions (.loco file) of trait 2. Must be given together with --loco1")
    LONG_STRING_PARAM("pred", &predf, "REGENIE step-1 *_pred.list file listing both traits: one '[pheno_id] [path_to_loco]' line per trait (relative paths are resolved against the list's directory). The covariate-adjusted phenotype is scaled to unit SD, the LOCO prediction for the region's chromosome is subtracted, and (unless --rint-after-adj) the result is rescaled to the original SD")
    LONG_STRING_PARAM("pheno-format", &pheno_format, "Format of the phenotype file (default: 'regenie'). Options: 'regenie', 'tensorqtl', 'tsv-sample-col', 'tsv-sample-row'")
    LONG_STRING_PARAM("missing-str", &missing_str, "Comma-separated strings marking missing phenotype/covariate values (default: 'NA'). Samples with a missing value in either trait are excluded (complete-case analysis), so both traits share the same samples")
    LONG_STRING_PARAM("cov-format", &cov_format, "Format of the covariate file (default: 'regenie'). Options: 'regenie', 'tsv-sample-col', 'tsv-sample-row'")
    LONG_STRING_PARAM("cov-names", &cov_names, QPGEN_COV_NAMES_HELP)
    LONG_STRING_PARAM("cat-cov-names", &cat_cov_names, QPGEN_CAT_COV_NAMES_HELP)
    LONG_INT_PARAM("max-cat-levels", &max_cat_levels, QPGEN_MAX_CAT_LEVELS_HELP)
    LONG_STRING_PARAM("trait1", &trait1, "Trait ID of the first trait (required)")
    LONG_STRING_PARAM("trait2", &trait2, "Trait ID of the second trait (required)")
    LONG_STRING_PARAM("region", &region, "Region string in the format CHROM:BEG-END (required)")
    LONG_DOUBLE_PARAM("min-af", &min_af, "Minimum allele frequency for variants to be tested (default: 0.0)")
    LONG_DOUBLE_PARAM("max-af", &max_af, "Maximum allele frequency for variants to be tested (default: 1.0)")
    LONG_DOUBLE_PARAM("min-ac", &min_ac, "Minimum allele count for variants to be tested (default: 0.0)")
    LONG_DOUBLE_PARAM("max-ac", &max_ac, "Maximum allele count for variants to be tested (default: 1e9)")
    LONG_INT_PARAM("threads", &n_threads, threads_desc.c_str())

    LONG_PARAM_GROUP("Output options", NULL)
    LONG_STRING_PARAM("out", &outf, "Output prefix")
    LONG_STRING_PARAM("assoc-suffix", &assoc_suffix, "Suffix for the association output file (default: '.assoc.tsv.gz')")
    LONG_STRING_PARAM("susie-cs-suffix", &susie_cs_suffix, "Suffix for the SuSiE credible set output file (default: '.susie.cs.tsv.gz')")
    LONG_STRING_PARAM("susie-lbf-suffix", &susie_lbf_suffix, "Suffix for the SuSiE log Bayes factor output file (default: '.susie.lbf.tsv.gz')")
    LONG_STRING_PARAM("susie-effects-suffix", &susie_effects_suffix, "Suffix for the SuSiE per-effect output file, one row per trait and single effect with the fit summary (default: '.susie.effects.tsv.gz')")
    LONG_STRING_PARAM("coloc-suffix", &coloc_suffix, "Suffix for the coloc summary output file, one row per tested pair (default: '.coloc.tsv.gz')")
    LONG_STRING_PARAM("coloc-snp-suffix", &coloc_snp_suffix, "Suffix for the per-variant coloc output file, long format: one row per coloc row and variant (default: '.coloc.snp.tsv.gz')")

    LONG_STRING_PARAM("status-suffix", &status_suffix, "Suffix for the status file, plain text: one row per requested method and trait or direction with status (ok, skipped, failed), reason and settings; written last, so its presence marks a run that reached the end (default: '.status.tsv')")

    LONG_STRING_PARAM("locus-suffix", &locus_suffix, "Suffix for the locus file, plain text: one row for the run with the marginal lead variants, the summary of every method that ran and the effective settings; rows of many runs can be concatenated (default: '.locus.tsv')")

    LONG_PARAM_GROUP("Cross-method options", NULL)
    LONG_STRING_PARAM("compare-preset", &compare_preset, "none (default) or harmonised: common settings for comparing the methods (--susie-L, --fmmr-Lx, --fmmr-Ly 10; --susie-max-iter, --mvsusie-max-iter 1000; --fmmr-max-iter 10000; --susie-tol, --fmmr-tol 1e-4; --susie-coverage 0.95; --susie-min-abs-corr 0.5; --residual-variance total; --mvsusie-prior coloc; --fmmr-samples 1000; --fmmr-seed 1). An option given on the command line keeps its value. The preset does not switch a method on")
    LONG_STRING_PARAM("residual-variance", &residual_variance, "Residual (co)variance of SuSiE, mvSuSiE and FinemappingMR: method (default; each method's own default), estimate or total. Sets --susie-residual, --mvsusie-residual and --fmmr-residual where they are not given")

    LONG_PARAM_GROUP("Auxiliary options", NULL)
    LONG_INT_PARAM("jump-thres-bp", &jump_thres_bp, "Jump threshold in base pairs for the variant index (default: 1000000)")
    LONG_INT_PARAM("max-allowed-vars", &max_allowed_vars, "Maximum number of allowed variants to store at once in memory (default: 1000000)")
    LONG_INT_PARAM("max-finemap-vars", &max_finemap_vars, "Skip SuSiE, coloc, mvSuSiE and FinemappingMR (header-only files, status skipped with reason too_many_variants) when the region has more variants than this; the marginal association is still written (default: 20000)")
    LONG_PARAM("strict", &strict, "Treat warnings about ignored options as errors, and return exit status 2 when a method is skipped because the data do not allow it (default: warnings, and exit status 0 for skips)")
    LONG_INT_PARAM("icol-pivar-idx", &icol_pivar_idx, "1-based column index for the variant ID in the pvar file (default: 9)")
    LONG_STRING_PARAM("colname-pheno-sample", &colname_pheno_sample, "When --sample is provided, the column name for the sample IDs in the phenotype file (default: 'pheno')")
    LONG_STRING_PARAM("colname-geno-sample", &colname_geno_sample, "When --sample is provided, the column name for the sample IDs in the phenotype file (default: 'geno')")
    LONG_PARAM("rint-before-adj", &rint_before_adj, "Perform rank-based inverse normal transformation before covariate adjustment (default: false)")
    LONG_PARAM("rint-after-adj", &rint_after_adj, "Perform rank-based inverse normal transformation after covariate adjustment (default: false)")
    LONG_PARAM("score", &score_test, "Use the REGENIE-style score test (residual variance under the null with N - 1 - k df for k linearly independent covariates, normal p-value) and report ZSTAT instead of the Wald TSTAT")
    LONG_PARAM("space-delim", &space_delim, QPGEN_SPACE_DELIM_HELP)

    LONG_PARAM_GROUP("SuSiE fine-mapping options", NULL)
    LONG_PARAM("susie", &run_susie, "Run SuSiE fine-mapping for each of the two traits in the region")
    LONG_INT_PARAM("susie-L", &susie_L, "Maximum number of single effects per independent fit or per joint mvSuSiE fit (default: 10)")
    LONG_INT_PARAM("susie-max-iter", &susie_max_iter, "Maximum number of IBSS iterations of the independent SuSiE fits (default: 1000)")
    LONG_DOUBLE_PARAM("susie-coverage", &susie_coverage, "Target coverage of credible sets (default: 0.95)")
    LONG_DOUBLE_PARAM("susie-min-abs-corr", &susie_min_abs_corr, "Minimum absolute correlation (purity) required to report a credible set (default: 0.5)")
    LONG_DOUBLE_PARAM("susie-tol", &susie_tol, "Convergence tolerance: absolute change in the ELBO between sweeps, for SuSiE and mvSuSiE (default: 1e-4)")
    LONG_PARAM("susie-no-standardize", &susie_no_standardize, "Use original genotype units in independent SuSiE fits; mvSuSiE uses standardized genotypes")
    LONG_STRING_PARAM("susie-residual", &susie_residual, "Residual variance of the independent SuSiE fits: estimate (default), or total = fixed at the sample variance of the adjusted trait")
    LONG_PARAM("output-lbf", &output_lbf, "Also write per-variant log Bayes factors (one column per single effect) for SuSiE, mvSuSiE or FinemappingMR")

    LONG_PARAM_GROUP("Paired multivariate SuSiE options", NULL)
    LONG_PARAM("mvsusie", &do_mvsusie, "Jointly fine-map the paired traits with a fixed mixture prior over covariance patterns and EM signal scales")
    LONG_STRING_PARAM("mvsusie-prior", &mv_prior_path, "Prior patterns: canonical (default; the published seven patterns, equal weights), coloc (single-trait weights p1/s and p2/s, nine shared variance-ratio patterns sharing p12/s, s = p1 + p2 + p12, from --coloc-p1/p2/p12), or a TSV of patterns: name, weight, var_trait1, cov_12, var_trait2 (standardized traits and genotypes; only relative sizes matter)")
    LONG_STRING_PARAM("mvsusie-residual", &mv_residual, "Residual covariance of the joint fit: estimate (default; the 2x2 matrix is re-estimated every sweep), or total = fixed at the covariance of the adjusted traits")
    LONG_STRING_PARAM("mvsusie-residual-var", &mv_residual_var_arg, "V1,V2: fixed residual variances of the two standardized traits, each in (0,1] (implies a fixed residual covariance)")
    LONG_STRING_PARAM("mvsusie-residual-corr", &mv_corr_arg, "Fixed residual correlation between the two standardized traits (implies a fixed residual covariance; default: sample correlation after adjustment)")
    LONG_DOUBLE_PARAM("mvsusie-pip-min-lbf", &mv_region.pip_min_lbf, "SNP-level pip_* and mean_beta_* use signals with a credible set or component lbf at least this value; 0 uses all signals (default: 2)")
    LONG_STRING_PARAM("mvsusie-start", &mv_region.start, "Start of the joint fit: both (default; the null start and a start from the merged credible sets of the two independent SuSiE fits, the higher ELBO is reported), default (null start only), or susie (SuSiE start only). The SuSiE fits are run for this also without --susie")
    LONG_STRING_PARAM("mvsusie-patterns-suffix", &mv_patterns_suffix, "Suffix for the mvSuSiE pattern output file, long format: one row per joint signal and prior pattern with the pattern's prior weight, its log Bayes factor without the weight and its posterior probability (default: '.mvsusie.patterns.tsv.gz')")
    LONG_INT_PARAM("mvsusie-max-iter", &mv_options.max_iter, "Maximum number of joint IBSS sweeps (default: 1000); uses --susie-L, --susie-tol, --susie-coverage and --susie-min-abs-corr")

    LONG_PARAM_GROUP("Colocalization options", NULL)
    LONG_PARAM("coloc", &run_coloc, "Run coloc colocalization of the two traits: coloc.susie for every pair of SuSiE credible sets, and coloc.abf's single-signal Bayes factors as set by --coloc-abf (requires --susie)")
    LONG_DOUBLE_PARAM("coloc-p1", &coloc_p1, "Prior probability that a variant is causal for trait 1 only (default: 1e-4)")
    LONG_DOUBLE_PARAM("coloc-p2", &coloc_p2, "Prior probability that a variant is causal for trait 2 only (default: 1e-4)")
    LONG_DOUBLE_PARAM("coloc-p12", &coloc_p12, "Prior probability that a variant is causal for both traits, used for every row (default: 5e-6)")
    LONG_STRING_PARAM("coloc-abf", &coloc_abf, "Single-signal ABF rows (as coloc.abf, from Wald statistics): fallback (default; only when a trait has no credible set), always, or never")
    LONG_DOUBLE_PARAM("coloc-abf-prior-sd", &coloc_abf_prior_sd, "Prior SD of the per-allele effect for the ABF, in units of the adjusted trait SD (default: 0.15)")

    LONG_PARAM_GROUP("Single-locus FinemappingMR options", NULL)
    LONG_PARAM("fmmr", &do_fmmr, "Fit the sample-overlap MR model in both directions by default")
    LONG_STRING_PARAM("fmmr-direction", &fmmr_direction, "both (default), forward (trait1 to trait2), or reverse (trait2 to trait1)")
    LONG_STRING_PARAM("fmmr-rho", &fmmr_rho_arg, "Overlap correlation (default: Pearson correlation of the two adjusted traits on complete cases)")
    LONG_INT_PARAM("fmmr-Lx", &fmmr_opt.Lx, "Maximum exposure effects (default: 10)")
    LONG_INT_PARAM("fmmr-Ly", &fmmr_opt.Ly, "Maximum direct outcome effects (default: 10)")
    LONG_PARAM("fmmr-robust", &fmmr_robust, "Safer settings in place of the R package's defaults: sets --fmmr-start both, --fmmr-gamma-tol 1e-3, --fmmr-max-iter 10000, --fmmr-se auto and --fmmr-min-exposure-z 6, each only where that option is not given")
    LONG_STRING_PARAM("fmmr-start", &fmmr_start, "Start of the fit: reference (default; all at zero, as the R package), ratio (exposure effects from an exposure-only pass, slope from the model's ratio update), zero (the same exposure effects, slope 0), or both (ratio and zero, the higher ELBO is kept)")
    LONG_INT_PARAM("fmmr-max-iter", &fmmr_opt.max_iter, "Maximum number of full variational updates (default: 1000, the value of the R package's max_iter; the R loop stops after max_iter - 1 updates, so 999 is the package's exact limit)")
    LONG_DOUBLE_PARAM("fmmr-tol", &fmmr_opt.tol, "Absolute tolerance on successive ELBO values (default: 1e-4)")
    LONG_DOUBLE_PARAM("fmmr-gamma-tol", &fmmr_opt.gamma_tol, "Also require the slope to change by at most this many posterior SDs in a sweep, with an extrapolated remaining change of at most 0.05 SD; 0 uses the ELBO rule alone, as the R package (default: 0)")
    LONG_DOUBLE_PARAM("fmmr-min-exposure-z", &fmmr_opt.min_exposure_z, "Report the slope as NA (fit_status weak_exposure) when the largest |z| of the exposure is below this value; 0 disables, as the R package (default: 0)")
    LONG_STRING_PARAM("fmmr-both-on-disagree", &fmmr_on_disagree, "Applies only with --fmmr-start both, when the two converged starts differ by more than sqrt(gamma_total_var) (fit_status starts_disagree, flag starts_disagree): mask (default; slope, SE, interval and variance decomposition NA) or resolve (they are reported from the fit with the higher ELBO; fit_status stays starts_disagree)")
    LONG_STRING_PARAM("fmmr-se", &fmmr_se, "Variance of corrected_se and the interval: standard (default; gamma_total_var, as the R package), auto (conservative when |rho| >= 0.5, else standard), or conservative (gamma_total_var_conservative)")
    LONG_STRING_PARAM("fmmr-residual", &fmmr_residual, "Noise covariance of the model: total (default; unit variances and correlation rho, as the R package) or estimate (the 2x2 residual covariance is re-estimated every sweep; the conservative SE is used and --fmmr-rho is not allowed)")
    LONG_INT_PARAM("fmmr-samples", &fmmr_opt.samples, "Posterior draws for MR slope uncertainty and local genetic variance summaries (default: 1000)")
    LONG_INT_PARAM("fmmr-seed", &fmmr_opt.seed, "Non-negative seed for the posterior draws (default: 1)")
    END_LONG_PARAMS();

    pl.Add(new longParams("Available Options", longParameters));
    pl.Read(argc, argv);
    // true if the option was given on the command line, whatever its value
    // (the parser also marks the exclusive neighbours of a given option)
    auto given = [&longParameters](const char* name) {
        for(const longParamList& e : longParameters) {
            if ( e.desc && e.value && !strcmp(e.desc, name) ) return (bool)e.touched;
        }
        error("Internal error: given() called with unknown option --%s", name);
        return false;
    };
    // The option parser reads integers with atoi(), which wraps out-of-range values silently.
    for(int32_t i = 1; i + 1 < argc; ++i) {
        if ( strncmp(argv[i], "--", 2) ) continue;
        for(const longParamList& e : longParameters) {
            if ( !e.desc || !e.value || e.type != LP_INT_PARAM || !e.touched || strcmp(e.desc, argv[i] + 2) ) continue;
            char* end = nullptr;
            errno = 0;
            const long long v = std::strtoll(argv[i + 1], &end, 10);
            if ( end != argv[i + 1] && *end == '\0' &&
                 (errno == ERANGE || v > std::numeric_limits<int32_t>::max() || v < std::numeric_limits<int32_t>::min()) )
                error("--%s %s is out of the range of a 32-bit integer", e.desc, argv[i + 1]);
        }
    }
    // ---- --fmmr-robust -------------------------------------------------------
    // Fills in five FinemappingMR options that were not given. It comes before
    // the preset: explicit option, --fmmr-robust, --compare-preset, default.
    std::set<std::string> robust_set; // options that --fmmr-robust set
    if ( fmmr_robust && do_fmmr ) {
        std::string applied, kept;
        auto robust = [&](const char* name, const std::string& text) {
            std::string& list = given(name) ? kept : applied;
            if ( !given(name) ) robust_set.insert(name);
            list += std::string(list.empty() ? "--" : ", --") + name + (given(name) ? "" : " " + text);
            return !given(name);
        };
        if ( robust("fmmr-start", "both") ) fmmr_start = "both";
        if ( robust("fmmr-gamma-tol", "1e-3") ) fmmr_opt.gamma_tol = 1e-3;
        if ( robust("fmmr-max-iter", "10000") ) fmmr_opt.max_iter = 10000;
        if ( robust("fmmr-se", "auto") ) fmmr_se = "auto";
        if ( robust("fmmr-min-exposure-z", "6") ) fmmr_opt.min_exposure_z = 6;
        notice("--fmmr-robust sets %s", applied.empty() ? "nothing (its five options were given)" : applied.c_str());
        if ( !kept.empty() ) notice("--fmmr-robust: given on the command line and kept: %s", kept.c_str());
    }
    // ---- --compare-preset and --residual-variance ----------------------------
    // Both only fill in options that were not given, so an explicit option wins.
    // Order: explicit per-method option, --fmmr-robust, --residual-variance, preset, default.
    const bool any_finemap = run_susie || do_mvsusie || do_fmmr;
    std::string preset_label = "none", preset_overrides; // for the locus file
    bool fmmr_residual_by_umbrella = false;
    if ( any_finemap ) {
        if ( compare_preset != "none" && compare_preset != "harmonised" )
            error("--compare-preset must be none or harmonised (got '%s')", compare_preset.c_str());
        twotrait::ResidualMode mode;
        if ( residual_variance != "method" && !twotrait::parse_residual_mode(residual_variance, mode) )
            error("--residual-variance must be method, estimate or total (got '%s')", residual_variance.c_str());
        if ( compare_preset == "harmonised" ) {
            std::string applied;
            // keep: the option was given; it is an override when its value differs
            auto apply = [&](const char* name, bool differs, const std::string& text) {
                // an option set by --fmmr-robust counts as given
                const bool kept = given(name) || robust_set.count(name);
                if ( !kept ) applied += std::string(applied.empty() ? "--" : ", --") + name + " " + text;
                else if ( differs ) preset_overrides += std::string(preset_overrides.empty() ? "" : ",") + name;
                return !kept;
            };
            auto preset_int = [&](const char* name, int32_t& var, int32_t value) {
                if ( apply(name, var != value, std::to_string(value)) ) var = value;
            };
            auto preset_double = [&](const char* name, double& var, double value) {
                if ( apply(name, var != value, fmt_num(value)) ) var = value;
            };
            auto preset_string = [&](const char* name, std::string& var, const char* value) {
                if ( apply(name, var != value, value) ) var = value;
            };
            preset_int("susie-L", susie_L, 10);
            preset_int("fmmr-Lx", fmmr_opt.Lx, 10);
            preset_int("fmmr-Ly", fmmr_opt.Ly, 10);
            preset_int("susie-max-iter", susie_max_iter, 1000);
            preset_int("mvsusie-max-iter", mv_options.max_iter, 1000);
            preset_int("fmmr-max-iter", fmmr_opt.max_iter, 10000);
            preset_double("susie-tol", susie_tol, 1e-4);
            preset_double("fmmr-tol", fmmr_opt.tol, 1e-4);
            preset_double("susie-coverage", susie_coverage, 0.95);
            preset_double("susie-min-abs-corr", susie_min_abs_corr, 0.5);
            preset_string("residual-variance", residual_variance, "total");
            preset_string("mvsusie-prior", mv_prior_path, "coloc");
            preset_int("fmmr-samples", fmmr_opt.samples, 1000);
            preset_int("fmmr-seed", fmmr_opt.seed, 1);
            // per-method residual options that depart from the preset's mode
            for (const char* name : {"susie-residual", "mvsusie-residual", "fmmr-residual"}) {
                const std::string& value = !strcmp(name, "susie-residual") ? susie_residual : !strcmp(name, "mvsusie-residual") ? mv_residual : fmmr_residual;
                if ( given(name) && value != "total" ) preset_overrides += std::string(preset_overrides.empty() ? "" : ",") + name;
            }
            for (const char* name : {"mvsusie-residual-var", "mvsusie-residual-corr"})
                if ( given(name) ) preset_overrides += std::string(preset_overrides.empty() ? "" : ",") + name;
            preset_label = preset_overrides.empty() ? "harmonised" : "harmonised+custom";
            notice("--compare-preset harmonised sets %s", applied.empty() ? "nothing (every option of the preset was given)" : applied.c_str());
            if ( !preset_overrides.empty() ) {
                std::string list = preset_overrides;
                for (size_t at = 0; (at = list.find(',', at)) != std::string::npos; at += 4) list.replace(at, 1, ", --");
                notice("--compare-preset harmonised: given on the command line with another value and kept: --%s", list.c_str());
            }
        }
        if ( residual_variance != "method" ) {
            std::string applied;
            auto set_mode = [&](const char* name, std::string& var) {
                if ( given(name) ) return false;
                var = residual_variance;
                applied += std::string(applied.empty() ? "--" : ", --") + name;
                return true;
            };
            set_mode("susie-residual", susie_residual);
            set_mode("mvsusie-residual", mv_residual);
            fmmr_residual_by_umbrella = set_mode("fmmr-residual", fmmr_residual);
            notice("--residual-variance %s sets %s", residual_variance.c_str(),
                   applied.empty() ? "nothing (the three per-method options were given)" : (applied + " " + residual_variance).c_str());
        }
    }
    pl.Status(); // after the preset, so that the log shows the effective values
    const char table_delim = table_delimiter(space_delim);
    if ( !cat_cov_names.empty() && covf.empty() ) {
        error("--cat-cov-names requires --cov");
    }
    if ( !cov_names.empty() && covf.empty() ) {
        error("--cov-names requires --cov");
    }

    // must precede the first BLAS call (Accelerate reads its setting once)
    if ( n_threads < 0 )
        error("--threads must be >= 0 (got %d)", n_threads);
    if ( n_threads > 0 && !blas_threads::set_threads(n_threads) )
        warning("--threads %d ignored: the linear-algebra backend (%s) does not support setting the thread count",
                n_threads, blas_threads::backend().c_str());

    // check required arguments
    if ( phef.empty() ) {
        error("Phenotype file (--pheno) is required");
    }
    if ( region.empty() ) {
        error("Region (--region) is required");
    }
    if ( outf.empty() ) {
        error("Output prefix (--out) is required");
    }
    if ( trait1.empty() || trait2.empty() ) {
        error("Both --trait1 and --trait2 are required");
    }
    if ( trait1 == trait2 ) {
        error("--trait1 and --trait2 must be different traits (got '%s' for both)", trait1.c_str());
    }
    // Every value is checked here, before any output file is opened.
    {
        // CHROM:BEG-END with decimal BEG and END (the shared parser reads other text as
        // position 0). Split as cbe_t does, at the first colon and the first dash after it.
        const size_t colon = region.find(':');
        const size_t dash = colon == std::string::npos ? std::string::npos : region.find('-', colon + 1);
        bool valid = colon != std::string::npos && colon > 0 && dash != std::string::npos;
        for(size_t i = 0; valid && i < colon; ++i) valid = !std::isspace((unsigned char)region[i]);
        long long beg = 0, end = 0;
        if ( valid ) {
            const std::string b = region.substr(colon + 1, dash - colon - 1), e = region.substr(dash + 1);
            valid = !b.empty() && !e.empty() && b.size() <= 10 && e.size() <= 10 &&
                    b.find_first_not_of("0123456789") == std::string::npos &&
                    e.find_first_not_of("0123456789") == std::string::npos;
            if ( valid ) {
                beg = std::atoll(b.c_str());
                end = std::atoll(e.c_str());
                valid = beg >= 1 && beg <= end && end <= std::numeric_limits<int32_t>::max();
            }
        }
        if ( !valid )
            error("--region must be CHROM:BEG-END with 1 <= BEG <= END (got '%s')", region.c_str());
    }
    // table formats, as accepted by the phenotype reader
    if ( pheno_format != "regenie" && pheno_format != "tensorqtl" && pheno_format != "tsv-sample-col" && pheno_format != "tsv-sample-row" )
        error("--pheno-format must be regenie, tensorqtl, tsv-sample-col or tsv-sample-row (got '%s')", pheno_format.c_str());
    if ( cov_format != "regenie" && cov_format != "tsv-sample-col" && cov_format != "tsv-sample-row" )
        error("--cov-format must be regenie, tsv-sample-col or tsv-sample-row (got '%s')", cov_format.c_str());
    if ( !(min_af >= 0 && min_af <= max_af && max_af <= 1) )
        error("--min-af and --max-af must satisfy 0 <= --min-af <= --max-af <= 1 (got %g and %g)", min_af, max_af);
    if ( !(min_ac >= 0 && min_ac <= max_ac) )
        error("--min-ac and --max-ac must satisfy 0 <= --min-ac <= --max-ac (got %g and %g)", min_ac, max_ac);
    if ( icol_pivar_idx < 1 )
        error("--icol-pivar-idx must be >= 1 (got %d)", icol_pivar_idx);
    if ( jump_thres_bp < 0 )
        error("--jump-thres-bp must be >= 0 (got %d)", jump_thres_bp);
    if ( max_cat_levels < 2 )
        error("--max-cat-levels must be >= 2 (got %d)", max_cat_levels);
    if ( max_allowed_vars < 1 )
        error("--max-allowed-vars must be >= 1 (got %d)", max_allowed_vars);
    if ( max_finemap_vars < 1 )
        error("--max-finemap-vars must be >= 1 (got %d)", max_finemap_vars);
    // Options given without the method that uses them: a warning each, an error with --strict.
    int32_t n_ignored = 0;
    auto ignored_options = [&](std::initializer_list<const char*> names, const char* why) {
        std::string list;
        for (const char* name : names)
            if (given(name)) list += std::string(list.empty() ? "--" : ", --") + name;
        if ( list.empty() ) return;
        warning("%s %s and will be ignored", list.c_str(), why);
        ++n_ignored;
    };
    if ( (run_susie || do_mvsusie) && susie_L < 1 ) {
        error("--susie-L must be >= 1 (got %d)", susie_L);
    }
    // credible-set rules, shared by SuSiE, mvSuSiE and FinemappingMR
    if ( any_finemap ) {
        if ( !(susie_coverage > 0 && susie_coverage <= 1) ) {
            error("--susie-coverage must be in (0, 1] (got %g)", susie_coverage);
        }
        if ( !(susie_min_abs_corr >= 0 && susie_min_abs_corr <= 1) ) {
            error("--susie-min-abs-corr must be in [0, 1] (got %g)", susie_min_abs_corr);
        }
    }
    // the coloc priors are also the class weights of --mvsusie-prior coloc
    if ( run_coloc || (do_mvsusie && mv_prior_path == "coloc") ) {
        if ( !(coloc_p1 > 0 && coloc_p1 < 1) || !(coloc_p2 > 0 && coloc_p2 < 1) || !(coloc_p12 > 0 && coloc_p12 < 1) ) {
            error("--coloc-p1, --coloc-p2 and --coloc-p12 must be in (0, 1) (got %g, %g, %g)", coloc_p1, coloc_p2, coloc_p12);
        }
        if ( !(coloc_p1 + coloc_p2 + coloc_p12 < 1) ) {
            error("--coloc-p1 + --coloc-p2 + --coloc-p12 must be below 1 (got %g)", coloc_p1 + coloc_p2 + coloc_p12);
        }
    }
    std::vector<mvsusie::Pattern> mv_prior;
    if (do_mvsusie) {
        mv_options.L = susie_L;
        mv_options.tol = susie_tol;
        if (mv_options.max_iter < 1)
            error("--mvsusie-max-iter must be >= 1 (got %d)", mv_options.max_iter);
        if (!std::isfinite(susie_tol) || susie_tol <= 0)
            error("--susie-tol must be a finite number > 0 (got %g)", susie_tol);
        twotrait::residual_mode_option("mvsusie-residual", mv_residual);
        if (mv_region.start != "both" && mv_region.start != "default" && mv_region.start != "susie")
            error("--mvsusie-start must be both, default or susie (got '%s')", mv_region.start.c_str());
        if (!(std::isfinite(mv_region.pip_min_lbf) && mv_region.pip_min_lbf >= 0))
            error("--mvsusie-pip-min-lbf must be a finite number >= 0 (got %g)", mv_region.pip_min_lbf);
        if (given("mvsusie-residual-corr")) {
            char* end = nullptr;
            mv_region.residual_corr = std::strtod(mv_corr_arg.c_str(), &end);
            if (end == mv_corr_arg.c_str() || *end != '\0' || !(std::abs(mv_region.residual_corr) < 1))
                error("--mvsusie-residual-corr must be a number strictly between -1 and 1");
        }
        if (given("mvsusie-residual-var")) {
            const char* text = mv_residual_var_arg.c_str();
            char* end = nullptr;
            mv_region.residual_var(0) = std::strtod(text, &end);
            bool valid = end != text && *end == ',';
            if (valid) {
                const char* second = end + 1;
                mv_region.residual_var(1) = std::strtod(second, &end);
                valid = end != second && *end == '\0';
            }
            if (!valid || !(mv_region.residual_var.minCoeff() > 0 && mv_region.residual_var.maxCoeff() <= 1))
                error("--mvsusie-residual-var must be two comma-separated numbers V1,V2, each in (0,1] (got '%s')", text);
        }
        // Fixed values take the place of the default mode, not of an explicit one.
        const bool mv_fixed = given("mvsusie-residual-var") || given("mvsusie-residual-corr");
        const char* const mv_fixed_by = given("mvsusie-residual-var") && given("mvsusie-residual-corr") ? "--mvsusie-residual-var and --mvsusie-residual-corr"
                                        : given("mvsusie-residual-var") ? "--mvsusie-residual-var" : "--mvsusie-residual-corr";
        if (mv_fixed && given("mvsusie-residual") && mv_residual == "estimate")
            error("--mvsusie-residual estimate cannot be combined with %s, which fix the residual covariance", mv_fixed_by);
        if (given("mvsusie-residual-var") && given("mvsusie-residual") && mv_residual == "total")
            error("--mvsusie-residual total fixes the residual variances at 1 and cannot be combined with --mvsusie-residual-var");
        mv_options.estimate_residual = !mv_fixed && mv_residual == "estimate";
        mv_region.residual_mode = mv_fixed ? "fixed" : mv_residual;
        if (mv_fixed)
            notice("mvSuSiE residual covariance fixed: %s given", mv_fixed_by);
        else
            notice("mvSuSiE residual covariance: %s", mv_options.estimate_residual ? "estimated each sweep (--mvsusie-residual estimate)"
                                                      : "fixed at the covariance of the adjusted traits (--mvsusie-residual total)");
        mv_region.coverage = susie_coverage;
        mv_region.purity = susie_min_abs_corr;
        if (given("mvsusie-prior") && mv_prior_path.empty())
            error("--mvsusie-prior must be canonical, coloc or the path of a TSV of patterns (got an empty value)");
        mv_prior = mvsusie::read_prior(mv_prior_path, coloc_p1, coloc_p2, coloc_p12);
    } else {
        if (given("mvsusie-prior") || given("mvsusie-residual-corr"))
            error("--mvsusie-prior and --mvsusie-residual-corr require --mvsusie");
        ignored_options({"mvsusie-residual", "mvsusie-residual-var", "mvsusie-pip-min-lbf", "mvsusie-start", "mvsusie-max-iter",
                         "mvsusie-patterns-suffix"},
                        "given without --mvsusie");
    }
    if (do_fmmr) {
        if (fmmr_direction != "both" && fmmr_direction != "forward" && fmmr_direction != "reverse")
            error("--fmmr-direction must be both, forward, or reverse");
        if (fmmr_start == "both") fmmr_opt.start = fmmr::Start::both;
        else if (fmmr_start == "ratio") fmmr_opt.start = fmmr::Start::ratio;
        else if (fmmr_start == "zero") fmmr_opt.start = fmmr::Start::zero;
        else if (fmmr_start == "reference") fmmr_opt.start = fmmr::Start::reference;
        else error("--fmmr-start must be both, ratio, zero, or reference (got '%s')", fmmr_start.c_str());
        if (fmmr_se == "auto") fmmr_opt.se = fmmr::Se::automatic;
        else if (fmmr_se == "standard") fmmr_opt.se = fmmr::Se::standard;
        else if (fmmr_se == "conservative") fmmr_opt.se = fmmr::Se::conservative;
        else error("--fmmr-se must be auto, standard, or conservative (got '%s')", fmmr_se.c_str());
        fmmr_opt.residual = twotrait::residual_mode_option("fmmr-residual", fmmr_residual) == twotrait::ResidualMode::estimate
                            ? fmmr::Residual::estimate : fmmr::Residual::total;
        if (fmmr_opt.residual == fmmr::Residual::estimate) {
            if (given("fmmr-rho"))
                error("--fmmr-rho cannot be used with --fmmr-residual estimate%s: the residual correlation is estimated",
                      fmmr_residual_by_umbrella ? " (set by --residual-variance)" : "");
            // only an explicit --fmmr-se standard is an ignored option (standard is the default)
            if (fmmr_opt.se == fmmr::Se::standard && given("fmmr-se")) {
                warning("--fmmr-se standard is ignored with --fmmr-residual estimate: the conservative variance is used");
                ++n_ignored;
            }
        }
        if (fmmr_on_disagree != "mask" && fmmr_on_disagree != "resolve")
            error("--fmmr-both-on-disagree must be mask or resolve (got '%s')", fmmr_on_disagree.c_str());
        fmmr_opt.resolve_disagree = fmmr_opt.start == fmmr::Start::both && fmmr_on_disagree == "resolve";
        if (given("fmmr-both-on-disagree") && fmmr_opt.start != fmmr::Start::both) {
            warning("--fmmr-both-on-disagree has no effect without --fmmr-start both (--fmmr-start is %s)", fmmr_start.c_str());
            ++n_ignored;
        }
        if (!(std::isfinite(fmmr_opt.gamma_tol) && fmmr_opt.gamma_tol >= 0))
            error("--fmmr-gamma-tol must be a finite number >= 0 (got %g)", fmmr_opt.gamma_tol);
        if (!(std::isfinite(fmmr_opt.min_exposure_z) && fmmr_opt.min_exposure_z >= 0))
            error("--fmmr-min-exposure-z must be a finite number >= 0 (got %g)", fmmr_opt.min_exposure_z);
        fmmr_opt.output_lbf = output_lbf;
        if (fmmr_opt.Lx < 1) error("--fmmr-Lx must be >= 1 (got %d)", fmmr_opt.Lx);
        if (fmmr_opt.Ly < 1) error("--fmmr-Ly must be >= 1 (got %d)", fmmr_opt.Ly);
        if (fmmr_opt.max_iter < 1) error("--fmmr-max-iter must be >= 1 (got %d)", fmmr_opt.max_iter);
        if (fmmr_opt.samples < 2) error("--fmmr-samples must be >= 2 (got %d)", fmmr_opt.samples);
        if (!(fmmr_opt.tol > 0 && std::isfinite(fmmr_opt.tol)))
            error("--fmmr-tol must be a finite number > 0 (got %g)", fmmr_opt.tol);
        if (fmmr_opt.seed < 0) error("--fmmr-seed must be >= 0 (got %d)", fmmr_opt.seed);
        if (given("fmmr-rho")) {
            char* end;
            fmmr_rho = std::strtod(fmmr_rho_arg.c_str(), &end);
            if (end == fmmr_rho_arg.c_str() || *end || !(std::abs(fmmr_rho) < 1))
                error("--fmmr-rho must be a number strictly between -1 and 1");
        }
    }
    if (!do_fmmr) {
        ignored_options({"fmmr-direction", "fmmr-rho", "fmmr-Lx", "fmmr-Ly", "fmmr-start", "fmmr-max-iter",
                         "fmmr-tol", "fmmr-gamma-tol", "fmmr-min-exposure-z", "fmmr-both-on-disagree", "fmmr-se",
                         "fmmr-residual", "fmmr-samples", "fmmr-seed", "fmmr-robust"}, "given without --fmmr");
    }
    if ( !any_finemap ) {
        ignored_options({"output-lbf"}, "requires --susie, --mvsusie or --fmmr");
        ignored_options({"susie-coverage", "susie-min-abs-corr", "max-finemap-vars", "compare-preset", "residual-variance"},
                        "given without --susie, --mvsusie or --fmmr");
    }
    if ( run_coloc && !run_susie ) {
        error("--coloc requires --susie (coloc.susie runs on top of the SuSiE fits)");
    }
    // The second start of mvSuSiE needs the SuSiE fits; without --susie they are
    // computed with the same --susie-* settings and no SuSiE file is written.
    const bool susie_for_start = do_mvsusie && !run_susie && mv_region.start != "default";
    const bool need_susie_fits = run_susie || susie_for_start;
    if ( need_susie_fits ) {
        if ( susie_max_iter < 1 ) {
            error("--susie-max-iter must be >= 1 (got %d)", susie_max_iter);
        }
        if ( !(std::isfinite(susie_tol) && susie_tol > 0) ) {
            error("--susie-tol must be a finite number > 0 (got %g)", susie_tol);
        }
    }
    if ( need_susie_fits ) twotrait::residual_mode_option("susie-residual", susie_residual);
    if ( run_coloc ) {
        if ( coloc_abf != "fallback" && coloc_abf != "always" && coloc_abf != "never" ) {
            error("--coloc-abf must be fallback, always or never (got '%s')", coloc_abf.c_str());
        }
        if ( !(std::isfinite(coloc_abf_prior_sd) && coloc_abf_prior_sd > 0) ) {
            error("--coloc-abf-prior-sd must be a finite number > 0 (got %g)", coloc_abf_prior_sd);
        }
    }
    else {
        ignored_options({"coloc-abf", "coloc-abf-prior-sd", "coloc-suffix", "coloc-snp-suffix"}, "given without --coloc");
        if ( !(do_mvsusie && mv_prior_path == "coloc") )
            ignored_options({"coloc-p1", "coloc-p2", "coloc-p12"}, "given without --coloc or --mvsusie-prior coloc");
    }
    // The independent SuSiE fits also run for the mvSuSiE start (--mvsusie-start both or susie).
    if ( !need_susie_fits )
        ignored_options({"susie-max-iter", "susie-residual", "susie-no-standardize"},
                        "given without --susie or an mvSuSiE start that uses the SuSiE fits (mvSuSiE uses --mvsusie-max-iter and standardized genotypes, FinemappingMR --fmmr-max-iter)");
    if ( !need_susie_fits && !do_mvsusie )
        ignored_options({"susie-L", "susie-tol"}, "given without --susie or --mvsusie (FinemappingMR uses --fmmr-Lx, --fmmr-Ly and --fmmr-tol)");
    if ( !run_susie )
        ignored_options({"susie-cs-suffix", "susie-effects-suffix", "susie-lbf-suffix"}, "given without --susie");
    else if ( !output_lbf )
        ignored_options({"susie-lbf-suffix"}, "given without --output-lbf");

    // set up the association input object and configure the parameters
    ind_assoc_input input;
    input.set_table_delimiter(table_delim);
    input.set_categorical_covariates(split_comma_list(cat_cov_names), max_cat_levels);
    input.set_covariate_columns(expand_name_ranges(cov_names));
    input.set_jump_thres_bp(jump_thres_bp);
    input.set_icol_pivar_idx(icol_pivar_idx - 1); // convert to 0-based index
    input.set_rint_before_adj(rint_before_adj);
    input.set_rint_after_adj(rint_after_adj);
    // complete cases: samples missing either trait are excluded, so that both traits
    // share one sample set (and hence the design, X'X and the LD used by SuSiE)
    input.set_drop_missing_pheno_samples(true, true);
    input.set_minmax_af(min_af, max_af);
    input.set_minmax_ac(min_ac, max_ac);
    cbe_t region_cbe(region.c_str());
    if ( loco1f.empty() != loco2f.empty() ) {
        error("--loco1 and --loco2 must be given together (LOCO-adjusting only one of the two traits is not supported)");
    }
    if ( !loco1f.empty() && !predf.empty() ) {
        error("Specify only one of --loco1/--loco2 (.loco file per trait) and --pred (*_pred.list file)");
    }
    if ( pgenlistf.empty() && (pgenf.empty() || pivarf.empty() || psamf.empty()) )
        error("Either --pgen-list or --pgen, --pivar, and --psam must be provided");

    // Final names of all requested outputs; two options must not name the same file.
    const std::string assoc_path = outf + assoc_suffix;
    const std::string cs_path = outf + susie_cs_suffix;
    const std::string lbf_path = outf + susie_lbf_suffix;
    const std::string effects_path = outf + susie_effects_suffix;
    const std::string coloc_path = outf + coloc_suffix;
    const std::string coloc_snp_path = outf + coloc_snp_suffix;
    const std::string status_path = outf + status_suffix;
    const std::string locus_path = outf + locus_suffix;
    {
        std::vector<std::string> paths = { assoc_path, status_path, locus_path };
        if ( run_susie ) {
            paths.push_back(cs_path);
            paths.push_back(effects_path);
            if ( output_lbf ) paths.push_back(lbf_path);
        }
        if ( run_coloc ) {
            paths.push_back(coloc_path);
            paths.push_back(coloc_snp_path);
        }
        if ( do_fmmr )
            for (const std::string& path : fmmr::RegionOutputs::paths(outf, output_lbf)) paths.push_back(path);
        if ( do_mvsusie )
            for (const std::string& path : mvsusie::RegionOutputs::paths(outf, output_lbf, mv_patterns_suffix)) paths.push_back(path);
        std::set<std::string> seen;
        for (const std::string& path : paths)
            if ( !seen.insert(path).second )
                error("Output files collide: %s is named twice (check the --*-suffix options)", path.c_str());
    }
    if ( strict && n_ignored > 0 )
        error("--strict: %d warning(s) above about options that are ignored", n_ignored);

    // The input files named on the command line must be readable before an output is
    // opened: opening removes the files of an earlier run.
    {
        auto readable = [](const char* option, const std::string& path) {
            if ( path.empty() ) return;
            struct stat st;
            if ( stat(path.c_str(), &st) != 0 || S_ISDIR(st.st_mode) || access(path.c_str(), R_OK) != 0 )
                error("Cannot read the input file of --%s: %s", option, path.c_str());
        };
        if ( !pgenlistf.empty() ) readable("pgen-list", pgenlistf);
        else {
            readable("pgen", pgenf);
            readable("psam", psamf);
            readable("pivar", pivarf);
        }
        readable("pheno", phef);
        readable("cov", covf);
        readable("sample", samplef);
        readable("loco1", loco1f);
        readable("loco2", loco2f);
        readable("pred", predf);
    }

    // Open all requested outputs before reading the samples or genotypes. Each is
    // written under a temporary name and renamed when its method has finished.
    // The status and locus files come first: opening removes the file of an earlier
    // run, and a status file must not outlive the other files of its run.
    TextOutput out_status(status_path); // written last
    TextOutput out_locus(locus_path);
    TextOutput out_assoc(assoc_path);
    TextOutput out_cs, out_lbf, out_eff, out_coloc, out_coloc_snp;
    if ( run_susie ) {
        out_cs.open(cs_path);
        if ( output_lbf ) out_lbf.open(lbf_path);
        out_eff.open(effects_path);
    }
    if ( run_coloc ) {
        out_coloc.open(coloc_path);
        out_coloc_snp.open(coloc_snp_path);
    }
    htsFile* wf = out_assoc.fp();
    htsFile* wcs = out_cs.fp();
    htsFile* wlbf = out_lbf.fp();
    htsFile* weff = out_eff.fp();
    htsFile* wco = out_coloc.fp();
    htsFile* wsnp = out_coloc_snp.fp();
    fmmr::RegionOutputs fmmr_outputs{};
    if (do_fmmr) fmmr_outputs.open(outf, output_lbf);
    mvsusie::RegionOutputs mv_outputs{};
    if (do_mvsusie) mv_outputs.open(outf, output_lbf, mv_patterns_suffix);

    if ( !loco1f.empty() ) {
        std::map<std::string, std::string> trait2loco;
        trait2loco[trait1] = loco1f;
        trait2loco[trait2] = loco2f;
        input.set_loco_trait_files(trait2loco, region_cbe.chrom.c_str());
    }
    else if ( !predf.empty() ) {
        input.set_loco(predf.c_str(), region_cbe.chrom.c_str(), ind_assoc_input::LOCO_PRED_LIST);
    }
    if ( !samplef.empty() ) {
        input.set_subset_sample_file(samplef.c_str());
    }
    {
        std::vector<std::string> subset_pheno_ids;
        subset_pheno_ids.push_back(trait1);
        subset_pheno_ids.push_back(trait2);
        input.set_subset_pheno_ids(subset_pheno_ids);
    }

    // register missing-value strings before the phenotype/covariate files are read,
    // so they are detected instead of being parsed as 0
    input.pheno_matrix.add_missing_strs(missing_str);
    input.cov_matrix.add_missing_strs(missing_str);

    notice("Loading genotype data from pgen files for region %s (at most %d variants)", region.c_str(), max_allowed_vars);
    if ( !pgenlistf.empty() ) { // list is provided
        input.process_pgenlist(pgenlistf.c_str(), phef.c_str(), pheno_format.c_str(), covf.c_str(), cov_format.c_str());
    }
    else { // single pgen file is provided
        input.process_single_pgen(pgenf.c_str(), pivarf.c_str(), psamf.c_str(), phef.c_str(), pheno_format.c_str(), covf.c_str(), cov_format.c_str());
    }

    // read all genotypes of the region as one single chunk
    int32_t n_loaded_vars = input.load_genotype_chunk(region_cbe.chrom.c_str(), region_cbe.beg1, region_cbe.end0, max_allowed_vars);
    if ( n_loaded_vars >= max_allowed_vars ) {
        error("Maximum number of allowed variants reached. Please increase the --max-allowed-vars parameter to a larger value (current value: %d)", max_allowed_vars);
    }

    if ( input.pheno_matrix.has_missing )
        error("Unexpected missing phenotype values after sample matching");

    // Locate the two traits by name: the column order of the phenotype matrix is
    // not assumed to follow (trait1, trait2).
    const std::vector<std::string>& pheno_ids = input.pheno_matrix.pheno_ids;
    const int32_t n_traits = 2;
    if ( (int32_t)pheno_ids.size() != n_traits )
        error("Expected 2 traits (%s, %s) in the phenotype matrix but found %d", trait1.c_str(), trait2.c_str(), (int32_t)pheno_ids.size());
    int32_t trait_cols[2] = { -1, -1 }; // trait_cols[t] = phenotype column of trait (t+1)
    for(int32_t c = 0; c < n_traits; ++c) {
        if ( pheno_ids[c] == trait1 ) trait_cols[0] = c;
        else if ( pheno_ids[c] == trait2 ) trait_cols[1] = c;
    }
    if ( trait_cols[0] < 0 || trait_cols[1] < 0 )
        error("Cannot find trait %s and/or %s in the phenotype matrix", trait1.c_str(), trait2.c_str());
    const std::string trait_names[2] = { trait1, trait2 };

    // The marginal regression below assumes mean-centered phenotypes (it uses
    // y'y - (x'y)^2/x'x as the residual sum of squares). Covariate adjustment
    // centers the phenotypes implicitly, but without --cov they are raw. Center
    // explicitly, and put the columns in (trait1, trait2) order.
    Eigen::MatrixXd Y(input.pheno_matrix.pheno_mat.rows(), n_traits); // n x 2, centered
    for(int32_t t = 0; t < n_traits; ++t) {
        Y.col(t) = input.pheno_matrix.pheno_mat.col(trait_cols[t]);
        if ( Y.rows() > 0 ) Y.col(t).array() -= Y.col(t).mean();
    }

    // ---- Region-level statistics, shared by the marginal test and SuSiE ----
    // See region-assoc: the genotype matrix is moved into a SuSiE design, which
    // centers and (unless --susie-no-standardize) scales its columns in place.
    const int32_t n_samples = (int32_t)Y.rows();
    // --susie-no-standardize applies to the SuSiE fits, also to those run only for
    // the mvSuSiE start; the joint fit then works with the column SDs of this design.
    const bool standardize_design = !susie_no_standardize || !need_susie_fits;
    susie::SusieDesign design(std::move(input.geno_chunk.geno_mat), standardize_design);
    const Eigen::MatrixXd XtY_std = design.crossprod(Y);           // p x 2, design scale
    const Eigen::VectorXd& col_scale = design.col_scale();
    const Eigen::VectorXd x_sq_norms = (col_scale.array().square() * design.xtx()).matrix();
    const Eigen::MatrixXd XtY = col_scale.asDiagonal() * XtY_std;  // p x 2, per allele
    const Eigen::RowVectorXd y_sq_norms = Y.colwise().squaredNorm();

    // After --rint-after-adj or LOCO, the phenotype is not orthogonal to the covariates: the
    // Wald test and the fine-mapping methods use its residual on [1, C], the score test its y'y.
    Eigen::RowVectorXd y_rss;
    const bool use_y_rss = input.pheno_cov_rss(Y, y_rss);
    if ( use_y_rss ) {
        double max_share = 0;
        for(Eigen::Index k = 0; k < Y.cols(); ++k) {
            if ( y_sq_norms(k) > 0 ) max_share = std::max(max_share, 1.0 - y_rss(k) / y_sq_norms(k));
        }
        notice("The covariates explain at most %.3g%% of the transformed phenotypes' y'y (the Wald test, SuSiE, mvSuSiE and FinemappingMR use the residual sum of squares; --score uses y'y)",
               100.0 * max_share);
    }

    // ---- Marginal association of both traits ----
    std::vector<UnitStatus> statuses; // rows of the status file
    const auto assoc_start = std::chrono::steady_clock::now();
    std::vector<std::vector<slr_sumstat_t> > rect_results;
    if ( score_test ) {
        const int32_t n_cov = 1 + input.n_cov_df; // rank of [1, C]
        notice("Performing marginal association analysis with the score test (n_cov = %d including the intercept)...", n_cov);
        if ( !simple_rect_score_test_from_stats(n_samples, x_sq_norms, y_sq_norms, XtY, n_cov, rect_results) ) {
            error("Failed to perform marginal association analysis");
        }
    }
    else {
        notice("Performing marginal association analysis with the Wald t-test (df = N - 2 - %d)...", input.n_cov_df);
        if ( !simple_rect_regression_from_stats(n_samples, x_sq_norms, use_y_rss ? y_rss : y_sq_norms, XtY, rect_results, input.n_cov_df) ) {
            error("Failed to perform marginal association analysis");
        }
    }

    {
        hprintf(wf, "#CHROM\tGENPOS\tID\tALLELE0\tALLELE1\tA1FREQ\tN\tN_RR\tN_RA\tN_AA\tTEST");
        const char* stat_name = score_test ? "ZSTAT" : "TSTAT";
        for(int32_t t = 0; t < n_traits; ++t) {
            const char* id = trait_names[t].c_str();
            hprintf(wf, "\tBETA.%s\tSE.%s\t%s.%s\tLOG10P.%s", id, id, stat_name, id, id);
        }
        hprintf(wf, "\n");
        for(int32_t j = 0; j < n_loaded_vars; ++j) {
            const cpra_t& cpra = input.geno_chunk.v_cpra[j];
            const var_cnt_t& vcnt = input.geno_chunk.var_cnts[j];
            double a1freq = (double)(vcnt.ac) / (double)(vcnt.an);
            hprintf(wf, "%s\t%d\t%s\t%s\t%s\t%.6g\t%d\t%d\t%d\t%d\tLinear",
                cpra.chrom.c_str(), cpra.pos, cpra.to_string().c_str(), cpra.ref.c_str(), cpra.alts.c_str(),
                a1freq, vcnt.gcs[0] + vcnt.gcs[1] + vcnt.gcs[2], vcnt.gcs[0], vcnt.gcs[1], vcnt.gcs[2]);
            for(int32_t t = 0; t < n_traits; ++t) {
                const slr_sumstat_t& ss = rect_results[j][t];
                hprintf(wf, "\t%.6g\t%.6g\t%.6g\t%.6g", ss.beta, ss.se, ss.tstat, ss.log10p);
            }
            hprintf(wf, "\n");
        }
        out_assoc.commit();
        notice("Marginal associations written to %s%s", outf.c_str(), assoc_suffix.c_str());
        UnitStatus unit;
        unit.method = "assoc";
        unit.unit = ".";
        unit.seconds = seconds_since(assoc_start);
        statuses.push_back(unit);
    }

    // ---- Fine-mapping methods, in the order SuSiE, coloc, mvSuSiE, FinemappingMR ----
    const int32_t n_vars = input.geno_chunk.n_variants;
    const int32_t n_usable = n_vars - design.n_unusable(); // variants with nonzero variance in the design
    std::vector<susie::SusieResult> susie_res; // [trait1, trait2]
    char region_buf[256];
    snprintf(region_buf, sizeof(region_buf), "%s_%d_%d", region_cbe.chrom.c_str(), region_cbe.beg1, region_cbe.end0);
    const std::string region_str(region_buf);

    // LOCO subtraction and post-adjustment RINT can reintroduce a covariate
    // component. paired_y is the phenotype projected off the covariates, as G is;
    // SuSiE is fitted on it, and mvSuSiE and FinemappingMR take their trait norms
    // and correlation from it.
    // X'Y already equals X'M_C Y because the genotype columns are residuals.
    Eigen::MatrixXd projected_y;
    if (input.pheno_transformed_after_cov && input.cov_resid) {
        projected_y = Y;
        input.cov_resid->residualize(projected_y);
    }
    const Eigen::MatrixXd& paired_y = projected_y.size() ? projected_y : Y;

    // ---- Preflight: data conditions under which no fine-mapping method can run ----
    // Such a run is not an error: the methods are skipped, their files are
    // header-only and the status file gives the reason.
    // A trait whose sum of squares after the covariate adjustment is at rounding level of
    // the one before it (a constant trait, or a linear combination of the covariates) has
    // zero variance: what is left is rounding noise, not exactly 0.
    bool trait_degenerate = false;
    for(int32_t t = 0; t < n_traits; ++t) {
        const int32_t c = trait_cols[t];
        if ( c < input.pheno_ss_adj.size() && c < input.pheno_ss_raw.size() &&
             !(input.pheno_ss_adj(c) > 1e-20 * input.pheno_ss_raw(c)) ) trait_degenerate = true;
    }
    UnitStatus preflight;
    if ( any_finemap ) {
        char text[200] = "";
        const char* code = nullptr;
        if ( n_vars == 0 ) {
            code = "no_variants";
            snprintf(text, sizeof(text), "no variants loaded in the region");
        }
        else if ( n_usable == 0 ) {
            code = "no_usable_variants";
            snprintf(text, sizeof(text), "none of the %d loaded variants is usable", n_vars);
        }
        else if ( n_samples < 2 ) {
            code = "too_few_samples";
            snprintf(text, sizeof(text), "%d sample(s) with both traits", n_samples);
        }
        else if ( trait_degenerate || !(paired_y.allFinite() && paired_y.colwise().squaredNorm().minCoeff() > 0) ) {
            code = "zero_trait_variance";
            snprintf(text, sizeof(text), "an adjusted trait has zero variance or non-finite values");
        }
        else if ( n_vars > max_finemap_vars ) {
            code = "too_many_variants";
            snprintf(text, sizeof(text), "%d variants in the region, more than --max-finemap-vars %d", n_vars, max_finemap_vars);
        }
        if ( code ) {
            preflight.set(UnitState::SKIPPED, code, text);
            warning("Skipping the fine-mapping methods (%s): %s; writing header-only output", code, text);
        }
    }
    const bool can_finemap = any_finemap && preflight.state == UnitState::OK;

    // Build X'X once, before any method: FinemappingMR always needs it, SuSiE
    // uses it when p <= n, and mvSuSiE (when it shares this design) picks up the
    // cached matrix.
    const bool build_gram = can_finemap && (do_fmmr || ((need_susie_fits || (do_mvsusie && n_vars <= mvsusie::gram_max_p)) && n_vars <= n_samples));
    // Rough peak of the dense matrices: X, X'X and FinemappingMR's LD matrix.
    double peak_gb = std::numeric_limits<double>::quiet_NaN();
    if ( can_finemap ) {
        const double np = (double)n_samples * n_vars, pp = (double)n_vars * n_vars;
        peak_gb = 0.2 + 8.0 * (np + (build_gram ? pp : 0.0) + (do_fmmr ? (double)n_usable * n_usable : 0.0)) / 1e9;
        notice("Estimated peak memory of the fine-mapping methods: %.2f GB (%d samples, %d variants%s)",
               peak_gb, n_samples, n_vars, build_gram ? ", with X'X" : "");
        if ( peak_gb > 16.0 )
            warning("The estimated peak memory is %.1f GB; consider a smaller region or a lower --max-finemap-vars", peak_gb);
    }
    if ( build_gram ) {
        notice("Building X'X once for the fine-mapping methods (%d x %d, %.2f GB)", n_vars, n_vars, 8.0 * n_vars * n_vars / 1e9);
        try {
            design.XtX();
        }
        catch (const std::bad_alloc&) {
            preflight.set(UnitState::FAILED, "out_of_memory", "out of memory while building X'X");
            warning("Out of memory while building X'X; the fine-mapping methods fail and their output is header-only");
        }
    }
    // a failure of one method after this point leaves the other methods' files complete
    const bool methods_run = can_finemap && preflight.state == UnitState::OK;

    // ---- SuSiE fine-mapping of each trait (optional) ------------------------
    UnitStatus susie_status[2];
    for(int32_t t = 0; t < n_traits; ++t) {
        susie_status[t].method = "susie";
        susie_status[t].unit = trait_names[t];
    }
    auto write_susie_headers = [&]() {
        // credible-set output: one row per variant that belongs to a credible set
        hprintf(wcs, "%s", SUSIE_CS_HEADER);
        // per-effect output: one row per trait and single effect, with the fit summary
        hprintf(weff, "%s", SUSIE_EFFECTS_HEADER);
        // optional per-variant LBF output: one row per variant, --susie-L lbf columns
        if ( output_lbf ) hprintf(wlbf, "%s%s\n", SUSIE_LBF_HEADER, susie::lbf_header(susie_L).c_str());
    };
    if ( run_susie ) write_susie_headers();
    if ( need_susie_fits && !methods_run ) {
        // header-only outputs, so that the set of output files depends only on the options
        for(int32_t t = 0; t < n_traits; ++t) susie_status[t].set(preflight.state, preflight.reason, preflight.message);
    }
    else if ( need_susie_fits ) {
        susie::SusieOptions sopt;
        sopt.L = susie_L;
        sopt.max_iter = susie_max_iter;
        sopt.tol = susie_tol;
        sopt.standardize = !susie_no_standardize; // already applied by the shared design
        sopt.estimate_residual_variance = (susie_residual == "estimate");


        try {
            debug_fail("susie", false);
            notice("Running SuSiE fine-mapping for traits %s and %s over %d variants (residual variance: %s)%s",
                   trait1.c_str(), trait2.c_str(), n_vars,
                   sopt.estimate_residual_variance ? "estimated" : "fixed at the variance of the adjusted trait",
                   run_susie ? "" : "; used only for the mvSuSiE start (--mvsusie-start), no SuSiE file is written");
            susie_res.reserve(n_traits);
            for(int32_t t = 0; t < n_traits; ++t) {
                const std::string& trait = trait_names[t];
                const auto trait_start = std::chrono::steady_clock::now();
                // trait-specific work only: the design (standardized X, X'X) is shared
                susie_res.push_back(susie::fit_susie_trait(design, paired_y.col(t), XtY_std.col(t), sopt, susie_coverage, susie_min_abs_corr));
                const susie::SusieResult& res = susie_res.back();
                notice("SuSiE trait %s: %d credible set(s), niter=%d, converged=%d, sigma2=%.6g, elbo=%.6f",
                       trait.c_str(), (int)res.cs.size(), res.fit.niter, (int)res.fit.converged, res.fit.sigma2,
                       res.fit.elbo.empty() ? std::numeric_limits<double>::quiet_NaN() : res.fit.elbo.back());
                if ( !res.fit.converged )
                    warning("SuSiE did not converge for trait %s within %d iterations; consider increasing --susie-max-iter", trait.c_str(), susie_max_iter);
                susie_status[t].niter = res.fit.niter;
                susie_status[t].converged = res.fit.converged;
                susie_status[t].n_cs = (int32_t)res.cs.size();
                susie_status[t].seconds = seconds_since(trait_start);
                if ( !run_susie ) continue; // fits only, for the mvSuSiE start

                // one row per variant in each credible set
                const Eigen::VectorXd geno_sd = twotrait::geno_sd(design);
                for(int32_t c = 0; c < (int32_t)res.cs.size(); ++c) {
                    const susie::CredibleSet& cs = res.cs[c];
                    const int32_t l = cs.effect_index;      // single effect defining this CS
                    const int32_t cs_id = c + 1;            // 1-based CS id within the trait
                    const int32_t cs_size = (int32_t)cs.variables.size();
                    for(int32_t m = 0; m < cs_size; ++m) {
                        const int32_t j = cs.variables[m];
                        const cpra_t& cpra = input.geno_chunk.v_cpra[j];
                        const var_cnt_t& vcnt = input.geno_chunk.var_cnts[j];
                        const slr_sumstat_t& ss = rect_results[j][t]; // marginal association
                        const double af = (double)vcnt.ac / (double)vcnt.an;
                        const double var_lbf = (l < (int32_t)res.fit.lbf_variable.rows()) ? res.fit.lbf_variable(l, j) : 0.0;
                        // per ALT allele: the design column is the genotype divided by col_scale
                        const double mu = res.fit.mu(l, j), sj = col_scale(j);
                        hprintf(wcs, "%s\t%s\t%.6g\t%d\t%.6g\t%s\t%d\t%d\t%.6g\t%.6g\t%.6g\t%.6g\t%.6g\t%d\t%.6g\t%.6g\t%.6g"
                                     "\t%d\t%.6g\t%.6g\t%s\t%s\t%.6g\t%.6g\t%d\t%d\t%.6g\n",
                            trait.c_str(),
                            cpra.to_string().c_str(),   // variant C:P:R:A
                            res.fit.pip(j),             // marginal PIP
                            cs_id,
                            res.fit.alpha(l, j),        // posterior prob within this CS
                            region_str.c_str(),
                            n_vars,                     // number of variants tested in the region
                            cs_size,
                            cs.lbf,                     // log BF of the single effect defining this CS
                            var_lbf,                    // log BF of this variant under that effect
                            res.fit.mu(l, j),           // posterior mean | inclusion
                            res.fit.mu2(l, j),          // posterior 2nd moment | inclusion
                            af,
                            ss.n_obs,                   // sample size
                            ss.beta,                    // marginal BETA
                            ss.se,                      // marginal SE
                            ss.log10p,                  // marginal LOG10P
                            l + 1,                      // signal_id: idx1 / idx2 of the coloc output, lbf.L column
                            mu / sj, std::sqrt(std::max(0.0, res.fit.mu2(l, j) - mu * mu)) / sj,
                            cpra.ref.c_str(), cpra.alts.c_str(), std::min(af, 1.0 - af), vcnt.ac, vcnt.an, vcnt.an / 2,
                            geno_sd(j));
                    }
                }

                // one row per single effect of the fit, with or without a credible set
                {
                    const int32_t L_fit = (int32_t)res.fit.V.size();
                    int32_t n_active = 0;
                    for(int32_t l = 0; l < L_fit; ++l) n_active += ( res.fit.V(l) > res.fit.prior_tol );
                    std::vector<int32_t> cs_of(L_fit, 0); // 1-based cs_id of each effect, 0 = none
                    for(int32_t c = 0; c < (int32_t)res.cs.size(); ++c) cs_of[res.cs[c].effect_index] = c + 1;
                    const double var_y = n_samples > 1 ? paired_y.col(t).squaredNorm() / (n_samples - 1.0)
                                                       : std::numeric_limits<double>::quiet_NaN();
                    const double elbo = res.fit.elbo.empty() ? std::numeric_limits<double>::quiet_NaN() : res.fit.elbo.back();
                    for(int32_t l = 0; l < L_fit; ++l) {
                        const susie::CsDiagnostic& dg = res.diagnostics[l];
                        const bool has_set = dg.lead_variant >= 0; // a candidate set was formed (active effect)
                        hprintf(weff, "%s\t%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%d\n",
                            trait.c_str(), region_str.c_str(), n_samples, n_vars, n_usable,
                            l + 1,                                  // idx1 / idx2 of the coloc output
                            dg.status,                              // inactive, low_purity, duplicate or reported
                            cs_of[l] ? std::to_string(cs_of[l]).c_str() : "NA",
                            fmt_num(res.fit.V(l), 8).c_str(),       // on the scale of the SuSiE design
                            fmt_num(res.fit.lbf(l), 8).c_str(),
                            has_set ? input.geno_chunk.v_cpra[dg.lead_variant].to_string().c_str() : "NA",
                            has_set ? fmt_num(res.fit.alpha(l, dg.lead_variant)).c_str() : "NA",
                            has_set ? std::to_string(dg.candidate_size).c_str() : "NA",
                            fmt_num(dg.coverage).c_str(), fmt_num(dg.purity).c_str(),
                            dg.duplicate_of >= 0 ? std::to_string(dg.duplicate_of + 1).c_str() : "NA",
                            res.fit.niter, (int)res.fit.converged,
                            fmt_num(elbo, 10).c_str(), fmt_num(res.fit.sigma2, 8).c_str(), fmt_num(var_y, 8).c_str(),
                            susie_residual.c_str(), n_active, (int32_t)res.cs.size());
                    }
                }

                // per-variant LBF for every variant (optional); NA for a variant unusable in the design
                if ( output_lbf ) {
                    for(int32_t j = 0; j < n_vars; ++j) {
                        const cpra_t& cpra = input.geno_chunk.v_cpra[j];
                        const var_cnt_t& vcnt = input.geno_chunk.var_cnts[j];
                        const double af = (double)vcnt.ac / (double)vcnt.an;
                        const bool usable = col_scale(j) > 0;
                        hprintf(wlbf, "%s\t%s\t%s\t%d\t%.6g\t%s%s\n", trait.c_str(), cpra.to_string().c_str(), region_str.c_str(), n_vars, af,
                                usable ? fmt_num(res.fit.pip(j)).c_str() : "NA",
                                susie::lbf_values(res.fit, j, susie_L, usable).c_str());
                    }
                }
            }
            debug_fail("susie", true);
        }
        catch (const std::exception& e) {
            // The files hold partial rows: start them again as header-only.
            warning("SuSiE failed (%s: %s)%s", exception_reason(e), e.what(), run_susie ? "; writing header-only SuSiE output" : "");
            susie_res.clear();
            for(int32_t t = 0; t < n_traits; ++t) {
                const double secs = susie_status[t].seconds;
                susie_status[t] = UnitStatus();
                susie_status[t].method = "susie";
                susie_status[t].unit = trait_names[t];
                susie_status[t].seconds = secs;
                susie_status[t].set(UnitState::FAILED, exception_reason(e), e.what());
                // Fits run only for the mvSuSiE start have a row when they fail, so that
                // the status file and the exit status report it.
                if ( !run_susie ) {
                    susie_status[t].message = "SuSiE fit for the mvSuSiE start: " + susie_status[t].message;
                    statuses.push_back(susie_status[t]);
                }
            }
            if ( run_susie ) {
                out_cs.restart();
                out_eff.restart();
                if ( output_lbf ) out_lbf.restart();
                wcs = out_cs.fp();
                weff = out_eff.fp();
                wlbf = out_lbf.fp();
                write_susie_headers();
            }
        }
    }
    if ( run_susie ) {
        out_cs.commit();
        out_eff.commit();
        if ( output_lbf ) out_lbf.commit();
        for(int32_t t = 0; t < n_traits; ++t) statuses.push_back(susie_status[t]);
        if ( !susie_res.empty() ) {
            notice("SuSiE credible sets written to %s", cs_path.c_str());
            notice("SuSiE per-effect summary written to %s", effects_path.c_str());
            if ( output_lbf ) notice("SuSiE per-variant LBF written to %s", lbf_path.c_str());
        }
    }

    // ---- coloc (optional) ---------------------------------------------------
    // method = susie: for every pair (credible set a of trait 1, credible set b of
    // trait 2), the per-variant log Bayes factors of the two single effects
    // defining the sets are combined as in coloc::coloc.bf_bf (coloc.susie).
    // method = abf: the single-signal approximate Bayes factors of coloc.abf for
    // both traits. method = mixed: a credible set of one trait against the ABF of
    // the other, which has no credible set. method = none: nothing to test.
    // Both traits are fine-mapped on the same variants, so coloc's variant-overlap
    // trimming (overlap.min) never applies. Variants unusable in the design
    // (monomorphic or non-finite) carry no information and are excluded; nsnps
    // counts the variants used. The priors are used as given on every row
    // (coloc.abf would reset them when nsnps * p >= 1).
    ColocLocus coloc_locus;
    UnitStatus coloc_status;
    if ( run_coloc ) {
        coloc_status.method = "coloc";
        coloc_status.unit = "pair";
        const auto coloc_start = std::chrono::steady_clock::now();
        hprintf(wco, "%s", COLOC_HEADER);
        hprintf(wsnp, "%s", COLOC_SNP_HEADER);
        if ( !methods_run ) {
            coloc_status.set(preflight.state, preflight.reason, preflight.message);
        }
        else if ( (int32_t)susie_res.size() != n_traits ) {
            coloc_status.set(UnitState::SKIPPED, "dependency_skipped", "the SuSiE fits failed");
            warning("Skipping coloc: the SuSiE fits failed; writing header-only output");
        }
        else {
            try {
                debug_fail("coloc", false);
            const susie::SusieResult& r1 = susie_res[0];
            const susie::SusieResult& r2 = susie_res[1];

            std::vector<int32_t> usable; // variant indices used by coloc
            usable.reserve(n_vars);
            for(int32_t j = 0; j < n_vars; ++j) {
                if ( col_scale(j) > 0 ) usable.push_back(j);
            }
            const int32_t nsnps = (int32_t)usable.size();
            if ( nsnps < n_vars )
                notice("coloc: %d of %d variants are unusable (zero variance or non-finite) and excluded", n_vars - nsnps, n_vars);

            const double p1 = coloc_p1, p2 = coloc_p2, p12 = coloc_p12;
            const int32_t n_cs1 = (int32_t)r1.cs.size();
            const int32_t n_cs2 = (int32_t)r2.cs.size();
            const bool any_missing = (n_cs1 == 0 || n_cs2 == 0);
            const bool do_mixed = (coloc_abf != "never") && ((n_cs1 == 0) != (n_cs2 == 0));
            const bool do_abf = (coloc_abf == "always") || (coloc_abf == "fallback" && any_missing);

            // prior mass of H1..H4 over the region
            {
                const double h3 = (double)nsnps * (nsnps - 1.0) * p1 * p2, h4 = (double)nsnps * p12;
                if ( (double)nsnps * (p1 + p2 + p12) + h3 > 1.0 )
                    notice("coloc: the priors of H1-H4 sum to more than 1 over %d variants (p1=%.3g, p2=%.3g, p12=%.3g); they are used as given, and imply P(H4 | H3 or H4) = %.3g",
                           nsnps, p1, p2, p12, h4 / (h3 + h4));
            }

            // rows of lbf_variable restricted to the usable variants
            auto lbf_row = [&usable](const susie::SusieFit& fit, int32_t l) {
                std::vector<double> v(usable.size());
                for(size_t i = 0; i < usable.size(); ++i) v[i] = fit.lbf_variable(l, usable[i]);
                return v;
            };

            // Single-signal log ABF of every usable variant, as coloc.abf for a
            // quantitative trait with known sdY: r = W^2 / (W^2 + se^2),
            // lABF = (log(1 - r) + r z^2) / 2, W = --coloc-abf-prior-sd * sdY. beta and
            // se are the Wald quantities whether or not --score was given.
            std::vector<double> labf[2];
            if ( do_mixed || do_abf ) {
                const double df = (double)n_samples - 2.0 - input.n_cov_df;
                int32_t n_bad = 0;
                for(int32_t t = 0; t < n_traits; ++t) {
                    const double yss = paired_y.col(t).squaredNorm();
                    const double sd_y = std::sqrt(yss / (n_samples - 1.0));
                    const double w2 = coloc_abf_prior_sd * coloc_abf_prior_sd * sd_y * sd_y;
                    labf[t].assign(nsnps, 0.0);
                    for(int32_t i = 0; i < nsnps; ++i) {
                        const int32_t j = usable[i];
                        const double xx = x_sq_norms(j), xy = XtY(j, t);
                        const double se2 = (yss - xy * xy / xx) / (df * xx);
                        if ( !(std::isfinite(se2) && se2 > 0) || !(w2 > 0) ) { ++n_bad; continue; }
                        const double z2 = (xy / xx) * (xy / xx) / se2;
                        const double r = w2 / (w2 + se2);
                        labf[t][i] = 0.5 * (std::log(se2 / (w2 + se2)) + r * z2);
                    }
                }
                if ( n_bad > 0 )
                    warning("coloc: %d trait-variant pairs have no finite positive standard error; their log ABF is set to 0", n_bad);
            }

            const std::string prior_cols = "\t" + fmt_num(p1) + "\t" + fmt_num(p2) + "\t" + fmt_num(p12);
            const std::string odds_cols = "\t" + (nsnps > 1 ? fmt_num(p12 / ((nsnps - 1.0) * p1 * p2)) : std::string("NA"))
                                        + "\t" + fmt_num(p12 / p1);
            int32_t n_rows = 0, n_h4 = 0;

            // One coloc row and its per-variant rows. a, b: 0-based credible set of
            // trait 1 / trait 2, or -1 when that side is the ABF.
            auto write_row = [&](const char* method, int32_t a, int32_t b,
                                 const std::vector<double>& l1, const std::vector<double>& l2) {
                const susie::CredibleSet* cs1 = a >= 0 ? &r1.cs[a] : nullptr;
                const susie::CredibleSet* cs2 = b >= 0 ? &r2.cs[b] : nullptr;
                const ColocPairResult cr = coloc_bf_pair(l1, l2, p1, p2, p12);
                auto id = [](int32_t v) { return v >= 0 ? std::to_string(v + 1) : std::string("NA"); };
                // cs_id in the SuSiE credible-set output; 1-based single-effect index (susieR's cs_index)
                const std::string ids = id(a) + "\t" + id(b) + "\t" + id(cs1 ? cs1->effect_index : -1) + "\t" + id(cs2 ? cs2->effect_index : -1);
                std::string n_shared = "NA"; // variants in both credible sets (descriptive only)
                if ( cs1 && cs2 ) {
                    int32_t k = 0;
                    for(int32_t v1 : cs1->variables) {
                        if ( std::find(cs2->variables.begin(), cs2->variables.end(), v1) != cs2->variables.end() ) ++k;
                    }
                    n_shared = std::to_string(k);
                }
                const bool converged = (!cs1 || r1.fit.converged) && (!cs2 || r2.fit.converged);
                hprintf(wco, "%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%.6g\t%.6g\t%.6g\t%.6g\t%.6g\t%s\t%s\t%d\t%d%s\t%s\t%s\t%s\t%s%s\n",
                    trait1.c_str(), trait2.c_str(), region_str.c_str(), nsnps, ids.c_str(),
                    input.geno_chunk.v_cpra[usable[cr.hit1]].to_string().c_str(),
                    input.geno_chunk.v_cpra[usable[cr.hit2]].to_string().c_str(),
                    cs1 ? std::to_string(cs1->variables.size()).c_str() : "NA",
                    cs2 ? std::to_string(cs2->variables.size()).c_str() : "NA",
                    n_shared.c_str(),
                    cr.pp[0], cr.pp[1], cr.pp[2], cr.pp[3], cr.pp[4],
                    method, converged ? "ok" : "susie_not_converged", n_cs1, n_cs2, prior_cols.c_str(),
                    // 12 digits, so that the posterior probabilities can be recomputed for any prior
                    fmt_num(cr.lsum[0], 12).c_str(), fmt_num(cr.lsum[1], 12).c_str(), fmt_num(cr.lsum[2], 12).c_str(), fmt_num(cr.lsum[3], 12).c_str(),
                    odds_cols.c_str());
                // P(variant is the shared causal variant | H4), with the two lbf vectors used
                for(int32_t i = 0; i < nsnps; ++i) {
                    hprintf(wsnp, "%s\t%s\t%s\t%.6g\t%.6g\t%.6g\n", input.geno_chunk.v_cpra[usable[i]].to_string().c_str(),
                            method, ids.c_str(), l1[i], l2[i], cr.snp_pp_h4[i]);
                }
                ++n_rows;
                if ( cr.pp[4] > 0.8 ) ++n_h4;
                // the locus file's answer: susie rows before mixed rows before the abf row
                const int32_t rank = !strcmp(method, "susie") ? 3 : !strcmp(method, "mixed") ? 2 : 1;
                if ( rank == 1 ) {
                    coloc_locus.abf_pp_h4 = fmt_num(cr.pp[4]);
                    coloc_locus.abf_pp_h3 = fmt_num(cr.pp[3]);
                }
                if ( rank > coloc_locus.rank ) {
                    coloc_locus.rank = rank;
                    coloc_locus.n_pairs = 0;
                    coloc_locus.best = -1;
                    coloc_locus.method = method;
                }
                if ( rank == coloc_locus.rank ) {
                    ++coloc_locus.n_pairs;
                    if ( cr.pp[4] > coloc_locus.best ) {
                        coloc_locus.best = cr.pp[4];
                        coloc_locus.pp_h4 = fmt_num(cr.pp[4]);
                        coloc_locus.pp_h3 = fmt_num(cr.pp[3]);
                        coloc_locus.cs1 = id(a);
                        coloc_locus.cs2 = id(b);
                    }
                }
            };

            notice("Running coloc over %d variants (%s: %d, %s: %d credible sets; p1=%.3g, p2=%.3g, p12=%.3g, --coloc-abf %s)",
                   nsnps, trait1.c_str(), n_cs1, trait2.c_str(), n_cs2, p1, p2, p12, coloc_abf.c_str());
            if ( !any_missing && (!r1.fit.converged || !r2.fit.converged) )
                warning("coloc.susie is run on a SuSiE fit that did not converge; interpret the posterior probabilities with caution");

            // Pairs are listed with the trait-1 set varying fastest (as expand.grid in
            // coloc.bf_bf), over credible sets in cs_id order (ascending single-effect
            // index). susieR orders credible sets by purity, so match rows to R's
            // coloc.susie output on idx1/idx2, not on row position.
            for(int32_t b = 0; b < n_cs2; ++b) {
                const std::vector<double> l2 = lbf_row(r2.fit, r2.cs[b].effect_index);
                for(int32_t a = 0; a < n_cs1; ++a)
                    write_row("susie", a, b, lbf_row(r1.fit, r1.cs[a].effect_index), l2);
            }
            // one trait without a credible set: each set of the other trait against its ABF
            if ( do_mixed ) {
                for(int32_t a = 0; a < n_cs1; ++a) write_row("mixed", a, -1, lbf_row(r1.fit, r1.cs[a].effect_index), labf[1]);
                for(int32_t b = 0; b < n_cs2; ++b) write_row("mixed", -1, b, labf[0], lbf_row(r2.fit, r2.cs[b].effect_index));
            }
            if ( do_abf ) write_row("abf", -1, -1, labf[0], labf[1]);

            if ( n_rows == 0 ) {
                // --coloc-abf never and a trait without a credible set
                hprintf(wco, "%s\t%s\t%s\t%d\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tnone\tno_credible_set\t%d\t%d%s\tNA\tNA\tNA\tNA%s\n",
                        trait1.c_str(), trait2.c_str(), region_str.c_str(), nsnps, n_cs1, n_cs2, prior_cols.c_str(), odds_cols.c_str());
                notice("coloc: no pair to test (%s: %d, %s: %d credible sets; --coloc-abf never); one row with method none written",
                       trait1.c_str(), n_cs1, trait2.c_str(), n_cs2);
                coloc_status.reason = n_cs1 == 0 && n_cs2 == 0 ? "no_cs_both" : n_cs1 == 0 ? "no_cs_trait1" : "no_cs_trait2";
                coloc_locus.method = "none";
            }
            else {
                notice("coloc: %d row(s) written (%d susie, %d mixed, %d abf); %d with PP.H4 > 0.8", n_rows,
                       n_cs1 * n_cs2, do_mixed ? n_cs1 + n_cs2 : 0, (int)do_abf, n_h4);
            }
            coloc_status.n_cs = n_rows; // rows tested
                debug_fail("coloc", true);
            }
            catch (const std::exception& e) {
                warning("coloc failed (%s: %s); writing header-only coloc output", exception_reason(e), e.what());
                coloc_status = UnitStatus();
                coloc_status.method = "coloc";
                coloc_status.unit = "pair";
                coloc_status.set(UnitState::FAILED, exception_reason(e), e.what());
                coloc_locus = ColocLocus();
                out_coloc.restart();
                out_coloc_snp.restart();
                wco = out_coloc.fp();
                wsnp = out_coloc_snp.fp();
                hprintf(wco, "%s", COLOC_HEADER);
                hprintf(wsnp, "%s", COLOC_SNP_HEADER);
            }
        }
        out_coloc.commit();
        out_coloc_snp.commit();
        coloc_status.seconds = seconds_since(coloc_start);
        statuses.push_back(coloc_status);
        if ( coloc_status.state == UnitState::OK )
            notice("coloc results written to %s and %s", coloc_path.c_str(), coloc_snp_path.c_str());
    }


    // ---- mvSuSiE: one joint fit of the paired traits (optional) -------------
    UnitStatus mv_status;
    mvsusie::RegionSummary mv_summary;
    if (do_mvsusie) {
        const auto mv_start = std::chrono::steady_clock::now();
        // The SuSiE coefficients are per unit of the SuSiE design's columns; their
        // SDs convert them to the standardized genotypes of the joint fit.
        mvsusie::SusieFits mv_susie;
        if ( (int32_t)susie_res.size() == n_traits && n_samples > 1 ) {
            mv_susie.fits = &susie_res;
            mv_susie.col_sd = (design.xtx() / (n_samples - 1.0)).sqrt().matrix();
        }
        // With --susie-no-standardize the shared design is in original genotype
        // units; the joint fit then uses its column SDs instead of a standardized copy.
        auto run_joint = [&](const UnitStatus* skip) {
            mv_summary = mvsusie::RegionSummary();
            return mvsusie::run_region(design, paired_y, XtY_std, input.geno_chunk, rect_results,
                                       trait_names, region_str, mv_outputs, mv_prior, mv_options, mv_region, mv_susie, skip,
                                       &mv_summary);
        };
        if ( !methods_run ) {
            mv_status = run_joint(&preflight); // header-only
        }
        else {
            try {
                debug_fail("mvsusie", false);
                mv_status = run_joint(nullptr);
                debug_fail("mvsusie", true);
            }
            catch (const std::exception& e) {
                warning("mvSuSiE failed (%s: %s); writing header-only mvSuSiE output", exception_reason(e), e.what());
                UnitStatus failed;
                failed.set(UnitState::FAILED, exception_reason(e), e.what());
                mv_outputs.restart();
                mv_status = run_joint(&failed);
            }
        }
        mv_outputs.close(outf);
        mv_status.seconds = seconds_since(mv_start);
        statuses.push_back(mv_status);
    }

    // ---- FinemappingMR in one or both directions (optional) -----------------
    std::vector<UnitStatus> fmmr_status;
    std::vector<fmmr::DirectionSummary> fmmr_summary;
    if (do_fmmr) {
        const auto fmmr_start_time = std::chrono::steady_clock::now();
        auto run_fmmr = [&](const UnitStatus* skip) {
            fmmr_summary.clear();
            return fmmr::run_region(design, paired_y, XtY_std, input.geno_chunk,
                                    rect_results, trait_names, region_str, fmmr_outputs, fmmr_opt, fmmr_direction,
                                    fmmr_rho, susie_coverage, susie_min_abs_corr, skip, &fmmr_summary);
        };
        if ( !methods_run ) {
            fmmr_status = run_fmmr(&preflight); // header-only
        }
        else {
            try {
                debug_fail("fmmr", false);
                fmmr_status = run_fmmr(nullptr);
                debug_fail("fmmr", true);
            }
            catch (const std::exception& e) {
                warning("FinemappingMR failed (%s: %s); writing header-only FinemappingMR output", exception_reason(e), e.what());
                UnitStatus failed;
                failed.set(UnitState::FAILED, exception_reason(e), e.what());
                fmmr_outputs.restart();
                fmmr_status = run_fmmr(&failed);
            }
        }
        fmmr_outputs.close(outf);
        // one time for the method: the directions share the scores and the LD matrix
        const double secs = seconds_since(fmmr_start_time);
        for (UnitStatus& unit : fmmr_status) {
            unit.seconds = secs;
            statuses.push_back(unit);
        }
    }

    // ---- Effective settings of every method, for the locus and status files ----
    std::map<std::string, std::string> settings;
    {
        char buf[640];
        settings["assoc"] = score_test ? "test=score" : "test=wald";
        snprintf(buf, sizeof(buf), "L=%d;max_iter=%d;tol=%g;coverage=%g;min_abs_corr=%g;residual=%s;standardize=%d",
                 susie_L, susie_max_iter, susie_tol, susie_coverage, susie_min_abs_corr, susie_residual.c_str(), (int)!susie_no_standardize);
        settings["susie"] = buf;
        snprintf(buf, sizeof(buf), "p1=%g;p2=%g;p12=%g;abf=%s;abf_prior_sd=%g", coloc_p1, coloc_p2, coloc_p12, coloc_abf.c_str(), coloc_abf_prior_sd);
        settings["coloc"] = buf;
        // prior weight of the patterns for trait 1 only, trait 2 only and both traits
        double prior_weights[3] = { 0, 0, 0 };
        for (const mvsusie::Pattern& pattern : mv_prior) {
            const bool on1 = pattern.covariance(0, 0) > 0, on2 = pattern.covariance(1, 1) > 0;
            if ( on1 || on2 ) prior_weights[on1 && on2 ? 2 : on2 ? 1 : 0] += pattern.weight;
        }
        snprintf(buf, sizeof(buf), "L=%d;max_iter=%d;tol=%g;coverage=%g;min_abs_corr=%g;residual=%s;prior=%s;start=%s;pip_min_lbf=%g;prior_weights=%.6g/%.6g/%.6g",
                 susie_L, mv_options.max_iter, susie_tol, susie_coverage, susie_min_abs_corr, mv_region.residual_mode.c_str(),
                 mv_prior_path.empty() ? "canonical" : (mv_prior_path == "canonical" || mv_prior_path == "coloc") ? mv_prior_path.c_str() : "file",
                 mv_region.start.c_str(), mv_region.pip_min_lbf, prior_weights[0], prior_weights[1], prior_weights[2]);
        settings["mvsusie"] = buf;
        // --fmmr-residual estimate always uses the conservative variance
        snprintf(buf, sizeof(buf), "Lx=%d;Ly=%d;max_iter=%d;tol=%g;gamma_tol=%g;min_exposure_z=%g;start=%s;both_on_disagree=%s;se=%s;residual=%s;rho=%s;samples=%d;seed=%d;coverage=%g;min_abs_corr=%g;robust=%s",
                 fmmr_opt.Lx, fmmr_opt.Ly, fmmr_opt.max_iter, fmmr_opt.tol, fmmr_opt.gamma_tol, fmmr_opt.min_exposure_z,
                 fmmr_start.c_str(), fmmr_opt.start == fmmr::Start::both ? fmmr_on_disagree.c_str() : "NA",
                 fmmr_opt.residual == fmmr::Residual::estimate ? "conservative" : fmmr_se.c_str(), fmmr_residual.c_str(), std::isnan(fmmr_rho) ? "sample" : fmt_num(fmmr_rho).c_str(),
                 fmmr_opt.samples, fmmr_opt.seed, susie_coverage, susie_min_abs_corr, fmmr_robust ? "yes" : "no");
        settings["fmmr"] = buf;
    }
    auto count = [](int32_t v) { return v < 0 ? std::string("NA") : std::to_string(v); };

    // ---- Locus file: one row for the run ------------------------------------
    // Method columns repeat what the method's own files report; NA for a method
    // that was not requested or has header-only files.
    {
        const std::string na = "NA";
        std::vector<std::string> row = { LOCUS_SCHEMA, trait1, trait2, region_str, std::to_string(n_samples),
                                         std::to_string(input.n_cov_df), std::to_string(n_vars), std::to_string(n_usable) };
        auto state = [&na](bool requested, const UnitStatus& unit) { return requested ? std::string(unit_state_name(unit.state)) : na; };
        // SDs (n - 1) and correlation of the adjusted traits, as used by mvSuSiE and FinemappingMR
        const Eigen::RowVector2d y_norm = paired_y.colwise().norm();
        const bool y_ok = n_samples > 1 && !trait_degenerate && y_norm.allFinite() && y_norm.minCoeff() > 0;
        for(int32_t t = 0; t < n_traits; ++t) row.push_back(y_ok ? twotrait::number(y_norm(t) / std::sqrt(n_samples - 1.0)) : na);
        row.push_back(y_ok ? twotrait::number(paired_y.col(0).dot(paired_y.col(1)) / y_norm(0) / y_norm(1)) : na);
        // Lead variant of each trait: the usable variant with the largest squared
        // correlation with the adjusted trait (largest |z|), the first one on ties.
        int32_t lead[2] = { -1, -1 };
        for(int32_t t = 0; t < n_traits; ++t) {
            double best = -1;
            for(int32_t j = 0; y_ok && j < n_vars; ++j) {
                if ( !(design.xtx()(j) > 0) ) continue;
                const double r2 = XtY_std(j, t) * XtY_std(j, t) / (design.xtx()(j) * y_norm(t) * y_norm(t));
                if ( r2 > best ) { best = r2; lead[t] = j; }
            }
            row.push_back(lead[t] >= 0 ? input.geno_chunk.v_cpra[lead[t]].to_string() : na);
            row.push_back(lead[t] >= 0 ? fmt_num(rect_results[lead[t]][t].log10p) : na); // as in the association file
            row.push_back(lead[t] >= 0 ? fmt_num(best) : na);
        }
        if ( lead[0] >= 0 && lead[1] >= 0 ) {
            const double dot = design.X().col(lead[0]).dot(design.X().col(lead[1]));
            row.push_back(lead[0] == lead[1] ? "1" : fmt_num(dot * dot / (design.xtx()(lead[0]) * design.xtx()(lead[1]))));
        }
        else row.push_back(na);
        // SuSiE (also when the fits ran only for the mvSuSiE start)
        const bool have_susie = (int32_t)susie_res.size() == n_traits;
        row.push_back(state(need_susie_fits, susie_status[0]));
        for(int32_t t = 0; t < n_traits; ++t) row.push_back(have_susie ? std::to_string(susie_res[t].cs.size()) : na);
        for(int32_t t = 0; t < n_traits; ++t) row.push_back(have_susie ? std::to_string((int)susie_res[t].fit.converged) : na);
        for(int32_t t = 0; t < n_traits; ++t) // residual variance over the variance (n - 1) of the adjusted trait
            row.push_back(have_susie && y_ok ? fmt_num(susie_res[t].fit.sigma2 * (n_samples - 1.0) / (y_norm(t) * y_norm(t))) : na);
        // coloc
        const bool have_coloc = coloc_locus.method != "NA";
        row.push_back(state(run_coloc, coloc_status));
        row.push_back(coloc_locus.method);
        row.push_back(have_coloc ? std::to_string(coloc_locus.n_pairs) : na);
        for (const std::string* text : { &coloc_locus.pp_h4, &coloc_locus.pp_h3, &coloc_locus.cs1, &coloc_locus.cs2,
                                         &coloc_locus.abf_pp_h4, &coloc_locus.abf_pp_h3 })
            row.push_back(*text);
        // mvSuSiE
        row.push_back(state(do_mvsusie, mv_status));
        if ( mv_summary.filled ) {
            const mvsusie::RegionSummary& s = mv_summary;
            for (const std::string& text : { std::to_string(s.n_cs), std::to_string(s.niter), std::to_string(s.converged), s.start, s.start_status,
                                             twotrait::number(s.elbo_diff_starts), count(s.n_susie_cs_disjoint), s.residual_mode,
                                             twotrait::number(s.residual_var[0]), twotrait::number(s.residual_var[1]),
                                             twotrait::number(s.residual_corr), twotrait::number(s.max_p_shared),
                                             s.signal_at_max > 0 ? std::to_string(s.signal_at_max) : na })
                row.push_back(text);
        }
        else row.insert(row.end(), 13, na);
        // FinemappingMR: forward = trait1 -> trait2, reverse = trait2 -> trait1
        row.push_back(fmmr_summary.empty() ? na : twotrait::number(fmmr_summary[0].rho));
        row.push_back(fmmr_summary.empty() ? na : fmmr_summary[0].residual_mode);
        size_t unit_index = 0;
        for(int32_t x = 0; x < 2; ++x) {
            const bool requested = do_fmmr && fmmr_direction != (x == 0 ? "reverse" : "forward");
            row.push_back(requested && unit_index < fmmr_status.size() ? state(true, fmmr_status[unit_index]) : na);
            unit_index += requested;
            const fmmr::DirectionSummary* s = nullptr;
            for (const fmmr::DirectionSummary& d : fmmr_summary) if ( d.exposure == x ) s = &d;
            if ( s ) {
                for (const std::string& text : { s->fit_status, twotrait::number(s->gamma), twotrait::number(s->mr_slope),
                                                 twotrait::number(s->corrected_se), count(s->n_cs_b), count(s->n_cs_a), count(s->niter),
                                                 count(s->converged), s->flags, s->se_type, twotrait::number(s->resid_var_x),
                                                 twotrait::number(s->resid_var_y), twotrait::number(s->resid_corr) })
                    row.push_back(text);
            }
            else row.insert(row.end(), 13, na);
        }
        // effective settings
        row.push_back(any_finemap ? preset_label : na);
        row.push_back(preset_overrides.empty() ? na : preset_overrides);
        row.push_back(any_finemap ? residual_variance : na);
        row.push_back(need_susie_fits ? settings["susie"] : na);
        row.push_back(run_coloc ? settings["coloc"] : na);
        row.push_back(do_mvsusie ? settings["mvsusie"] : na);
        row.push_back(do_fmmr ? settings["fmmr"] : na);

        if ( (size_t)std::count(LOCUS_HEADER, LOCUS_HEADER + strlen(LOCUS_HEADER), '\t') + 1 != row.size() )
            error("Internal error: the locus row has %d fields", (int)row.size());
        htsFile* wl = out_locus.fp();
        hprintf(wl, "%s", LOCUS_HEADER);
        for (size_t i = 0; i < row.size(); ++i) hprintf(wl, "%s%s", i ? "\t" : "", row[i].c_str());
        hprintf(wl, "\n");
        out_locus.commit();
        notice("Locus summary written to %s", locus_path.c_str());
    }

    // ---- Status file: one row per requested method unit ---------------------
    int32_t n_failed = 0, n_skipped = 0;
    {
        htsFile* ws = out_status.fp();
        hprintf(ws, "%s", STATUS_HEADER);
        for (const UnitStatus& unit : statuses) {
            n_failed += ( unit.state == UnitState::FAILED );
            n_skipped += ( unit.state == UnitState::SKIPPED );
            std::string message = unit.message;
            for (char& c : message) if ( c == '\t' || c == '\n' || c == '\r' ) c = ' ';
            hprintf(ws, "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n",
                    STATUS_SCHEMA, QPGEN_VERSION, QPGEN_GIT, region_str.c_str(), trait1.c_str(), trait2.c_str(),
                    unit.method.c_str(), unit.unit.c_str(), unit_state_name(unit.state), unit.reason.c_str(), message.c_str(),
                    n_samples, n_vars, n_usable, count(unit.niter).c_str(), count(unit.converged).c_str(), count(unit.n_cs).c_str(),
                    fmt_num(unit.seconds, 3).c_str(), fmt_num(peak_gb, 3).c_str(), settings[unit.method].c_str());
        }
        out_status.commit();
        notice("Status of %d method unit(s) written to %s (%d failed, %d skipped)", (int32_t)statuses.size(), status_path.c_str(), n_failed, n_skipped);
    }

    notice("Analysis finished. Total variants processed: %lld", (long long)input.geno_chunk.n_variants);
    // Every file is complete at this point. Exit status 2: a method failed, or was
    // skipped under --strict.
    if ( n_failed > 0 ) {
        warning("%d method unit(s) failed (see %s); exit status 2", n_failed, status_path.c_str());
        return 2;
    }
    if ( strict && n_skipped > 0 ) {
        warning("--strict: %d method unit(s) skipped (see %s); exit status 2", n_skipped, status_path.c_str());
        return 2;
    }
    return 0;
}
