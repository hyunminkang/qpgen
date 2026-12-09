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
#include "blas_threads.h"
#include "qpgen_utils.h"
#include "qpgen.h"
#include "pheno.h"
#include "Eigen/Dense"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>
#include <algorithm>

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

const char* const SUSIE_CS_HEADER =
    "#trait\tvariant\tpip\tcs_id\talpha\tregion\tn_region_vars\tcs_size\tcs_lbf\tvar_lbf\tmu\tmu2\taf\tn\tbeta\tse\tlog10p\n";
const char* const SUSIE_LBF_HEADER = "#trait\tvariant\tregion\tn_region_vars\taf\tpip"; // + L lbf columns
const char* const SUSIE_EFFECTS_HEADER =
    "#trait\tregion\tn\tn_region_vars\tn_usable\tsignal_id\tstatus\tcs_id\tprior_variance\teffect_lbf\tlead_variant\tlead_alpha"
    "\tcandidate_set_size\tcoverage\tmin_abs_ld\tduplicate_of\tniter\tconverged\telbo\tsigma2\tvar_y\tresidual_mode\tn_active\tn_cs\n";
const char* const COLOC_HEADER =
    "#trait1\ttrait2\tregion\tnsnps\tcs1\tcs2\tidx1\tidx2\thit1\thit2\tcs1_size\tcs2_size\tn_shared\tPP.H0\tPP.H1\tPP.H2\tPP.H3\tPP.H4"
    "\tmethod\tstatus\tn_cs1\tn_cs2\tp1\tp2\tp12\tlsum.H1\tlsum.H2\tlsum.H3\tlsum.H4\tprior_odds.H4_H3\tprior_odds.H4_H1\n";
const char* const COLOC_SNP_HEADER = "#variant\tmethod\tcs1\tcs2\tidx1\tidx2\tlbf1\tlbf2\tSNP.PP.H4\n";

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
    std::string fmmr_start = "both";
    std::string fmmr_se = "auto";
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

    LONG_PARAM_GROUP("Auxiliary options", NULL)
    LONG_INT_PARAM("jump-thres-bp", &jump_thres_bp, "Jump threshold in base pairs for the variant index (default: 1000000)")
    LONG_INT_PARAM("max-allowed-vars", &max_allowed_vars, "Maximum number of allowed variants to store at once in memory (default: 1000000)")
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
    LONG_STRING_PARAM("fmmr-start", &fmmr_start, "Start of the fit: both (default; ratio and zero, the higher ELBO is kept), ratio (exposure effects from an exposure-only pass, slope from the model's ratio update), zero (the same exposure effects, slope 0), or reference (all at zero, as the R package)")
    LONG_INT_PARAM("fmmr-max-iter", &fmmr_opt.max_iter, "Maximum number of full variational updates (default: 10000)")
    LONG_DOUBLE_PARAM("fmmr-tol", &fmmr_opt.tol, "Absolute tolerance on successive ELBO values (default: 1e-4)")
    LONG_DOUBLE_PARAM("fmmr-gamma-tol", &fmmr_opt.gamma_tol, "Also require the slope to change by at most this many posterior SDs in a sweep, with an extrapolated remaining change of at most 0.05 SD; 0 uses the ELBO rule alone, as the R package (default: 1e-3)")
    LONG_DOUBLE_PARAM("fmmr-min-exposure-z", &fmmr_opt.min_exposure_z, "Report the slope as NA (fit_status weak_exposure) when the largest |z| of the exposure is below this value; 0 disables (default: 6)")
    LONG_PARAM("fmmr-keep-disagree", &fmmr_opt.keep_disagree, "With --fmmr-start both, keep fit_status converged and report the slope when the two converged starts differ by more than sqrt(gamma_total_var) (default: fit_status starts_disagree, slope NA; the flag starts_disagree is written either way)")
    LONG_STRING_PARAM("fmmr-se", &fmmr_se, "Variance of corrected_se and the interval: auto (default; conservative when |rho| >= 0.5, else standard), standard (gamma_total_var), or conservative (gamma_total_var_conservative)")
    LONG_STRING_PARAM("fmmr-residual", &fmmr_residual, "Noise covariance of the model: total (default; unit variances and correlation rho, as the R package) or estimate (the 2x2 residual covariance is re-estimated every sweep; the conservative SE is used and --fmmr-rho is not allowed)")
    LONG_INT_PARAM("fmmr-samples", &fmmr_opt.samples, "Posterior draws for MR slope uncertainty and local genetic variance summaries (default: 1000)")
    LONG_INT_PARAM("fmmr-seed", &fmmr_opt.seed, "Non-negative seed for the posterior draws (default: 1)")
    END_LONG_PARAMS();

    pl.Add(new longParams("Available Options", longParameters));
    pl.Read(argc, argv);
    pl.Status();
    // true if the option was given on the command line, whatever its value
    // (the parser also marks the exclusive neighbours of a given option)
    auto given = [&longParameters](const char* name) {
        for(const longParamList& e : longParameters) {
            if ( e.desc && e.value && !strcmp(e.desc, name) ) return (bool)e.touched;
        }
        error("Internal error: given() called with unknown option --%s", name);
        return false;
    };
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
    if ( (run_susie || do_mvsusie) && susie_L < 1 ) {
        error("--susie-L must be >= 1 (got %d)", susie_L);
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
        if (mv_options.max_iter < 1 || !std::isfinite(susie_tol) || susie_tol <= 0)
            error("--mvsusie requires positive --mvsusie-max-iter and --susie-tol");
        if (!(susie_coverage > 0 && susie_coverage <= 1 && susie_min_abs_corr >= 0 && susie_min_abs_corr <= 1))
            error("--mvsusie requires --susie-coverage in (0,1] and --susie-min-abs-corr in [0,1]");
        if (mv_residual != "estimate" && mv_residual != "total")
            error("--mvsusie-residual must be estimate or total (got '%s')", mv_residual.c_str());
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
        std::string ignored;
        for (const char* name : {"mvsusie-residual", "mvsusie-residual-var", "mvsusie-pip-min-lbf", "mvsusie-start"})
            if (given(name)) ignored += std::string(ignored.empty() ? "--" : ", --") + name;
        if (!ignored.empty()) warning("%s given without --mvsusie and will be ignored", ignored.c_str());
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
        if (fmmr_residual == "total") fmmr_opt.residual = fmmr::Residual::total;
        else if (fmmr_residual == "estimate") fmmr_opt.residual = fmmr::Residual::estimate;
        else error("--fmmr-residual must be total or estimate (got '%s')", fmmr_residual.c_str());
        if (fmmr_opt.residual == fmmr::Residual::estimate) {
            if (given("fmmr-rho"))
                error("--fmmr-rho cannot be used with --fmmr-residual estimate: the residual correlation is estimated");
            if (fmmr_opt.se == fmmr::Se::standard)
                warning("--fmmr-se standard is ignored with --fmmr-residual estimate: the conservative variance is used");
        }
        if (fmmr_opt.keep_disagree && fmmr_opt.start != fmmr::Start::both)
            warning("--fmmr-keep-disagree has no effect without --fmmr-start both");
        if (!(std::isfinite(fmmr_opt.gamma_tol) && fmmr_opt.gamma_tol >= 0))
            error("--fmmr-gamma-tol must be a finite number >= 0 (got %g)", fmmr_opt.gamma_tol);
        if (!(std::isfinite(fmmr_opt.min_exposure_z) && fmmr_opt.min_exposure_z >= 0))
            error("--fmmr-min-exposure-z must be a finite number >= 0 (got %g)", fmmr_opt.min_exposure_z);
        fmmr_opt.output_lbf = output_lbf;
        if (fmmr_opt.Lx < 1 || fmmr_opt.Ly < 1 || fmmr_opt.max_iter < 1 || fmmr_opt.samples < 2 ||
            !(fmmr_opt.tol > 0 && std::isfinite(fmmr_opt.tol)) || fmmr_opt.seed < 0)
            error("--fmmr requires positive Lx, Ly, max-iter and tol, at least 2 variance draws and a non-negative seed");
        if (!(susie_coverage > 0 && susie_coverage <= 1 && susie_min_abs_corr >= 0 && susie_min_abs_corr <= 1))
            error("--fmmr requires credible-set coverage in (0,1] and purity in [0,1]");
        if (given("fmmr-rho")) {
            char* end;
            fmmr_rho = std::strtod(fmmr_rho_arg.c_str(), &end);
            if (end == fmmr_rho_arg.c_str() || *end || !(std::abs(fmmr_rho) < 1))
                error("--fmmr-rho must be a number strictly between -1 and 1");
        }
    }
    if (!do_fmmr) {
        std::string ignored;
        for (const char* name : {"fmmr-direction", "fmmr-rho", "fmmr-Lx", "fmmr-Ly", "fmmr-start", "fmmr-max-iter",
                                 "fmmr-tol", "fmmr-gamma-tol", "fmmr-min-exposure-z", "fmmr-keep-disagree", "fmmr-se",
                                 "fmmr-residual", "fmmr-samples", "fmmr-seed"})
            if (given(name)) ignored += std::string(ignored.empty() ? "--" : ", --") + name;
        if (!ignored.empty()) warning("%s given without --fmmr and will be ignored", ignored.c_str());
    }
    if ( given("output-lbf") && !run_susie && !do_fmmr && !do_mvsusie ) {
        warning("--output-lbf requires --susie, --mvsusie or --fmmr and will be ignored");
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
        if ( !(susie_coverage > 0 && susie_coverage <= 1) ) {
            error("--susie-coverage must be in (0, 1] (got %g)", susie_coverage);
        }
        if ( !(susie_min_abs_corr >= 0 && susie_min_abs_corr <= 1) ) {
            error("--susie-min-abs-corr must be in [0, 1] (got %g)", susie_min_abs_corr);
        }
    }
    if ( need_susie_fits && susie_residual != "estimate" && susie_residual != "total" ) {
        error("--susie-residual must be estimate or total (got '%s')", susie_residual.c_str());
    }
    if ( run_coloc ) {
        if ( coloc_abf != "fallback" && coloc_abf != "always" && coloc_abf != "never" ) {
            error("--coloc-abf must be fallback, always or never (got '%s')", coloc_abf.c_str());
        }
        if ( !(std::isfinite(coloc_abf_prior_sd) && coloc_abf_prior_sd > 0) ) {
            error("--coloc-abf-prior-sd must be a finite number > 0 (got %g)", coloc_abf_prior_sd);
        }
    }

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

    // Open all requested outputs before reading the samples or genotypes.
    const std::string cs_path = outf + susie_cs_suffix;
    const std::string lbf_path = outf + susie_lbf_suffix;
    const std::string effects_path = outf + susie_effects_suffix;
    const std::string coloc_path = outf + coloc_suffix;
    const std::string coloc_snp_path = outf + coloc_snp_suffix;
    htsFile* wf = open_text_output(outf + assoc_suffix);
    htsFile* wcs = run_susie ? open_text_output(cs_path) : nullptr;
    htsFile* wlbf = run_susie && output_lbf ? open_text_output(lbf_path) : nullptr;
    htsFile* weff = run_susie ? open_text_output(effects_path) : nullptr;
    htsFile* wco = run_coloc ? open_text_output(coloc_path) : nullptr;
    htsFile* wsnp = run_coloc ? open_text_output(coloc_snp_path) : nullptr;
    fmmr::RegionOutputs fmmr_outputs{};
    if (do_fmmr) fmmr_outputs.open(outf, output_lbf);
    mvsusie::RegionOutputs mv_outputs{};
    if (do_mvsusie) mv_outputs.open(outf, output_lbf);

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
    // the mvSuSiE start; the joint fit then takes a standardized copy.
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
        hts_close(wf);
        notice("Marginal associations written to %s%s", outf.c_str(), assoc_suffix.c_str());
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

    // Build X'X once, before any method: FinemappingMR always needs it, SuSiE
    // uses it when p <= n, and mvSuSiE (when it shares this design) picks up the
    // cached matrix.
    const bool mv_shares_design = do_mvsusie && standardize_design;
    if ( n_usable > 0 && (do_fmmr || ((need_susie_fits || (mv_shares_design && n_vars <= mvsusie::gram_max_p)) && n_vars <= n_samples)) ) {
        notice("Building X'X once for the fine-mapping methods (%d x %d, %.2f GB)", n_vars, n_vars, 8.0 * n_vars * n_vars / 1e9);
        design.XtX();
    }

    // ---- SuSiE fine-mapping of each trait (optional) ------------------------
    if ( run_susie && n_usable == 0 ) {
        // header-only outputs, so that the set of output files depends only on the options
        if ( n_vars == 0 )
            notice("Skipping SuSiE%s: no variants loaded in the region; writing header-only output", run_coloc ? " and coloc" : "");
        else
            notice("Skipping SuSiE%s: none of the %d loaded variants is usable; writing header-only output", run_coloc ? " and coloc" : "", n_vars);
        hprintf(wcs, "%s", SUSIE_CS_HEADER);
        hts_close(wcs);
        hprintf(weff, "%s", SUSIE_EFFECTS_HEADER);
        hts_close(weff);
        if ( output_lbf ) {
            hprintf(wlbf, "%s%s\n", SUSIE_LBF_HEADER, susie::lbf_header(susie_L).c_str());
            hts_close(wlbf);
        }
        if ( run_coloc ) {
            hprintf(wco, "%s", COLOC_HEADER);
            hts_close(wco);
            hprintf(wsnp, "%s", COLOC_SNP_HEADER);
            hts_close(wsnp);
        }
    }
    else if ( need_susie_fits && n_usable > 0 && susie_for_start &&
              !(n_samples > 1 && paired_y.allFinite() && paired_y.colwise().squaredNorm().minCoeff() > 0) ) {
        warning("The SuSiE fits for the mvSuSiE start are skipped: they need at least two samples and two finite traits with nonzero variance");
    }
    else if ( need_susie_fits && n_usable > 0 ) {
        susie::SusieOptions sopt;
        sopt.L = susie_L;
        sopt.max_iter = susie_max_iter;
        sopt.tol = susie_tol;
        sopt.standardize = !susie_no_standardize; // already applied by the shared design
        sopt.estimate_residual_variance = (susie_residual == "estimate");

        if ( run_susie ) {
            // credible-set output: one row per variant that belongs to a credible set
            hprintf(wcs, "%s", SUSIE_CS_HEADER);
            // per-effect output: one row per trait and single effect, with the fit summary
            hprintf(weff, "%s", SUSIE_EFFECTS_HEADER);
            // optional per-variant LBF output: one row per variant, --susie-L lbf columns
            if ( output_lbf ) hprintf(wlbf, "%s%s\n", SUSIE_LBF_HEADER, susie::lbf_header(susie_L).c_str());
        }

        notice("Running SuSiE fine-mapping for traits %s and %s over %d variants (residual variance: %s)%s",
               trait1.c_str(), trait2.c_str(), n_vars,
               sopt.estimate_residual_variance ? "estimated" : "fixed at the variance of the adjusted trait",
               run_susie ? "" : "; used only for the mvSuSiE start (--mvsusie-start), no SuSiE file is written");
        susie_res.reserve(n_traits);
        for(int32_t t = 0; t < n_traits; ++t) {
            const std::string& trait = trait_names[t];
            // trait-specific work only: the design (standardized X, X'X) is shared
            susie_res.push_back(susie::fit_susie_trait(design, paired_y.col(t), XtY_std.col(t), sopt, susie_coverage, susie_min_abs_corr));
            const susie::SusieResult& res = susie_res.back();
            notice("SuSiE trait %s: %d credible set(s), niter=%d, converged=%d, sigma2=%.6g, elbo=%.6f",
                   trait.c_str(), (int)res.cs.size(), res.fit.niter, (int)res.fit.converged, res.fit.sigma2,
                   res.fit.elbo.empty() ? std::numeric_limits<double>::quiet_NaN() : res.fit.elbo.back());
            if ( !res.fit.converged )
                warning("SuSiE did not converge for trait %s within %d iterations; consider increasing --susie-max-iter", trait.c_str(), susie_max_iter);
            if ( !run_susie ) continue; // fits only, for the mvSuSiE start

            // one row per variant in each credible set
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
                    hprintf(wcs, "%s\t%s\t%.6g\t%d\t%.6g\t%s\t%d\t%d\t%.6g\t%.6g\t%.6g\t%.6g\t%.6g\t%d\t%.6g\t%.6g\t%.6g\n",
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
                        ss.log10p);                 // marginal LOG10P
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
        if ( run_susie ) {
            hts_close(wcs);
            hts_close(weff);
            if ( wlbf ) hts_close(wlbf);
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
    if ( run_coloc && (int32_t)susie_res.size() == n_traits ) {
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

        hprintf(wco, "%s", COLOC_HEADER);
        hprintf(wsnp, "%s", COLOC_SNP_HEADER);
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
        }
        else {
            notice("coloc: %d row(s) written (%d susie, %d mixed, %d abf); %d with PP.H4 > 0.8", n_rows,
                   n_cs1 * n_cs2, do_mixed ? n_cs1 + n_cs2 : 0, (int)do_abf, n_h4);
        }
        hts_close(wco);
        hts_close(wsnp);
        notice("coloc results written to %s and %s", coloc_path.c_str(), coloc_snp_path.c_str());
    }


    // ---- mvSuSiE: one joint fit of the paired traits (optional) -------------
    if (do_mvsusie) {
        // The SuSiE coefficients are per unit of the SuSiE design's columns; their
        // SDs convert them to the standardized genotypes of the joint fit.
        mvsusie::SusieFits mv_susie;
        if ( (int32_t)susie_res.size() == n_traits && n_samples > 1 ) {
            mv_susie.fits = &susie_res;
            mv_susie.col_sd = (design.xtx() / (n_samples - 1.0)).sqrt().matrix();
        }
        auto run_joint = [&](susie::SusieDesign& joint_design, const Eigen::MatrixXd& joint_xty) {
            mvsusie::run_region(joint_design, paired_y, joint_xty, input.geno_chunk, rect_results,
                                trait_names, region_str, mv_outputs, mv_prior, mv_options, mv_region, mv_susie);
        };
        if (standardize_design) {
            run_joint(design, XtY_std);
        } else {
            // Independent SuSiE requested original genotype units in this same invocation.
            susie::SusieDesign joint_design(Eigen::MatrixXd(design.X()), true);
            run_joint(joint_design, joint_design.crossprod(paired_y));
        }
        mv_outputs.close(outf);
    }

    // ---- FinemappingMR in one or both directions (optional) -----------------
    if (do_fmmr) {
        fmmr::run_region(design, paired_y, XtY_std, input.geno_chunk,
                         rect_results, trait_names, region_str, fmmr_outputs, fmmr_opt, fmmr_direction,
                         fmmr_rho, susie_coverage, susie_min_abs_corr);
        fmmr_outputs.close(outf);
    }

    notice("Analysis finished. Total variants processed: %lld", (long long)input.geno_chunk.n_variants);
    return 0;
}
