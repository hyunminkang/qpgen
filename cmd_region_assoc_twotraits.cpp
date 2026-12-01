// [Experimental] region-assoc-twotraits
//
// Two-trait companion of region-assoc. Both traits come from the same phenotype
// file and are analyzed on the same samples (complete cases), so the genotype
// design, X'X and the marginal statistics are computed once and shared.
//
//   default   : marginal association of both traits (same output as region-assoc)
//   --susie   : SuSiE fine-mapping of each trait (standard SuSiE only)
//   --coloc   : coloc.susie colocalization on top of the two SuSiE fits
//               (requires --susie)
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
//   --fmmr    : single-locus FinemappingMR, trait 1 exposure, trait 2 outcome,
//               using individual-data scores and the sample-overlap likelihood.

#include "qgenlib/params.h"
#include "qgenlib/tsv_reader.h"
#include "qgenlib/qgen_utils.h"
#include "qgenlib/phred_helper.h"
#include "qgenlib/hts_utils.h"
#include "assoc_utils.h"
#include "susie_utils.h"
#include "fmmr.h"
#include "blas_threads.h"
#include "qpgen_utils.h"
#include "qpgen.h"
#include "pheno.h"
#include "Eigen/Dense"
#include <cmath>
#include <cstdlib>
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

    double labf[5];
    labf[0] = 0.0;
    labf[1] = std::log(p1) + ls1;
    labf[2] = std::log(p2) + ls2;
    labf[3] = std::log(p1) + std::log(p2) + coloc_logdiff(ls1 + ls2, ls12);
    labf[4] = std::log(p12) + ls12;
    const double denom = coloc_logsum(std::vector<double>(labf, labf + 5));

    ColocPairResult res;
    for(int32_t h = 0; h < 5; ++h) res.pp[h] = std::exp(labf[h] - denom);
    res.snp_pp_h4.resize(m);
    for(size_t i = 0; i < m; ++i) res.snp_pp_h4[i] = std::exp(lsum[i] - ls12);
    res.hit1 = (int32_t)(std::max_element(l1.begin(), l1.end()) - l1.begin());
    res.hit2 = (int32_t)(std::max_element(l2.begin(), l2.end()) - l2.begin());
    return res;
}

struct FmmrOutputs {
    htsFile* summary;
    htsFile* snps;
    htsFile* sets;
};

void run_fmmr(susie::SusieDesign& design, const Eigen::MatrixXd& y,
             const Eigen::MatrixXd& xty, const std::vector<cpra_t>& variants,
             const std::string& exposure, const std::string& outcome,
             const std::string& region, const FmmrOutputs& outputs,
             const fmmr::Options& opt, double supplied_rho, double coverage, double purity) {
    std::vector<int32_t> usable;
    for (int j = 0; j < design.p(); ++j)
        if (design.xtx()(j) > 0) usable.push_back(j);
    const int p = usable.size(), n = design.n();
    double rho = supplied_rho;
    Eigen::MatrixXd z(p, 2);
    fmmr::Result fit{};
    if (p > 0) {
        const Eigen::Vector2d norms = y.colwise().norm();
        if (!norms.allFinite() || norms.minCoeff() <= 0)
            error("FinemappingMR requires two finite, variable adjusted phenotypes");
        if (std::isnan(rho)) rho = y.col(0).dot(y.col(1)) / norms(0) / norms(1);
        if (!std::isfinite(rho) || 1.0 - std::abs(rho) <= 8 * std::numeric_limits<double>::epsilon())
            error("FinemappingMR overlap covariance is singular (rho=%.12g); check the adjusted traits", rho);

        const Eigen::MatrixXd& gram = design.XtX();
        Eigen::MatrixXd ld(p, p);
        Eigen::VectorXd inv_norm(p);
        for (int j = 0; j < p; ++j) {
            const int v = usable[j];
            inv_norm(j) = 1.0 / std::sqrt(gram(v, v));
            z.row(j) = std::sqrt(n) * inv_norm(j) * xty.row(v).array() / norms.transpose().array();
            ld(j, j) = 1;
            for (int i = 0; i < j; ++i)
                ld(i,j) = ld(j,i) = gram(usable[i], v) * inv_norm(i) * inv_norm(j);
        }
        notice("FinemappingMR %s -> %s: n=%d, %d usable variants, rho=%.6g", exposure.c_str(),
               outcome.c_str(), n, p, rho);
        fit = fmmr::fit(z.col(0), z.col(1), ld, n, rho, opt);
        if (!fit.converged) warning("FinemappingMR reached --fmmr-max-iter before ELBO convergence");
    } else {
        notice("Skipping FinemappingMR: no usable variants; writing header-only outputs");
    }

    htsFile* summary = outputs.summary;
    htsFile* snps = outputs.snps;
    htsFile* sets = outputs.sets;
    hprintf(summary, "#exposure\toutcome\tregion\tn\tnsnps\trho\tgamma\tgamma_var\tgamma_total_var\tgamma_total_var_conservative\tniter\tconverged\telbo_shifted\tn_active_b\tn_active_a\n");
    hprintf(snps, "#variant\tz_x\tz_y\tpip_b\tpip_a\tmean_b\tmean_a\n");
    hprintf(sets, "#component\teffect\tvariant\talpha\tcs_size\tcoverage\tpurity\n");
    if (p > 0) {
        const auto& b = fit.exposure;
        const auto& a = fit.direct;
        const int active_b = (b.V.array() > 1e-9).count();
        const int active_a = (a.V.array() > 1e-9).count();
        if (!active_b) warning("FinemappingMR found no active exposure component; gamma is prior-dominated");
        hprintf(summary, "%s\t%s\t%s\t%d\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%d\t%d\t%.12g\t%d\t%d\n",
                exposure.c_str(), outcome.c_str(), region.c_str(), n, p, rho, fit.gamma, fit.gamma_var,
                fit.total_var, fit.conservative_var, fit.iterations, int(fit.converged), fit.elbo, active_b, active_a);
        const Eigen::VectorXd mean_b = b.alpha.cwiseProduct(b.mu).colwise().sum();
        const Eigen::VectorXd mean_a = a.alpha.cwiseProduct(a.mu).colwise().sum();
        for (int j = 0; j < p; ++j)
            hprintf(snps, "%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\n",
                    variants[usable[j]].to_string().c_str(), z(j,0), z(j,1), b.pip(j), a.pip(j), mean_b(j), mean_a(j));
        for (const auto* posterior : {&b, &a}) {
            for (const auto& cs : susie::susie_get_cs(*posterior, design, coverage, purity, usable)) {
                for (const int j : cs.variables)
                    hprintf(sets, "%s\t%d\t%s\t%.12g\t%d\t%.12g\t%.12g\n", posterior == &b ? "b" : "a",
                            cs.effect_index + 1, variants[usable[j]].to_string().c_str(),
                            posterior->alpha(cs.effect_index,j), int(cs.variables.size()), cs.coverage, cs.purity);
            }
        }
    }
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
    int32_t susie_max_iter = 100;
    double susie_coverage = 0.95;
    double susie_min_abs_corr = 0.5;
    double susie_tol = 1e-3;
    bool susie_no_standardize = false;
    bool output_lbf = false; // also write per-variant log Bayes factors

    bool do_fmmr = false;
    fmmr::Options fmmr_opt;
    std::string fmmr_rho_arg;
    double fmmr_rho = std::numeric_limits<double>::quiet_NaN();

    // coloc.susie options
    bool run_coloc = false;
    double coloc_p1 = 1e-4;   // prior P(variant causal for trait 1 only)
    double coloc_p2 = 1e-4;   // prior P(variant causal for trait 2 only)
    double coloc_p12 = 5e-6;  // prior P(variant causal for both traits)

    // suffix for the output files
    std::string assoc_suffix = ".assoc.tsv.gz";
    std::string susie_cs_suffix = ".susie.cs.tsv.gz";
    std::string susie_lbf_suffix = ".susie.lbf.tsv.gz";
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
    LONG_STRING_PARAM("coloc-suffix", &coloc_suffix, "Suffix for the coloc summary output file, one row per pair of credible sets (default: '.coloc.tsv.gz')")
    LONG_STRING_PARAM("coloc-snp-suffix", &coloc_snp_suffix, "Suffix for the per-variant coloc output file (SNP.PP.H4 of every pair of credible sets) (default: '.coloc.snp.tsv.gz')")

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
    LONG_INT_PARAM("susie-L", &susie_L, "Maximum number of causal single effects (default: 10)")
    LONG_INT_PARAM("susie-max-iter", &susie_max_iter, "Maximum number of IBSS iterations (default: 100)")
    LONG_DOUBLE_PARAM("susie-coverage", &susie_coverage, "Target coverage of credible sets (default: 0.95)")
    LONG_DOUBLE_PARAM("susie-min-abs-corr", &susie_min_abs_corr, "Minimum absolute correlation (purity) required to report a credible set (default: 0.5)")
    LONG_DOUBLE_PARAM("susie-tol", &susie_tol, "Convergence tolerance for the SuSiE objective (default: 1e-3)")
    LONG_PARAM("susie-no-standardize", &susie_no_standardize, "Do not standardize genotype columns to unit variance before SuSiE")
    LONG_PARAM("output-lbf", &output_lbf, "Also write per-variant log Bayes factors (one column per single effect) when running SuSiE")

    LONG_PARAM_GROUP("Colocalization options", NULL)
    LONG_PARAM("coloc", &run_coloc, "Run coloc.susie colocalization of the two traits for every pair of SuSiE credible sets (requires --susie)")
    LONG_DOUBLE_PARAM("coloc-p1", &coloc_p1, "Prior probability that a variant is causal for trait 1 only (default: 1e-4)")
    LONG_DOUBLE_PARAM("coloc-p2", &coloc_p2, "Prior probability that a variant is causal for trait 2 only (default: 1e-4)")
    LONG_DOUBLE_PARAM("coloc-p12", &coloc_p12, "Prior probability that a variant is causal for both traits (default: 5e-6)")

    LONG_PARAM_GROUP("Single-locus FinemappingMR options", NULL)
    LONG_PARAM("fmmr", &do_fmmr, "Fit the sample-overlap MR model with trait1 as exposure and trait2 as outcome")
    LONG_STRING_PARAM("fmmr-rho", &fmmr_rho_arg, "Overlap correlation (default: Pearson correlation of the two adjusted traits on complete cases)")
    LONG_INT_PARAM("fmmr-Lx", &fmmr_opt.Lx, "Maximum exposure effects (default: 10)")
    LONG_INT_PARAM("fmmr-Ly", &fmmr_opt.Ly, "Maximum direct outcome effects (default: 10)")
    LONG_INT_PARAM("fmmr-max-iter", &fmmr_opt.max_iter, "Maximum number of full variational updates (default: 1000)")
    LONG_DOUBLE_PARAM("fmmr-tol", &fmmr_opt.tol, "Absolute tolerance on successive ELBO values (default: 1e-4)")
    LONG_INT_PARAM("fmmr-samples", &fmmr_opt.samples, "Monte Carlo draws for the one-step variance correction (default: 1000)")
    LONG_INT_PARAM("fmmr-seed", &fmmr_opt.seed, "Non-negative seed for the variance draws (default: 1)")
    END_LONG_PARAMS();

    pl.Add(new longParams("Available Options", longParameters));
    pl.Read(argc, argv);
    pl.Status();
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
    if ( run_susie && susie_L < 1 ) {
        error("--susie-L must be >= 1 (got %d)", susie_L);
    }
    if (do_fmmr) {
        if (fmmr_opt.Lx < 1 || fmmr_opt.Ly < 1 || fmmr_opt.max_iter < 1 || fmmr_opt.samples < 2 ||
            !(fmmr_opt.tol > 0 && std::isfinite(fmmr_opt.tol)) || fmmr_opt.seed < 0)
            error("--fmmr requires positive Lx, Ly, max-iter and tol, at least 2 variance draws and a non-negative seed");
        if (!(susie_coverage > 0 && susie_coverage <= 1 && susie_min_abs_corr >= 0 && susie_min_abs_corr <= 1))
            error("--fmmr requires credible-set coverage in (0,1] and purity in [0,1]");
        if (!fmmr_rho_arg.empty()) {
            char* end;
            fmmr_rho = std::strtod(fmmr_rho_arg.c_str(), &end);
            if (end == fmmr_rho_arg.c_str() || *end || !(std::abs(fmmr_rho) < 1))
                error("--fmmr-rho must be a number strictly between -1 and 1");
        }
    }
    if ( output_lbf && !run_susie ) {
        warning("--output-lbf is ignored without --susie");
    }
    if ( run_coloc && !run_susie ) {
        error("--coloc requires --susie (coloc.susie runs on top of the SuSiE fits)");
    }
    if ( run_coloc ) {
        if ( !(coloc_p1 > 0 && coloc_p1 < 1) || !(coloc_p2 > 0 && coloc_p2 < 1) || !(coloc_p12 > 0 && coloc_p12 < 1) ) {
            error("--coloc-p1, --coloc-p2 and --coloc-p12 must be in (0, 1) (got %g, %g, %g)", coloc_p1, coloc_p2, coloc_p12);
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
    const std::string coloc_path = outf + coloc_suffix;
    const std::string coloc_snp_path = outf + coloc_snp_suffix;
    htsFile* wf = open_text_output(outf + assoc_suffix);
    htsFile* wcs = run_susie ? open_text_output(cs_path) : nullptr;
    htsFile* wlbf = run_susie && output_lbf ? open_text_output(lbf_path) : nullptr;
    htsFile* wco = run_coloc ? open_text_output(coloc_path) : nullptr;
    htsFile* wsnp = run_coloc ? open_text_output(coloc_snp_path) : nullptr;
    FmmrOutputs fmmr_outputs{};
    if (do_fmmr) {
        fmmr_outputs.summary = open_text_output(outf + ".fmmr.tsv.gz");
        fmmr_outputs.snps = open_text_output(outf + ".fmmr.snp.tsv.gz");
        fmmr_outputs.sets = open_text_output(outf + ".fmmr.cs.tsv.gz");
    }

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
    susie::SusieDesign design(std::move(input.geno_chunk.geno_mat), !susie_no_standardize);
    const Eigen::MatrixXd XtY_std = design.crossprod(Y);           // p x 2, design scale
    const Eigen::VectorXd& col_scale = design.col_scale();
    const Eigen::VectorXd x_sq_norms = (col_scale.array().square() * design.xtx()).matrix();
    const Eigen::MatrixXd XtY = col_scale.asDiagonal() * XtY_std;  // p x 2, per allele
    const Eigen::RowVectorXd y_sq_norms = Y.colwise().squaredNorm();

    // After --rint-after-adj or LOCO, the phenotype is not orthogonal to the covariates: the
    // Wald test uses its residual sum of squares on [1, C], while SuSiE uses its y'y.
    Eigen::RowVectorXd y_rss;
    const bool use_y_rss = input.pheno_cov_rss(Y, y_rss);
    if ( use_y_rss ) {
        double max_share = 0;
        for(Eigen::Index k = 0; k < Y.cols(); ++k) {
            if ( y_sq_norms(k) > 0 ) max_share = std::max(max_share, 1.0 - y_rss(k) / y_sq_norms(k));
        }
        notice("The covariates explain at most %.3g%% of the transformed phenotypes' y'y (the Wald test uses the residual sum of squares; SuSiE uses y'y)",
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

    // ---- SuSiE fine-mapping of each trait (optional) ------------------------
    const int32_t n_vars = input.geno_chunk.n_variants;
    std::vector<susie::SusieResult> susie_res; // [trait1, trait2]
    char region_buf[256];
    snprintf(region_buf, sizeof(region_buf), "%s_%d_%d", region_cbe.chrom.c_str(), region_cbe.beg1, region_cbe.end0);
    const std::string region_str(region_buf);

    if (do_fmmr) {
        // LOCO subtraction and post-adjustment RINT can reintroduce a covariate
        // component. Use the same projection in the trait norms and rho as in G.
        // X'Y already equals X'M_C Y because the genotype columns are residuals.
        Eigen::MatrixXd projected_y;
        if (input.pheno_transformed_after_cov && input.cov_resid) {
            projected_y = Y;
            input.cov_resid->residualize(projected_y);
        }
        run_fmmr(design, projected_y.size() ? projected_y : Y, XtY_std, input.geno_chunk.v_cpra, trait1, trait2,
                region_str, fmmr_outputs, fmmr_opt, fmmr_rho, susie_coverage, susie_min_abs_corr);
        for (auto* fp : {fmmr_outputs.summary, fmmr_outputs.snps, fmmr_outputs.sets})
            if (hts_close(fp) < 0) error("Failed to finish writing FinemappingMR output for %s", outf.c_str());
    }

    if ( run_susie && n_vars == 0 ) {
        // header-only outputs, so that the set of output files depends only on the options
        notice("Skipping SuSiE%s: no variants loaded in the region; writing header-only output", run_coloc ? " and coloc" : "");
        hprintf(wcs, "#trait\tvariant\tpip\tcs_id\talpha\tregion\tn_region_vars\tcs_size\tcs_lbf\tvar_lbf\tmu\tmu2\taf\tn\tbeta\tse\tlog10p\n");
        hts_close(wcs);
        if ( output_lbf ) {
            hprintf(wlbf, "#trait\tvariant\tregion\tn_region_vars\taf\tpip\tlbf.L1\n");
            hts_close(wlbf);
        }
        if ( run_coloc ) {
            hprintf(wco, "#trait1\ttrait2\tregion\tnsnps\tcs1\tcs2\tidx1\tidx2\thit1\thit2\tcs1_size\tcs2_size\tn_shared\tPP.H0\tPP.H1\tPP.H2\tPP.H3\tPP.H4\n");
            hts_close(wco);
            hprintf(wsnp, "#variant\tlbf1.max\tlbf2.max\n");
            hts_close(wsnp);
        }
    }
    else if ( run_susie ) {
        susie::SusieOptions sopt;
        sopt.L = susie_L;
        sopt.max_iter = susie_max_iter;
        sopt.tol = susie_tol;
        sopt.standardize = !susie_no_standardize; // already applied by the shared design

        // credible-set output: one row per variant that belongs to a credible set
        hprintf(wcs, "#trait\tvariant\tpip\tcs_id\talpha\tregion\tn_region_vars\tcs_size\tcs_lbf\tvar_lbf\tmu\tmu2\taf\tn\tbeta\tse\tlog10p\n");

        // optional per-variant LBF output: one row per variant, one column per single effect
        const int32_t L_eff = std::max(1, std::min(susie_L, n_vars));
        if ( output_lbf ) {
            hprintf(wlbf, "#trait\tvariant\tregion\tn_region_vars\taf\tpip");
            for(int32_t l = 0; l < L_eff; ++l) hprintf(wlbf, "\tlbf.L%d", l + 1);
            hprintf(wlbf, "\n");
        }

        notice("Running SuSiE fine-mapping for traits %s and %s over %d variants", trait1.c_str(), trait2.c_str(), n_vars);
        susie_res.reserve(n_traits);
        for(int32_t t = 0; t < n_traits; ++t) {
            const std::string& trait = trait_names[t];
            // trait-specific work only: the design (standardized X, X'X) is shared
            susie_res.push_back(susie::fit_susie_trait(design, Y.col(t), XtY_std.col(t), sopt, susie_coverage, susie_min_abs_corr));
            const susie::SusieResult& res = susie_res.back();
            notice("SuSiE trait %s: %d credible set(s), niter=%d, converged=%d, sigma2=%.4g",
                   trait.c_str(), (int)res.cs.size(), res.fit.niter, (int)res.fit.converged, res.fit.sigma2);
            if ( !res.fit.converged )
                warning("SuSiE did not converge for trait %s within %d iterations; consider increasing --susie-max-iter", trait.c_str(), susie_max_iter);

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

            // per-variant LBF for every variant (optional)
            if ( output_lbf ) {
                const int32_t Lrows = (int32_t)res.fit.lbf_variable.rows();
                for(int32_t j = 0; j < n_vars; ++j) {
                    const cpra_t& cpra = input.geno_chunk.v_cpra[j];
                    const var_cnt_t& vcnt = input.geno_chunk.var_cnts[j];
                    const double af = (double)vcnt.ac / (double)vcnt.an;
                    hprintf(wlbf, "%s\t%s\t%s\t%d\t%.6g\t%.6g", trait.c_str(), cpra.to_string().c_str(), region_str.c_str(), n_vars, af, res.fit.pip(j));
                    for(int32_t l = 0; l < L_eff; ++l) {
                        hprintf(wlbf, "\t%.6g", (l < Lrows) ? res.fit.lbf_variable(l, j) : 0.0);
                    }
                    hprintf(wlbf, "\n");
                }
            }
        }
        hts_close(wcs);
        if ( wlbf ) hts_close(wlbf);
        notice("SuSiE credible sets written to %s", cs_path.c_str());
        if ( output_lbf ) notice("SuSiE per-variant LBF written to %s", lbf_path.c_str());
    }

    // ---- coloc.susie (optional) ---------------------------------------------
    // For every pair (credible set a of trait 1, credible set b of trait 2), the
    // per-variant log Bayes factors of the two single effects defining the sets
    // are combined as in coloc::coloc.bf_bf. Both traits are fine-mapped on the
    // same variants, so coloc's variant-overlap trimming (overlap.min) never
    // applies. Variants unusable in the design (monomorphic or non-finite) carry
    // no information and are excluded; nsnps counts the variants used.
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
            notice("coloc.susie: %d of %d variants are unusable (zero variance or non-finite) and excluded", n_vars - nsnps, n_vars);
        if ( !r1.fit.converged || !r2.fit.converged )
            warning("coloc.susie is run on a SuSiE fit that did not converge; interpret the posterior probabilities with caution");

        // rows of lbf_variable restricted to the usable variants
        auto lbf_row = [&usable](const susie::SusieFit& fit, int32_t l) {
            std::vector<double> v(usable.size());
            for(size_t i = 0; i < usable.size(); ++i) v[i] = fit.lbf_variable(l, usable[i]);
            return v;
        };

        hprintf(wco, "#trait1\ttrait2\tregion\tnsnps\tcs1\tcs2\tidx1\tidx2\thit1\thit2\tcs1_size\tcs2_size\tn_shared\tPP.H0\tPP.H1\tPP.H2\tPP.H3\tPP.H4\n");

        const int32_t n_cs1 = (int32_t)r1.cs.size();
        const int32_t n_cs2 = (int32_t)r2.cs.size();
        std::vector<std::vector<double> > snp_pp; // per pair, per usable variant
        std::vector<std::string> pair_labels;

        if ( n_cs1 == 0 || n_cs2 == 0 || nsnps == 0 ) {
            notice("coloc.susie: no pair of credible sets to test (%s: %d, %s: %d credible sets; %d usable variants); writing header-only output",
                   trait1.c_str(), n_cs1, trait2.c_str(), n_cs2, nsnps);
        }
        else {
            // as in coloc.susie, the priors are used as given (coloc.abf's nsnps-based
            // adjust_prior is not applied on this path)
            const double p1 = coloc_p1, p2 = coloc_p2, p12 = coloc_p12;
            if ( (double)nsnps * std::max(p1, std::max(p2, p12)) >= 1.0 )
                warning("coloc priors are large for %d variants (nsnps * p >= 1); consider smaller --coloc-p1/--coloc-p2/--coloc-p12", nsnps);
            notice("Running coloc.susie for %d x %d pairs of credible sets over %d variants (p1=%.3g, p2=%.3g, p12=%.3g)",
                   n_cs1, n_cs2, nsnps, p1, p2, p12);
            int32_t n_coloc = 0;
            // Pairs are listed with the trait-1 set varying fastest (as expand.grid in
            // coloc.bf_bf), over credible sets in cs_id order (ascending single-effect
            // index). susieR orders credible sets by purity, so match rows to R's
            // coloc.susie output on idx1/idx2, not on row position.
            for(int32_t b = 0; b < n_cs2; ++b) {
                const susie::CredibleSet& cs2 = r2.cs[b];
                const std::vector<double> l2 = lbf_row(r2.fit, cs2.effect_index);
                for(int32_t a = 0; a < n_cs1; ++a) {
                    const susie::CredibleSet& cs1 = r1.cs[a];
                    const std::vector<double> l1 = lbf_row(r1.fit, cs1.effect_index);
                    ColocPairResult cr = coloc_bf_pair(l1, l2, p1, p2, p12);

                    // number of variants shared by the two credible sets (descriptive only)
                    int32_t n_shared = 0;
                    for(int32_t v1 : cs1.variables) {
                        if ( std::find(cs2.variables.begin(), cs2.variables.end(), v1) != cs2.variables.end() ) ++n_shared;
                    }

                    hprintf(wco, "%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%.6g\t%.6g\t%.6g\t%.6g\t%.6g\n",
                        trait1.c_str(), trait2.c_str(), region_str.c_str(), nsnps,
                        a + 1, b + 1,                                  // cs_id in the SuSiE credible-set output
                        cs1.effect_index + 1, cs2.effect_index + 1,    // 1-based single-effect index (susieR's cs_index)
                        input.geno_chunk.v_cpra[usable[cr.hit1]].to_string().c_str(),
                        input.geno_chunk.v_cpra[usable[cr.hit2]].to_string().c_str(),
                        (int32_t)cs1.variables.size(), (int32_t)cs2.variables.size(), n_shared,
                        cr.pp[0], cr.pp[1], cr.pp[2], cr.pp[3], cr.pp[4]);
                    if ( cr.pp[4] > 0.8 ) ++n_coloc;

                    char label[64];
                    snprintf(label, sizeof(label), "cs%d_cs%d", a + 1, b + 1);
                    pair_labels.push_back(label);
                    snp_pp.push_back(std::move(cr.snp_pp_h4));
                }
            }
            notice("coloc.susie: %d of %d pairs of credible sets have PP.H4 > 0.8", n_coloc, n_cs1 * n_cs2);
        }
        hts_close(wco);

        // per-variant output: P(variant is the shared causal variant | H4) of every pair
        hprintf(wsnp, "#variant\tlbf1.max\tlbf2.max");
        for(const std::string& label : pair_labels) hprintf(wsnp, "\tSNP.PP.H4.%s", label.c_str());
        hprintf(wsnp, "\n");
        if ( !pair_labels.empty() ) {
            for(int32_t i = 0; i < nsnps; ++i) {
                const int32_t j = usable[i];
                // largest lbf of the variant over the credible-set effects of each trait
                double m1 = -std::numeric_limits<double>::infinity(), m2 = m1;
                for(const susie::CredibleSet& cs : r1.cs) m1 = std::max(m1, r1.fit.lbf_variable(cs.effect_index, j));
                for(const susie::CredibleSet& cs : r2.cs) m2 = std::max(m2, r2.fit.lbf_variable(cs.effect_index, j));
                hprintf(wsnp, "%s\t%.6g\t%.6g", input.geno_chunk.v_cpra[j].to_string().c_str(), m1, m2);
                for(size_t q = 0; q < snp_pp.size(); ++q) hprintf(wsnp, "\t%.6g", snp_pp[q][i]);
                hprintf(wsnp, "\n");
            }
        }
        hts_close(wsnp);
        notice("coloc.susie results written to %s and %s", coloc_path.c_str(), coloc_snp_path.c_str());
    }

    notice("Analysis finished. Total variants processed: %lld", (long long)input.geno_chunk.n_variants);
    return 0;
}
