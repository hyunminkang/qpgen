#include "mvsusie_region.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <set>
#include <sstream>

namespace mvsusie {

namespace {

Pattern covariance_pattern(const std::string& name, double weight, double var1, double cov, double var2) {
    Pattern pattern{name, weight, Eigen::Matrix2d::Zero()};
    pattern.covariance << var1, cov, cov, var2;
    return pattern;
}

double prior_number(const std::string& field, const std::string& path, int line) {
    char* end = nullptr;
    errno = 0;
    const double value = std::strtod(field.c_str(), &end);
    if (end == field.c_str() || *end || errno == ERANGE || !std::isfinite(value))
        error("Invalid number '%s' in mvSuSiE prior %s, line %d", field.c_str(), path.c_str(), line);
    return value;
}

// Codes 0, 1, 2, 3 correspond to neither, trait 1, trait 2, and both.
int activity_class(const Pattern& pattern) {
    return int(pattern.covariance(0,0) > 0) + 2 * int(pattern.covariance(1,1) > 0);
}

const char* const variant_columns = "REF\tALT\tALT_AF\tMAF\tALT_AC\tAN\tn_genotyped\tn_fit"
                                    "\tmarginal_beta_trait1\tmarginal_se_trait1\tmarginal_log10p_trait1"
                                    "\tmarginal_beta_trait2\tmarginal_se_trait2\tmarginal_log10p_trait2";

void write_headers(const RegionOutputs& out, const std::vector<Pattern>& patterns, int lbf_columns) {
    hprintf(out.signals, "#trait1\ttrait2\tregion\tsignal_id\tstatus\tn_fit\tn_variants\tniter\tconverged\telbo"
                         "\tresidual_corr\tprior_variance\tcomponent_lbf\tp_null\tp_trait1_only\tp_trait2_only"
                         "\tp_shared\tlfsr_trait1\tlfsr_trait2\tsingle_trait_lbf_trait1\tsingle_trait_lbf_trait2"
                         "\tlead_variant\tlead_prob_given_active\tcandidate_set_size\tcoverage\tmin_abs_ld\tduplicate_of");
    for (const auto& p : patterns) hprintf(out.signals, "\tp_pattern.%s", p.name.c_str());
    hprintf(out.signals, "\n");
    hprintf(out.sets, "#trait1\ttrait2\tregion\tsignal_id\tvariant\tprob_given_active\tcs_size\tcoverage"
                      "\tmin_abs_ld\tbeta_trait1\tsd_trait1\tbeta_trait2\tsd_trait2\t%s\n", variant_columns);
    hprintf(out.snps, "#trait1\ttrait2\tregion\tvariant\tpip_any\tpip_trait1\tpip_trait2\tpip_both_traits"
                      "\tmean_beta_trait1\tmean_beta_trait2\tcs_ids\t%s\n", variant_columns);
    if (out.lbf) {
        hprintf(out.lbf, "#trait1\ttrait2\tregion\tvariant\tpip_any");
        for (int l = 1; l <= lbf_columns; ++l) hprintf(out.lbf, "\tlbf.L%d", l);
        hprintf(out.lbf, "\n");
    }
    hprintf(out.prior, "#name\tweight\tvar_trait1\tcov_12\tvar_trait2\n");
    for (const auto& p : patterns)
        hprintf(out.prior, "%s\t%.17g\t%.17g\t%.17g\t%.17g\n", p.name.c_str(), p.weight,
                p.covariance(0,0), p.covariance(0,1), p.covariance(1,1));
}

void write_variant_stats(htsFile* fp, const genotype_chunk& g,
                         const std::vector<slr_sumstat_t>& marginal, int j, int n) {
    const auto& counts = g.var_cnts[j];
    const auto& variant = g.v_cpra[j];
    const double af = counts.ac / static_cast<double>(counts.an);
    hprintf(fp, "\t%s\t%s\t%.12g\t%.12g\t%.12g\t%d\t%d\t%d"
                "\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\n",
            variant.ref.c_str(), variant.alts.c_str(), af, std::min(af, 1.0-af), counts.ac,
            counts.an, counts.an / 2, n, marginal[0].beta, marginal[0].se, marginal[0].log10p,
            marginal[1].beta, marginal[1].se, marginal[1].log10p);
}

} // namespace

std::vector<Pattern> read_prior(const std::string& path) {
    std::vector<Pattern> patterns;
    if (path.empty()) {
        const double weight = 1.0/7.0;
        patterns.push_back(covariance_pattern("trait1_only", weight, 1, 0, 0));
        patterns.push_back(covariance_pattern("trait2_only", weight, 0, 0, 1));
        const char* names[] = {"shared_r0", "shared_r0.25", "shared_r0.5", "shared_r0.75", "shared_r1"};
        for (int k = 0; k < 5; ++k)
            patterns.push_back(covariance_pattern(names[k], weight, 1, 0.25*k, 1));
        return patterns;
    }

    htsFile* fp = hts_open(path.c_str(), "r");
    if (!fp) error("Cannot open mvSuSiE prior %s", path.c_str());
    kstring_t buffer{0,0,nullptr};
    std::set<std::string> names;
    int line = 0, len;
    bool header_seen = false, has_slab = false;
    long double weight_sum = 0.0;
    while ((len = hts_getline(fp, '\n', &buffer)) >= 0) {
        ++line;
        if (!len) continue;
        std::string row(buffer.s, len);
        if (!row.empty() && row.back() == '\r') row.pop_back();
        if (row.empty() || row.compare(0, 2, "##") == 0) continue;
        if (!header_seen) {
            if (row.front() == '#') row.erase(0,1);
            if (row != "name\tweight\tvar_trait1\tcov_12\tvar_trait2")
                error("Expected tab-separated header name, weight, var_trait1, cov_12, var_trait2 in mvSuSiE prior %s", path.c_str());
            header_seen = true;
            continue;
        }
        std::istringstream fields(row);
        std::array<std::string,5> field;
        for (auto& f : field)
            if (!std::getline(fields, f, '\t') || f.empty())
                error("Expected five tab-separated fields in mvSuSiE prior %s, line %d", path.c_str(), line);
        if (!fields.eof() || !names.insert(field[0]).second)
            error("Extra field or duplicate pattern '%s' in mvSuSiE prior %s, line %d", field[0].c_str(), path.c_str(), line);
        const double weight = prior_number(field[1], path, line);
        const double var1 = prior_number(field[2], path, line);
        const double cov = prior_number(field[3], path, line);
        const double var2 = prior_number(field[4], path, line);
        if (weight < 0 || weight > 1) error("Expected a weight in [0,1] in mvSuSiE prior %s, line %d", path.c_str(), line);
        if (var1 < 0 || var2 < 0) error("Negative variance in mvSuSiE prior %s, line %d", path.c_str(), line);
        const double limit = std::sqrt(var1) * std::sqrt(var2);
        if (std::abs(cov) > limit && (limit == 0 || std::abs(cov)/limit > 1 + 8*std::numeric_limits<double>::epsilon()))
            error("Covariance matrix must be positive semidefinite in mvSuSiE prior %s, line %d", path.c_str(), line);
        // A text representation of a rank-one matrix may exceed the bound by a rounding ulp.
        patterns.push_back(covariance_pattern(field[0], weight, var1, std::max(-limit, std::min(limit, cov)), var2));
        has_slab |= weight > 0 && (var1 > 0 || var2 > 0);
        weight_sum += weight;
    }
    std::free(buffer.s);
    const int close_status = hts_close(fp);
    if (len < -1 || close_status != 0) error("Failed reading mvSuSiE prior %s", path.c_str());
    if (!has_slab || !std::isfinite(weight_sum) || std::abs(weight_sum - 1) > 1e-8)
        error("mvSuSiE prior %s must have weights summing to 1 and positive weight on a non-null pattern (sum %.12g)",
              path.c_str(), static_cast<double>(weight_sum));
    if (std::abs(weight_sum - 1) > 8*std::numeric_limits<double>::epsilon())
        for (auto& p : patterns) p.weight /= static_cast<double>(weight_sum);
    return patterns;
}

void RegionOutputs::open(const std::string& prefix, bool output_lbf) {
    signals = open_text_output(prefix + ".mvsusie.signals.tsv.gz");
    sets = open_text_output(prefix + ".mvsusie.cs.tsv.gz");
    snps = open_text_output(prefix + ".mvsusie.snp.tsv.gz");
    prior = open_text_output(prefix + ".mvsusie.prior.tsv.gz");
    if (output_lbf) lbf = open_text_output(prefix + ".mvsusie.lbf.tsv.gz");
}

void RegionOutputs::close(const std::string& prefix) {
    for (auto* fp : {signals, sets, snps, prior, lbf})
        if (fp && hts_close(fp) < 0) error("Failed to finish writing mvSuSiE output for %s", prefix.c_str());
}

void run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const std::vector<Pattern>& patterns, const FitOptions& options,
                double coverage, double purity, double residual_corr) {
    const int n = design.n();
    std::vector<int32_t> usable;
    for (int j = 0; j < design.p(); ++j)
        if (design.xtx()(j) > 0) usable.push_back(j);
    const int p = static_cast<int>(usable.size());
    const int L = std::min(options.L, p);
    write_headers(outputs, patterns, L);
    if (!p) {
        notice("Skipping mvSuSiE: no usable variants in %s", region.c_str());
        return;
    }
    if (n <= 1) error("mvSuSiE requires at least two complete samples");
    const Eigen::Vector2d trait_sd = y.colwise().norm() / std::sqrt(n-1.0);
    if (!trait_sd.allFinite() || trait_sd.minCoeff() <= 0)
        error("mvSuSiE requires two finite adjusted traits with nonzero variance");
    const Eigen::MatrixXd y_std = y * trait_sd.cwiseInverse().asDiagonal();
    const Eigen::MatrixXd xty_std = xty * trait_sd.cwiseInverse().asDiagonal();
    if (std::isnan(residual_corr)) residual_corr = y_std.col(0).dot(y_std.col(1))/(n-1.0);
    if (!std::isfinite(residual_corr) || 1 - std::abs(residual_corr) <= 8*std::numeric_limits<double>::epsilon())
        error("Singular mvSuSiE residual covariance (correlation %.12g); check the paired adjusted traits or residual correlation", residual_corr);
    FitOptions fit_options = options;
    fit_options.L = L;
    fit_options.residual_covariance << 1, residual_corr, residual_corr, 1;
    std::vector<Pattern> fitted_patterns;
    for (const auto& pattern : patterns)
        if (pattern.weight > 0) fitted_patterns.push_back(pattern);
    notice("Running mvSuSiE for %s and %s: %d samples, %d variants, %d prior patterns, residual correlation %.6g",
           traits[0].c_str(), traits[1].c_str(), n, p, static_cast<int>(fitted_patterns.size()), residual_corr);
    const Result fit_result = fit(design, y_std, xty_std, fitted_patterns, fit_options);
    const auto& loc = fit_result.location;
    if (!loc.converged)
        warning("mvSuSiE %s reached the iteration limit (%d); posterior summaries are from the last iterate", region.c_str(), loc.niter);

    // CS indices below refer to the compact usable list; the numerical fit
    // keeps all original genotype columns, including zero-variance columns.
    susie::SusieFit cs_location{};
    cs_location.V = loc.V;
    cs_location.lbf = loc.lbf;
    cs_location.alpha.resize(L,p);
    cs_location.pip.resize(p);
    for (int i = 0; i < p; ++i) {
        cs_location.alpha.col(i) = loc.alpha.col(usable[i]);
        cs_location.pip(i) = loc.pip(usable[i]);
    }
    std::vector<susie::CsDiagnostic> diagnostics;
    const auto sets = susie::susie_get_cs(cs_location, design, coverage, purity, usable, diagnostics);
    const std::string keys = traits[0] + "\t" + traits[1] + "\t" + region;
    Eigen::VectorXd active_mass = Eigen::VectorXd::Zero(L);
    for (int l = 0; l < L; ++l) {
        const auto& cs = diagnostics[l];
        const bool active = cs.lead_variant >= 0;
        hprintf(outputs.signals, "%s\t%d\t%s\t%d\t%d\t%d\t%d\t%.12g\t%.12g\t%.12g\t%.12g",
                keys.c_str(), l+1, cs.status, n, p, loc.niter, static_cast<int>(loc.converged),
                loc.elbo.back(), residual_corr, loc.V(l), loc.lbf(l));
        if (active) {
            std::array<double,4> mass{};
            for (int k = 0; k < static_cast<int>(fitted_patterns.size()); ++k)
                mass[activity_class(fitted_patterns[k])] += fit_result.pattern_prob(l,k);
            active_mass(l) = mass[1] + mass[2] + mass[3];
            for (double q : mass) hprintf(outputs.signals, "\t%.12g", q);
            hprintf(outputs.signals, "\t%.12g\t%.12g\t%.12g\t%.12g\t%s\t%.12g\t%d\t%.12g\t%.12g",
                    fit_result.lfsr(l,0), fit_result.lfsr(l,1), fit_result.outcome_lbf(l,0), fit_result.outcome_lbf(l,1),
                    genotypes.v_cpra[usable[cs.lead_variant]].to_string().c_str(),
                    cs_location.alpha(l,cs.lead_variant), cs.candidate_size, cs.coverage, cs.purity);
            if (cs.duplicate_of >= 0) hprintf(outputs.signals, "\t%d", cs.duplicate_of+1);
            else hprintf(outputs.signals, "\tNA");
            int k = 0;
            for (const auto& pattern : patterns)
                hprintf(outputs.signals, "\t%.12g", pattern.weight > 0 ? fit_result.pattern_prob(l,k++) : 0.0);
        } else {
            for (size_t col = 0; col < 14 + patterns.size(); ++col) hprintf(outputs.signals, "\tNA");
        }
        hprintf(outputs.signals, "\n");
    }

    std::vector<std::string> membership(design.p());
    for (const auto& cs : sets) {
        const int l = cs.effect_index;
        for (int i : cs.variables) {
            const int j = usable[i];
            if (!membership[j].empty()) membership[j] += ',';
            membership[j] += std::to_string(l+1);
            const Eigen::Vector2d scale = trait_sd / design.col_scale()(j);
            hprintf(outputs.sets, "%s\t%d\t%s\t%.12g\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g",
                    keys.c_str(), l+1, genotypes.v_cpra[j].to_string().c_str(), loc.alpha(l,j),
                    static_cast<int>(cs.variables.size()), cs.coverage, cs.purity,
                    fit_result.mean[0](l,j)*scale(0), fit_result.sd[0](l,j)*scale(0),
                    fit_result.mean[1](l,j)*scale(1), fit_result.sd[1](l,j)*scale(1));
            write_variant_stats(outputs.sets, genotypes, marginal[j], j, n);
        }
    }
    const Eigen::VectorXd pip1 = susie::reported_pip(fit_result.trait_alpha[0], loc.V);
    const Eigen::VectorXd pip2 = susie::reported_pip(fit_result.trait_alpha[1], loc.V);
    for (int j : usable) {
        const std::string variant = genotypes.v_cpra[j].to_string();
        const Eigen::VectorXd prob = active_mass.cwiseProduct(loc.alpha.col(j));
        const Eigen::Vector2d scale = trait_sd / design.col_scale()(j);
        const double both = std::max(0.0, std::min(std::min(pip1(j), pip2(j)), pip1(j) + pip2(j) - loc.pip(j)));
        hprintf(outputs.snps, "%s\t%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%s",
                keys.c_str(), variant.c_str(), loc.pip(j), pip1(j), pip2(j), both,
                prob.dot(fit_result.mean[0].col(j))*scale(0), prob.dot(fit_result.mean[1].col(j))*scale(1),
                membership[j].empty() ? "NA" : membership[j].c_str());
        write_variant_stats(outputs.snps, genotypes, marginal[j], j, n);
        if (outputs.lbf) {
            hprintf(outputs.lbf, "%s\t%s\t%.12g", keys.c_str(), variant.c_str(), loc.pip(j));
            for (int l = 0; l < L; ++l) hprintf(outputs.lbf, "\t%.12g", loc.lbf_variable(l,j));
            hprintf(outputs.lbf, "\n");
        }
    }
    notice("mvSuSiE %s: %d candidate signals, %d reported credible sets, %d iterations",
           region.c_str(), L, static_cast<int>(sets.size()), loc.niter);
}

} // namespace mvsusie
