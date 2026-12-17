#include "mvsusie_region.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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

void write_headers(const RegionOutputs& out, const std::vector<Pattern>& patterns, int lbf_columns) {
    hprintf(out.signals, "#trait1\ttrait2\tregion\tsignal_id\tstatus\tn_fit\tn_variants\tniter\tconverged\telbo"
                         "\tstart\tstart_status\telbo_default_start\telbo_susie_start\telbo_diff_starts"
                         "\tn_susie_cs_trait1\tn_susie_cs_trait2"
                         "\tresidual_mode\tresidual_var_trait1\tresidual_var_trait2\tresidual_corr\tprior_variance"
                         "\tcomponent_lbf\tin_pip\tp_null\tp_trait1_only\tp_trait2_only"
                         "\tp_shared\tlfsr_trait1\tlfsr_trait2\tlbf_trait1\tlbf_trait2"
                         "\tlead_variant\tlead_prob_given_active\tcandidate_set_size\tcoverage\tmin_abs_ld\tduplicate_of"
                         "\tsusie_cs_trait1\tsusie_cs_trait2\tsusie_cs_disjoint");
    for (const auto& p : patterns) hprintf(out.signals, "\tp_pattern.%s", p.name.c_str());
    hprintf(out.signals, "\n");
    const std::string variant_columns = twotrait::variant_block_header("trait1", "trait2");
    hprintf(out.sets, "#trait1\ttrait2\tregion\tsignal_id\tvariant\tprob_given_active\tcs_size\tcoverage"
                      "\tmin_abs_ld\tbeta_trait1\tsd_trait1\tbeta_trait2\tsd_trait2\tclfsr_trait1\tclfsr_trait2%s\n",
            variant_columns.c_str());
    hprintf(out.snps, "#trait1\ttrait2\tregion\tvariant\tpip_any\tpip_trait1\tpip_trait2\tpip_both_traits"
                      "\tpip_any_all\tlfsr_trait1\tlfsr_trait2\tmean_beta_trait1\tmean_beta_trait2\tcs_ids%s\n",
            variant_columns.c_str());
    // always the requested number of lbf columns, whatever the region
    if (out.lbf)
        hprintf(out.lbf, "#trait1\ttrait2\tregion\tvariant\tpip_any%s\n", twotrait::lbf_header(lbf_columns).c_str());
    // long format: one row per fitted signal and prior pattern
    hprintf(out.patterns, "#trait1\ttrait2\tregion\tsignal_id\tstatus\tprior_variance\tcomponent_lbf"
                          "\tpattern\tprior_weight\tpattern_lbf\tp_pattern\n");
    hprintf(out.prior, "#name\tweight\tvar_trait1\tcov_12\tvar_trait2\n");
    for (const auto& p : patterns)
        hprintf(out.prior, "%s\t%.17g\t%.17g\t%.17g\t%.17g\n", p.name.c_str(), p.weight,
                p.covariance(0,0), p.covariance(0,1), p.covariance(1,1));
}

bool share_variant(const std::vector<int32_t>& a, const std::vector<int32_t>& b) { // both sorted
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] == b[j]) return true;
        if (a[i] < b[j]) ++i; else ++j;
    }
    return false;
}

// Credible sets of the independent SuSiE fits, in the units of the joint fit
// (standardized genotypes and traits), and the start built from them.
struct SusieSet {
    int cs_id;                      // 1-based, as in the SuSiE credible-set output
    int32_t lead;                   // design column with the largest alpha
    std::vector<int32_t> variables; // design columns, sorted
    Eigen::VectorXd b;              // posterior mean coefficients, all variants
    double V, lbf;                  // second moment of the effect; log BF of the single effect
};
struct SusieStart {
    std::vector<SusieSet> sets[2];
    std::vector<Eigen::MatrixXd> b;
    std::vector<double> V;
    int n_dropped = 0;
};

// Merge rule (the same in tests/testlib/mvsusie_ref.R, mvs_susie_start): trait-1
// sets in descending lbf, each taking the unmerged trait-2 set that shares a
// variant with it and has the largest lbf. A merged slot has both coefficient
// columns, the larger V and the summed lbf. Slots are kept in descending lbf,
// at most L. Without merging, a shared signal starts as two single-trait
// signals at one variant and stays there.
bool build_susie_start(const SusieFits& in, const susie::SusieDesign& design, const Eigen::Vector2d& trait_sd,
                       int L, SusieStart& out) {
    const int p = design.p();
    if (!in.fits || in.fits->size() != 2 || in.col_sd.size() != p) return false;
    for (int t = 0; t < 2; ++t) {
        const susie::SusieResult& res = (*in.fits)[t];
        const susie::SusieFit& f = res.fit;
        if (f.alpha.cols() != p || f.mu.cols() != p || f.mu2.cols() != p) return false;
        for (size_t c = 0; c < res.cs.size(); ++c) {
            const int l = res.cs[c].effect_index;
            if (l < 0 || l >= f.alpha.rows() || res.cs[c].variables.empty()) return false;
            SusieSet set;
            set.cs_id = static_cast<int>(c) + 1;
            set.lead = res.cs[c].variables.front();
            set.variables = res.cs[c].variables;
            std::sort(set.variables.begin(), set.variables.end());
            set.b = Eigen::VectorXd::Zero(p);
            set.V = 0;
            for (int j = 0; j < p; ++j) {
                if (design.xtx()(j) == 0) continue;
                const double unit = in.col_sd(j) / trait_sd(t);
                set.b(j) = f.alpha(l, j) * f.mu(l, j) * unit;
                set.V += f.alpha(l, j) * f.mu2(l, j) * unit * unit;
            }
            set.lbf = f.lbf(l);
            if (!set.b.allFinite() || !std::isfinite(set.V) || !(set.V > 0) || !std::isfinite(set.lbf)) return false;
            out.sets[t].push_back(std::move(set));
        }
    }
    const auto by_lbf = [](const std::vector<SusieSet>& sets) {
        std::vector<int> order(sets.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return sets[a].lbf > sets[b].lbf; });
        return order;
    };
    std::vector<int> partner(out.sets[0].size(), -1);
    std::vector<char> taken(out.sets[1].size(), 0);
    for (int i : by_lbf(out.sets[0])) {
        for (size_t j = 0; j < out.sets[1].size(); ++j)
            if (!taken[j] && share_variant(out.sets[0][i].variables, out.sets[1][j].variables) &&
                (partner[i] < 0 || out.sets[1][j].lbf > out.sets[1][partner[i]].lbf))
                partner[i] = static_cast<int>(j);
        if (partner[i] >= 0) taken[partner[i]] = 1;
    }
    struct Slot { Eigen::MatrixXd b; double V, lbf; };
    std::vector<Slot> slots;
    for (size_t i = 0; i < out.sets[0].size(); ++i) {
        const SusieSet& first = out.sets[0][i];
        Slot slot{Eigen::MatrixXd::Zero(p, 2), first.V, first.lbf};
        slot.b.col(0) = first.b;
        if (partner[i] >= 0) {
            const SusieSet& second = out.sets[1][partner[i]];
            slot.b.col(1) = second.b;
            slot.V = std::max(slot.V, second.V);
            slot.lbf += second.lbf;
        }
        slots.push_back(std::move(slot));
    }
    for (size_t j = 0; j < out.sets[1].size(); ++j) {
        if (taken[j]) continue;
        Slot slot{Eigen::MatrixXd::Zero(p, 2), out.sets[1][j].V, out.sets[1][j].lbf};
        slot.b.col(1) = out.sets[1][j].b;
        slots.push_back(std::move(slot));
    }
    std::stable_sort(slots.begin(), slots.end(), [](const Slot& a, const Slot& b) { return a.lbf > b.lbf; });
    out.n_dropped = std::max(0, static_cast<int>(slots.size()) - L);
    if (out.n_dropped) slots.resize(L);
    for (auto& slot : slots) {
        out.b.push_back(std::move(slot.b));
        out.V.push_back(slot.V);
    }
    return true;
}

std::string number_or_na(double value, bool present) {
    if (!present) return "NA";
    char buffer[40];
    std::snprintf(buffer, sizeof(buffer), "%.12g", value);
    return buffer;
}

} // namespace

std::vector<Pattern> read_prior(const std::string& path, double p1, double p2, double p12) {
    std::vector<Pattern> patterns;
    if (path.empty() || path == "canonical") {
        const double weight = 1.0/7.0;
        patterns.push_back(covariance_pattern("trait1_only", weight, 1, 0, 0));
        patterns.push_back(covariance_pattern("trait2_only", weight, 0, 0, 1));
        const char* names[] = {"shared_r0", "shared_r0.25", "shared_r0.5", "shared_r0.75", "shared_r1"};
        for (int k = 0; k < 5; ++k)
            patterns.push_back(covariance_pattern(names[k], weight, 1, 0.25*k, 1));
        return patterns;
    }
    if (path == "coloc") {
        const double total = p1 + p2 + p12;
        if (!(p1 > 0 && p2 > 0 && p12 > 0) || !std::isfinite(total))
            error("mvSuSiE coloc prior requires positive finite p1, p2 and p12");
        patterns.push_back(covariance_pattern("trait1_only", p1/total, 1, 0, 0));
        patterns.push_back(covariance_pattern("trait2_only", p2/total, 0, 0, 1));
        const double small[] = {1e-4, 1e-3, 1e-2, 1e-1, 1};
        for (int e = -4; e <= 4; ++e)
            patterns.push_back(covariance_pattern("shared_ratio1e" + std::to_string(e), p12/total/9.0,
                                                  e > 0 ? small[4-e] : 1, 0, e < 0 ? small[4+e] : 1));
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

// The order of files[]; the LBF file is last because it is optional.
std::vector<std::string> RegionOutputs::paths(const std::string& prefix, bool output_lbf,
                                              const std::string& patterns_suffix) {
    std::vector<std::string> out;
    for (const char* suffix : {".mvsusie.signals.tsv.gz", ".mvsusie.cs.tsv.gz", ".mvsusie.snp.tsv.gz", ".mvsusie.prior.tsv.gz"})
        out.push_back(prefix + suffix);
    out.push_back(prefix + patterns_suffix);
    if (output_lbf) out.push_back(prefix + ".mvsusie.lbf.tsv.gz");
    return out;
}

void RegionOutputs::open(const std::string& prefix, bool output_lbf, const std::string& patterns_suffix) {
    const std::vector<std::string> names = paths(prefix, output_lbf, patterns_suffix);
    for (size_t i = 0; i < names.size(); ++i) files[i].open(names[i]);
    signals = files[0].fp();
    sets = files[1].fp();
    snps = files[2].fp();
    prior = files[3].fp();
    patterns = files[4].fp();
    lbf = files[5].fp();
}

void RegionOutputs::close(const std::string&) {
    for (auto& file : files)
        if (file.is_open()) file.commit();
    signals = sets = snps = prior = lbf = patterns = nullptr;
}

void RegionOutputs::restart() {
    for (auto& file : files)
        if (file.is_open()) file.restart();
    signals = files[0].fp();
    sets = files[1].fp();
    snps = files[2].fp();
    prior = files[3].fp();
    patterns = files[4].fp();
    lbf = files[5].fp();
}

UnitStatus run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const std::vector<Pattern>& patterns, const FitOptions& options, const RegionOptions& region_options,
                const SusieFits& susie_fits, const UnitStatus* preflight, RegionSummary* summary) {
    UnitStatus unit;
    unit.method = "mvsusie";
    unit.unit = "joint";
    // The files keep the headers written below.
    const auto skip = [&unit](UnitState state, const std::string& reason, const std::string& message) {
        unit.set(state, reason, message);
        return unit;
    };
    const double coverage = region_options.coverage, purity = region_options.purity;
    const double pip_min_lbf = region_options.pip_min_lbf;
    double residual_corr = region_options.residual_corr;
    const int n = design.n();
    std::vector<int32_t> usable;
    for (int j = 0; j < design.p(); ++j)
        if (design.xtx()(j) > 0) usable.push_back(j);
    const int p = static_cast<int>(usable.size());
    const int L = std::min(options.L, p);
    write_headers(outputs, patterns, options.L);
    if (preflight && preflight->state != UnitState::OK)
        return skip(preflight->state, preflight->reason, preflight->message);
    if (!p) {
        notice("Skipping mvSuSiE: no usable variants in %s", region.c_str());
        return skip(UnitState::SKIPPED, "no_usable_variants", "no usable variants");
    }
    if (n <= 1) {
        warning("Skipping mvSuSiE: it requires at least two complete samples; writing header-only outputs");
        return skip(UnitState::SKIPPED, "too_few_samples", "mvSuSiE requires at least two complete samples");
    }
    const Eigen::Vector2d trait_sd = y.colwise().norm() / std::sqrt(n-1.0);
    if (!trait_sd.allFinite() || trait_sd.minCoeff() <= 0) {
        warning("Skipping mvSuSiE: it requires two finite adjusted traits with nonzero variance; writing header-only outputs");
        return skip(UnitState::SKIPPED, "zero_trait_variance", "mvSuSiE requires two finite adjusted traits with nonzero variance");
    }
    const Eigen::MatrixXd y_std = y * trait_sd.cwiseInverse().asDiagonal();
    Eigen::MatrixXd xty_std = xty * trait_sd.cwiseInverse().asDiagonal();
    // Unstandardized design: the fit takes the column SDs and X'Y of the standardized columns.
    const Eigen::VectorXd geno_sd = twotrait::geno_sd(design);
    if (!design.standardized())
        xty_std = (geno_sd.array() > 0).select(geno_sd.array().inverse(), 0.0).matrix().asDiagonal() * xty_std;
    const double sample_corr = y_std.col(0).dot(y_std.col(1))/(n-1.0);
    const double singular_at = 8*std::numeric_limits<double>::epsilon();
    const bool traits_singular = !std::isfinite(sample_corr) || 1 - std::abs(sample_corr) <= singular_at;
    const bool corr_given = !std::isnan(residual_corr);
    if (!corr_given) residual_corr = sample_corr;
    if (!std::isfinite(residual_corr) || 1 - std::abs(residual_corr) <= singular_at) {
        char text[200];
        snprintf(text, sizeof(text), "the residual covariance is singular (correlation %.12g): the adjusted traits are collinear", residual_corr);
        warning("Skipping mvSuSiE: %s; writing header-only outputs", text);
        return skip(UnitState::SKIPPED, "singular_trait_correlation", text);
    }
    if (traits_singular) {
        warning("mvSuSiE: the adjusted traits are collinear (correlation %.12g) and the fit uses --mvsusie-residual-corr %g; the results are not meaningful",
                sample_corr, residual_corr);
        unit.reason = "singular_traits_explicit_corr";
    }
    const Eigen::Vector2d& residual_var = region_options.residual_var;
    if (!residual_var.allFinite() || residual_var.minCoeff() <= 0)
        error("mvSuSiE residual variances must be positive and finite");
    FitOptions fit_options = options;
    fit_options.L = L;
    if (!design.standardized()) fit_options.col_sd = geno_sd;
    const double residual_cov = residual_corr * std::sqrt(residual_var(0)) * std::sqrt(residual_var(1));
    fit_options.residual_covariance << residual_var(0), residual_cov, residual_cov, residual_var(1);
    std::vector<Pattern> fitted_patterns;
    for (const auto& pattern : patterns)
        if (pattern.weight > 0) fitted_patterns.push_back(pattern);
    // Fit with the largest prior variance at 1, so that the start value, the
    // tolerance and the cut-off of the signal scale do not depend on the units
    // of a custom prior. One common factor keeps the patterns' relative sizes.
    double prior_unit = 0;
    for (const auto& pattern : fitted_patterns) prior_unit = std::max(prior_unit, pattern.covariance.diagonal().maxCoeff());
    if (!std::isfinite(prior_unit) || prior_unit < 1e-300)
        error("mvSuSiE prior: the largest prior variance (%g) must be finite and at least 1e-300", prior_unit);
    for (auto& pattern : fitted_patterns) pattern.covariance /= prior_unit;
    notice("Running mvSuSiE for %s and %s: %d samples, %d variants, %d prior patterns; residual covariance of the standardized traits %s variances %.6g and %.6g, correlation %.6g",
           traits[0].c_str(), traits[1].c_str(), n, p, static_cast<int>(fitted_patterns.size()),
           fit_options.estimate_residual ? "estimated each sweep, starting from" : "fixed at",
           residual_var(0), residual_var(1), residual_corr);
    // Starts. init_V is the second moment of the SuSiE effect on the standardized
    // scale; the fitted patterns have their largest variance at 1, so it needs no
    // conversion and the start does not depend on the units of a custom prior.
    const std::string& start_mode = region_options.start;
    std::string start_status = start_mode == "default" ? "default_only" : "ok";
    SusieStart susie_start;
    const bool have_susie = build_susie_start(susie_fits, design, trait_sd, L, susie_start);
    Result fits[2]; // default start, SuSiE start
    bool fitted[2] = {false, false};
    if (start_mode != "default") {
        if (!have_susie) {
            start_status = "susie_unavailable";
            warning("mvSuSiE %s: the independent SuSiE fits cannot be used for the second start (%s); using the default start",
                    region.c_str(), start_status.c_str());
        } else if (susie_start.b.empty()) {
            start_status = "no_susie_cs";
            notice("mvSuSiE %s: neither trait has a SuSiE credible set; using the default start only", region.c_str());
        } else {
            if (susie_start.n_dropped)
                warning("mvSuSiE %s: the SuSiE start has more signals than --susie-L; the %d with the smallest log BF are dropped",
                        region.c_str(), susie_start.n_dropped);
            FitOptions warm = fit_options;
            warm.init_b = susie_start.b;
            warm.init_V = Eigen::Map<const Eigen::VectorXd>(susie_start.V.data(), susie_start.V.size());
            warm.soft_fail = true;
            fits[1] = fit(design, y_std, xty_std, fitted_patterns, warm);
            fitted[1] = fits[1].failure.empty();
            if (!fitted[1]) {
                start_status = "susie_start_failed";
                warning("mvSuSiE %s: the fit from the SuSiE start failed (%s); using the default start",
                        region.c_str(), fits[1].failure.c_str());
            }
        }
    }
    if (start_mode != "susie" || !fitted[1]) {
        // A numerical failure is reported in the status, not by error().
        FitOptions cold = fit_options;
        cold.soft_fail = true;
        fits[0] = fit(design, y_std, xty_std, fitted_patterns, cold);
        if (!fits[0].failure.empty()) {
            warning("mvSuSiE %s failed (%s); writing header-only outputs", region.c_str(), fits[0].failure.c_str());
            return skip(UnitState::FAILED, fits[0].failure.find("ELBO") != std::string::npos ? "nonfinite_objective" : "nonfinite_posterior",
                        fits[0].failure);
        }
        fitted[0] = true;
    }
    const double start_elbo[2] = {fitted[0] ? fits[0].location.elbo.back() : 0.0,
                                  fitted[1] ? fits[1].location.elbo.back() : 0.0};
    // The reported ELBO of each fit bounds the same marginal likelihood (with an
    // estimated residual covariance, at each fit's own estimate).
    const bool use_susie_start = fitted[1] && (!fitted[0] || start_elbo[1] > start_elbo[0] + options.tol);
    if (fitted[0] && fitted[1])
        notice("mvSuSiE %s: ELBO %.6f from the default start, %.6f from the SuSiE start (%d signals from %d and %d credible sets); reporting the %s start",
               region.c_str(), start_elbo[0], start_elbo[1], static_cast<int>(susie_start.b.size()),
               static_cast<int>(susie_start.sets[0].size()), static_cast<int>(susie_start.sets[1].size()),
               use_susie_start ? "SuSiE" : "default");
    const Result& fit_result = fits[use_susie_start];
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
    const Eigen::Matrix2d& fitted_residual = fit_result.residual_covariance;
    const double fitted_corr = fitted_residual(0,1) / (std::sqrt(fitted_residual(0,0)) * std::sqrt(fitted_residual(1,1)));
    // SNP-level summaries leave out diffuse leftover signals: pip_scale is zero
    // for a signal with neither a credible set nor component lbf >= pip_min_lbf.
    Eigen::VectorXd pip_scale = loc.V;
    int n_active = 0, n_in_pip = 0;
    RegionSummary locus;
    locus.filled = true;
    locus.n_cs = static_cast<int>(sets.size());
    locus.niter = loc.niter;
    locus.converged = loc.converged;
    locus.elbo = loc.elbo.back();
    locus.start = use_susie_start ? "susie" : "default";
    locus.start_status = start_status;
    locus.residual_mode = region_options.residual_mode;
    if (fitted[0] && fitted[1]) locus.elbo_diff_starts = start_elbo[1] - start_elbo[0];
    locus.residual_var[0] = fitted_residual(0,0);
    locus.residual_var[1] = fitted_residual(1,1);
    locus.residual_corr = fitted_corr;
    if (have_susie) locus.n_susie_cs_disjoint = 0;
    const std::string start_columns =
        std::string(use_susie_start ? "susie" : "default") + "\t" + start_status + "\t" +
        number_or_na(start_elbo[0], fitted[0]) + "\t" + number_or_na(start_elbo[1], fitted[1]) + "\t" +
        number_or_na(start_elbo[1] - start_elbo[0], fitted[0] && fitted[1]) + "\t" +
        (have_susie ? std::to_string(susie_start.sets[0].size()) + "\t" + std::to_string(susie_start.sets[1].size())
                    : std::string("NA\tNA"));
    // SuSiE credible sets linked to a joint signal: sharing a variant with its
    // credible set (its lead variant when it has none), or with lead variants at
    // |r| >= purity. '.' = none.
    std::vector<const susie::CredibleSet*> joint_set(L, nullptr);
    for (const auto& cs : sets) joint_set[cs.effect_index] = &cs;
    const auto linked_sets = [&](int l, int t, std::vector<const SusieSet*>& linked) {
        const int32_t lead = usable[diagnostics[l].lead_variant];
        std::vector<int32_t> members{lead};
        if (joint_set[l]) {
            members.clear();
            for (int i : joint_set[l]->variables) members.push_back(usable[i]);
            std::sort(members.begin(), members.end());
        }
        std::string ids;
        for (const SusieSet& set : susie_start.sets[t]) {
            bool hit = share_variant(members, set.variables);
            if (!hit) {
                const double r = design.X().col(lead).dot(design.X().col(set.lead)) /
                                 std::sqrt(design.xtx()(lead) * design.xtx()(set.lead));
                hit = std::abs(r) >= purity;
            }
            if (!hit) continue;
            linked.push_back(&set);
            ids += (ids.empty() ? "" : ",") + std::to_string(set.cs_id);
        }
        return ids.empty() ? std::string(".") : ids;
    };
    for (int l = 0; l < L; ++l) {
        const auto& cs = diagnostics[l];
        const bool active = cs.lead_variant >= 0;
        const bool in_pip = active && (pip_min_lbf <= 0 || !std::strcmp(cs.status, "reported") ||
                                       !std::strcmp(cs.status, "duplicate") || loc.lbf(l) >= pip_min_lbf);
        if (!in_pip) pip_scale(l) = 0;
        n_active += active;
        n_in_pip += in_pip;
        hprintf(outputs.signals, "%s\t%d\t%s\t%d\t%d\t%d\t%d\t%.12g\t%s\t%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%d",
                keys.c_str(), l+1, cs.status, n, p, loc.niter, static_cast<int>(loc.converged),
                loc.elbo.back(), start_columns.c_str(), region_options.residual_mode.c_str(), fitted_residual(0,0), fitted_residual(1,1),
                fitted_corr, loc.V(l) / prior_unit, loc.lbf(l), static_cast<int>(in_pip));
        if (active) {
            std::array<double,4> mass{};
            for (int k = 0; k < static_cast<int>(fitted_patterns.size()); ++k)
                mass[activity_class(fitted_patterns[k])] += fit_result.pattern_prob(l,k);
            for (double q : mass) hprintf(outputs.signals, "\t%.12g", q);
            const bool reported = !std::strcmp(cs.status, "reported");
            if (reported && !(mass[3] <= locus.max_p_shared)) {
                locus.max_p_shared = mass[3];
                locus.signal_at_max = l + 1;
            }
            hprintf(outputs.signals, "\t%.12g\t%.12g\t%.12g\t%.12g\t%s\t%.12g\t%d\t%.12g\t%.12g",
                    fit_result.lfsr(l,0), fit_result.lfsr(l,1), fit_result.lbf_trait(l,0), fit_result.lbf_trait(l,1),
                    genotypes.v_cpra[usable[cs.lead_variant]].to_string().c_str(),
                    cs_location.alpha(l,cs.lead_variant), cs.candidate_size, cs.coverage, cs.purity);
            if (cs.duplicate_of >= 0) hprintf(outputs.signals, "\t%d", cs.duplicate_of+1);
            else hprintf(outputs.signals, "\tNA");
            if (have_susie) {
                std::vector<const SusieSet*> linked[2];
                const std::string ids1 = linked_sets(l, 0, linked[0]), ids2 = linked_sets(l, 1, linked[1]);
                bool disjoint = !linked[0].empty() && !linked[1].empty();
                for (const SusieSet* a : linked[0])
                    for (const SusieSet* b : linked[1]) disjoint = disjoint && !share_variant(a->variables, b->variables);
                hprintf(outputs.signals, "\t%s\t%s\t%d", ids1.c_str(), ids2.c_str(), static_cast<int>(disjoint));
                locus.n_susie_cs_disjoint += reported && disjoint;
            } else {
                hprintf(outputs.signals, "\tNA\tNA\tNA");
            }
            int k = 0;
            for (const auto& pattern : patterns)
                hprintf(outputs.signals, "\t%.12g", pattern.weight > 0 ? fit_result.pattern_prob(l,k++) : 0.0);
        } else {
            for (size_t col = 0; col < 17 + patterns.size(); ++col) hprintf(outputs.signals, "\tNA");
        }
        hprintf(outputs.signals, "\n");
        // Per pattern: its log BF without the prior weight, for estimating the
        // weights across loci. A pattern of weight 0 is not fitted.
        int fitted_k = 0;
        for (const auto& pattern : patterns) {
            const int k = pattern.weight > 0 ? fitted_k++ : -1;
            hprintf(outputs.patterns, "%s\t%d\t%s\t%.12g\t%.12g\t%s\t%.17g\t%s\t%s\n", keys.c_str(), l+1, cs.status,
                    loc.V(l) / prior_unit, loc.lbf(l), pattern.name.c_str(), pattern.weight,
                    number_or_na(k >= 0 ? fit_result.pattern_lbf(l,k) : 0.0, active && k >= 0).c_str(),
                    number_or_na(k >= 0 ? fit_result.pattern_prob(l,k) : 0.0, active).c_str());
        }
    }

    std::vector<std::string> membership(design.p());
    for (const auto& cs : sets) {
        const int l = cs.effect_index;
        for (int i : cs.variables) {
            const int j = usable[i];
            if (!membership[j].empty()) membership[j] += ',';
            membership[j] += std::to_string(l+1);
            const Eigen::Vector2d scale = trait_sd / geno_sd(j);
            hprintf(outputs.sets, "%s\t%d\t%s\t%.12g\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g",
                    keys.c_str(), l+1, genotypes.v_cpra[j].to_string().c_str(), loc.alpha(l,j),
                    static_cast<int>(cs.variables.size()), cs.coverage, cs.purity,
                    fit_result.mean[0](l,j)*scale(0), fit_result.sd[0](l,j)*scale(0),
                    fit_result.mean[1](l,j)*scale(1), fit_result.sd[1](l,j)*scale(1),
                    fit_result.clfsr[0](l,j), fit_result.clfsr[1](l,j));
            twotrait::write_variant_block(outputs.sets, genotypes, j, n, marginal[j][0], marginal[j][1], geno_sd(j));
        }
    }
    const Eigen::VectorXd pip1 = susie::reported_pip(fit_result.trait_alpha[0], pip_scale);
    const Eigen::VectorXd pip2 = susie::reported_pip(fit_result.trait_alpha[1], pip_scale);
    const Eigen::VectorXd pip_any = susie::reported_pip(fit_result.active, pip_scale);
    for (int j : usable) {
        const std::string variant = genotypes.v_cpra[j].to_string();
        Eigen::VectorXd prob = fit_result.active.col(j);
        for (int l = 0; l < L; ++l)
            if (pip_scale(l) == 0) prob(l) = 0;
        const Eigen::Vector2d scale = trait_sd / geno_sd(j);
        const double both = std::max(0.0, std::min(std::min(pip1(j), pip2(j)), pip1(j) + pip2(j) - pip_any(j)));
        // mvsusieR's per-variant lfsr, over the signals counted in the PIPs
        Eigen::Vector2d sign_known = Eigen::Vector2d::Zero();
        for (int l = 0; l < L; ++l)
            if (pip_scale(l) > 0)
                for (int t = 0; t < 2; ++t)
                    sign_known(t) = std::max(sign_known(t), fit_result.assignment(l,j) * (1.0 - fit_result.clfsr[t](l,j)));
        hprintf(outputs.snps, "%s\t%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%s",
                keys.c_str(), variant.c_str(), pip_any(j), pip1(j), pip2(j), both, loc.pip(j),
                std::max(1e-20, 1.0 - sign_known(0)), std::max(1e-20, 1.0 - sign_known(1)),
                prob.dot(fit_result.mean[0].col(j))*scale(0), prob.dot(fit_result.mean[1].col(j))*scale(1),
                membership[j].empty() ? "NA" : membership[j].c_str());
        twotrait::write_variant_block(outputs.snps, genotypes, j, n, marginal[j][0], marginal[j][1], geno_sd(j));
        if (outputs.lbf) {
            hprintf(outputs.lbf, "%s\t%s\t%.12g", keys.c_str(), variant.c_str(), pip_any(j));
            for (int l = 0; l < L; ++l) hprintf(outputs.lbf, "\t%.12g", loc.lbf_variable(l,j));
            for (int l = L; l < options.L; ++l) hprintf(outputs.lbf, "\tNA"); // slots not fitted (fewer usable variants)
            hprintf(outputs.lbf, "\n");
        }
    }
    notice("mvSuSiE %s: %d candidate signals, %d reported credible sets, %d iterations; residual variances %.6g and %.6g, correlation %.6g (%s)",
           region.c_str(), L, static_cast<int>(sets.size()), loc.niter, fitted_residual(0,0), fitted_residual(1,1),
           fitted_corr, region_options.residual_mode.c_str());
    if (pip_min_lbf > 0)
        notice("mvSuSiE %s: SNP-level PIPs and mean effects use %d of %d active signals (those with a credible set or component lbf >= %g); pip_any_all uses all",
               region.c_str(), n_in_pip, n_active, pip_min_lbf);
    unit.niter = loc.niter;
    unit.converged = loc.converged;
    unit.n_cs = static_cast<int>(sets.size());
    if (summary) *summary = locus;
    return unit;
}

} // namespace mvsusie
