#include "fmmr_region.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace fmmr {

std::vector<std::string> RegionOutputs::paths(const std::string& prefix, bool output_lbf) {
    const char* const suffixes[5] = {".fmmr.tsv.gz", ".fmmr.snp.tsv.gz", ".fmmr.cs.tsv.gz",
                                     ".fmmr.components.tsv.gz", ".fmmr.lbf.tsv.gz"};
    std::vector<std::string> out;
    for (int i = 0; i < (output_lbf ? 5 : 4); ++i) out.push_back(prefix + suffixes[i]);
    return out;
}

void RegionOutputs::open(const std::string& prefix, bool output_lbf) {
    const std::vector<std::string> names = paths(prefix, output_lbf);
    for (size_t i = 0; i < names.size(); ++i) files[i].open(names[i]);
    summary = files[0].fp();
    snps = files[1].fp();
    sets = files[2].fp();
    components = files[3].fp();
    lbf = files[4].fp();
}

void RegionOutputs::close(const std::string&) {
    for (auto& file : files)
        if (file.is_open()) file.commit();
    summary = snps = sets = components = lbf = nullptr;
}

void RegionOutputs::restart() {
    for (auto& file : files)
        if (file.is_open()) file.restart();
    summary = files[0].fp();
    snps = files[1].fp();
    sets = files[2].fp();
    components = files[3].fp();
    lbf = files[4].fp();
}

namespace {

// Keep the point estimates together in the locus table, followed by their intervals.
struct VarianceColumn {
    const char* name;
    PosteriorSummary Result::* member;
};

constexpr VarianceColumn variance_columns[] = {
    {"exposure_local_var", &Result::exposure_local_var},
    {"outcome_mediated_var", &Result::outcome_mediated_var},
    {"outcome_direct_var", &Result::outcome_direct_var},
    {"outcome_cross_term", &Result::outcome_cross_term},
    {"outcome_local_var", &Result::outcome_local_var},
    {"direct_pathway_share", &Result::direct_pathway_share}
};

void write_headers(const RegionOutputs& out, int lbf_columns) {
    const std::string variant_block = twotrait::variant_block_header("x", "y");
    const char* variant_stats = variant_block.c_str();
    hprintf(out.summary, "#exposure\toutcome\tregion\tn\tnsnps\trho\tgamma\tgamma_var\tgamma_total_var"
                         "\tgamma_total_var_conservative\tniter\tconverged\telbo_shifted\tn_active_b\tn_active_a"
                         "\tmr_slope\tcorrected_se\tci95_low\tci95_high\tfit_status\tn_fitted_b\tn_fitted_a"
                         "\tn_cs_b\tn_cs_a\tn_cs_variants_b\tn_cs_variants_a\toverlap_score_correlation");
    for (const auto& column : variance_columns) hprintf(out.summary, "\t%s", column.name);
    hprintf(out.summary, "\tprob_direct_gt_mediated");
    for (const auto& column : variance_columns)
        hprintf(out.summary, "\t%s_ci95_low\t%s_ci95_high", column.name, column.name);
    hprintf(out.summary, "\tstart\tniter_start\tstart_converged\tgamma_alt\telbo_alt\tconverged_alt"
                         "\tlead_variant_x\tlead_z_x\tlead_z_y\twald_ratio\twald_ratio_se"
                         "\tmax_abs_ld_direct_exposure_cs\tn_cs_variants_shared\tflags\tse_type"
                         "\tresidual_mode\tresid_var_x\tresid_var_y\tresid_corr\n");
    hprintf(out.snps, "#variant\tz_x\tz_y\tpip_b\tpip_a\tmean_b\tmean_a\texposure\toutcome\tregion"
                      "\texposure_effect\tdirect_outcome_effect\tmediated_outcome_effect\ttotal_outcome_effect"
                      "\texposure_effect_pip\tdirect_outcome_effect_pip\texposure_cs_ids\tdirect_outcome_cs_ids%s\n",
                      variant_stats);
    hprintf(out.sets, "#component\teffect\tvariant\talpha\tcs_size\tcoverage\tpurity\texposure\toutcome\tregion"
                      "\tsignal_type\tsignal_id\tvariant_prob_given_signal\tconditional_effect\tconditional_sd%s\n",
                      variant_stats);
    hprintf(out.components, "#exposure\toutcome\tregion\tsignal_type\tsignal_id\tstatus\tduplicate_of"
                            "\tcandidate_set_size\tcoverage\tmin_abs_ld\tprior_variance\tcomponent_lbf"
                            "\tlead_variant\tlead_prob\tlead_conditional_effect\tlead_conditional_sd\n");
    // always max(--fmmr-Lx, --fmmr-Ly) lbf columns, whatever the region
    if (out.lbf)
        hprintf(out.lbf, "#exposure\toutcome\tregion\tsignal_type\tvariant\tpip%s\n", twotrait::lbf_header(lbf_columns).c_str());
}

// Map a fitted variant back to its original genotype and marginal-test row.
// x and y in the output always refer to the exposure and outcome of this fit.
struct DirectionRows {
    const RegionOutputs& out;
    const genotype_chunk& genotypes;
    const std::vector<std::vector<slr_sumstat_t>>& marginal;
    const std::vector<int32_t>& usable;
    const Eigen::VectorXd& geno_sd; // by design column
    const int x, n;
    const std::string keys; // tab-separated exposure, outcome, region

    const cpra_t& variant(int j) const { return genotypes.v_cpra[usable[j]]; }

    void write_variant_stats(htsFile* fp, int j) const {
        const int v = usable[j];
        twotrait::write_variant_block(fp, genotypes, v, n, marginal[v][x], marginal[v][1-x], geno_sd(v));
    }
};

struct FamilySummary {
    int active = 0, reported = 0, distinct_variants = 0;
    std::vector<std::string> membership;
};

FamilySummary write_family(const DirectionRows& rows, const susie::SusieFit& posterior,
                           const Eigen::VectorXd& conditional_variance, bool exposure_family,
                           susie::SusieDesign& design, double coverage, double purity, int lbf_columns) {
    const char* family = exposure_family ? "exposure_effect" : "direct_outcome_effect";
    std::vector<susie::CsDiagnostic> diagnostics;
    const auto sets = susie::susie_get_cs(posterior, design, coverage, purity, rows.usable, diagnostics);
    FamilySummary summary;
    summary.reported = static_cast<int>(sets.size());
    summary.membership.resize(rows.usable.size());

    for (int l = 0; l < static_cast<int>(diagnostics.size()); ++l) {
        const auto& cs = diagnostics[l];
        htsFile* fp = rows.out.components;
        hprintf(fp, "%s\t%s\t%d\t%s\t", rows.keys.c_str(), family, l+1, cs.status);
        if (cs.lead_variant < 0) {
            hprintf(fp, "NA\tNA\tNA\tNA\t%.12g\t%.12g\tNA\tNA\tNA\tNA\n", posterior.V(l), posterior.lbf(l));
            continue;
        }
        ++summary.active;
        const int j = cs.lead_variant;
        const std::string duplicate = cs.duplicate_of < 0 ? "NA" : std::to_string(cs.duplicate_of + 1);
        hprintf(fp, "%s\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%s\t%.12g\t%.12g\t%.12g\n",
                duplicate.c_str(), cs.candidate_size, cs.coverage, cs.purity, posterior.V(l), posterior.lbf(l),
                rows.variant(j).to_string().c_str(), posterior.alpha(l,j), posterior.mu(l,j), std::sqrt(conditional_variance(l)));
    }

    for (const auto& cs : sets) {
        const int l = cs.effect_index;
        const double sd = std::sqrt(conditional_variance(l));
        for (int j : cs.variables) {
            auto& ids = summary.membership[j];
            if (ids.empty()) ++summary.distinct_variants;
            else ids += ',';
            ids += std::to_string(l+1);
            const double prob = posterior.alpha(l,j);
            hprintf(rows.out.sets, "%s\t%d\t%s\t%.12g\t%d\t%.12g\t%.12g\t%s\t%s\t%d\t%.12g\t%.12g\t%.12g",
                    exposure_family ? "b" : "a", l+1, rows.variant(j).to_string().c_str(),
                    prob, static_cast<int>(cs.variables.size()), cs.coverage, cs.purity,
                    rows.keys.c_str(), family, l+1, prob, posterior.mu(l,j), sd);
            rows.write_variant_stats(rows.out.sets, j);
        }
    }

    if (rows.out.lbf) {
        for (int j = 0; j < static_cast<int>(rows.usable.size()); ++j) {
            hprintf(rows.out.lbf, "%s\t%s\t%s\t%.12g", rows.keys.c_str(), family,
                    rows.variant(j).to_string().c_str(), posterior.pip(j));
            for (int l = 0; l < posterior.lbf_variable.rows(); ++l)
                hprintf(rows.out.lbf, "\t%.12g", posterior.lbf_variable(l,j));
            for (int l = posterior.lbf_variable.rows(); l < lbf_columns; ++l)
                hprintf(rows.out.lbf, "\tNA");
            hprintf(rows.out.lbf, "\n");
        }
    }
    return summary;
}

// Status-file code of fmmr::Result::failure.
const char* failure_code(const char* failure) {
    if (std::strstr(failure, "ELBO")) return "nonfinite_objective";
    if (std::strstr(failure, "positive definite")) return "singular_residual_covariance";
    return "numerical_failure";
}

void write_summary_value(htsFile* fp, double value) {
    if (std::isnan(value)) hprintf(fp, "\tNA");
    else hprintf(fp, "\t%.12g", value);
}

// Returns the number of reported credible sets (both families).
int write_direction(const DirectionRows& rows, const Result& fit, const Eigen::MatrixXd& z,
                     const Eigen::MatrixXd& ld, double rho, const Options& options,
                     susie::SusieDesign& design, double coverage, double purity, int lbf_columns,
                     DirectionSummary& locus) {
    const auto& b = fit.exposure;
    const auto& a = fit.direct;
    const int p = rows.usable.size();
    FamilySummary b_sets, a_sets;
    if (!fit.failed) {
        b_sets = write_family(rows, b, fit.exposure_conditional_variance, true, design, coverage, purity, lbf_columns);
        a_sets = write_family(rows, a, fit.direct_conditional_variance, false, design, coverage, purity, lbf_columns);
    } else if (rows.out.lbf) {
        // NA rows, as in the per-variant file; a failed fit has no set or component rows.
        for (const char* family : {"exposure_effect", "direct_outcome_effect"})
            for (int j = 0; j < p; ++j) {
                hprintf(rows.out.lbf, "%s\t%s\t%s\tNA", rows.keys.c_str(), family, rows.variant(j).to_string().c_str());
                for (int l = 0; l < lbf_columns; ++l) hprintf(rows.out.lbf, "\tNA");
                hprintf(rows.out.lbf, "\n");
            }
    }

    // Slope, SE, interval and the variance decomposition are reported for
    // status converged, and for starts_disagree when the fit with the higher
    // ELBO was asked for; the columns of the raw fit are always written.
    const bool report = !std::strcmp(fit.status, "converged") ||
                        (options.resolve_disagree && !std::strcmp(fit.status, "starts_disagree"));
    const double na = std::numeric_limits<double>::quiet_NaN();
    htsFile* fp = rows.out.summary;
    auto count = [&](int value) {
        if (fit.failed) hprintf(fp, "\tNA");
        else hprintf(fp, "\t%d", value);
    };
    hprintf(fp, "%s\t%d\t%d\t%.12g", rows.keys.c_str(), rows.n, p, rho);
    for (double value : {fit.gamma, fit.gamma_var, fit.total_var, fit.conservative_var})
        write_summary_value(fp, value);
    count(fit.iterations);
    count(fit.converged);
    write_summary_value(fp, fit.elbo);
    count(b_sets.active);
    count(a_sets.active);
    const double se = std::sqrt(fit.conservative_se ? fit.conservative_var : fit.total_var);
    for (double value : {fit.gamma, se, fit.gamma - 1.96*se, fit.gamma + 1.96*se})
        write_summary_value(fp, report ? value : na);
    hprintf(fp, "\t%s", fit.status);
    for (int value : {int(b.V.size()), int(a.V.size()), b_sets.reported, a_sets.reported,
                      b_sets.distinct_variants, a_sets.distinct_variants})
        count(value);
    hprintf(fp, "\t%.12g", rho);
    for (const auto& column : variance_columns)
        write_summary_value(fp, report ? (fit.*column.member).mean : na);
    write_summary_value(fp, report ? fit.prob_direct_gt_mediated : na);
    for (const auto& column : variance_columns) {
        const auto& summary = fit.*column.member;
        write_summary_value(fp, report ? summary.low : na);
        write_summary_value(fp, report ? summary.high : na);
    }
    // No start is reported for a failed fit.
    hprintf(fp, "\t%s\t%d", fit.failed ? "NA" : start_name(fit.start), fit.start_iterations);
    if (fit.start == Start::reference) hprintf(fp, "\tNA");
    else hprintf(fp, "\t%d", int(fit.start_converged));
    write_summary_value(fp, fit.gamma_alt);
    write_summary_value(fp, fit.elbo_alt);
    if (std::isnan(fit.elbo_alt)) hprintf(fp, "\tNA");
    else hprintf(fp, "\t%d", int(fit.converged_alt));
    const double lead_zx = z(fit.lead, rows.x), lead_zy = z(fit.lead, 1-rows.x);
    hprintf(fp, "\t%s\t%.12g\t%.12g", rows.variant(fit.lead).to_string().c_str(), lead_zx, lead_zy);
    // Wald ratio at the lead exposure variant; delta-method SE with corr(z_x, z_y) = rho.
    const double wald = lead_zx != 0 ? lead_zy / lead_zx : na;
    write_summary_value(fp, wald);
    write_summary_value(fp, lead_zx != 0 ? std::sqrt(1.0 - 2.0*rho*wald + wald*wald) / std::abs(lead_zx) : na);
    // Largest |LD| between a variant of a reported direct set and one of a
    // reported exposure set; variants that are in a reported set of both families.
    double max_ld = na;
    int shared = 0;
    if (!fit.failed) {
        std::vector<int> exposure_cs, direct_cs;
        for (int j = 0; j < p; ++j) {
            if (!b_sets.membership[j].empty()) exposure_cs.push_back(j);
            if (!a_sets.membership[j].empty()) direct_cs.push_back(j);
            shared += !b_sets.membership[j].empty() && !a_sets.membership[j].empty();
        }
        for (int i : direct_cs)
            for (int j : exposure_cs)
                if (!(std::abs(ld(i,j)) <= max_ld)) max_ld = std::abs(ld(i,j));
    }
    write_summary_value(fp, max_ld);
    count(shared);
    std::string flags;
    auto flag = [&](bool on, const char* name) {
        if (on) flags += (flags.empty() ? "" : ",") + std::string(name);
    };
    flag(!fit.failed && b_sets.reported <= 1, "single_instrument");
    flag(max_ld >= 0.9, "direct_near_exposure");
    flag(std::abs(lead_zy) > std::abs(lead_zx), "outcome_stronger");
    flag(!fit.failed && fit.starts_disagree, "starts_disagree");
    hprintf(fp, "\t%s\t%s\t%s", flags.empty() ? "NA" : flags.c_str(),
            fit.conservative_se ? "conservative" : "standard",
            options.residual == Residual::estimate ? "estimate" : "total");
    locus.exposure = rows.x;
    locus.fit_status = fit.status;
    locus.flags = flags.empty() ? "NA" : flags;
    locus.se_type = fit.conservative_se ? "conservative" : "standard";
    locus.residual_mode = options.residual == Residual::estimate ? "estimate" : "total";
    locus.rho = rho;
    locus.gamma = fit.gamma;
    locus.mr_slope = report ? fit.gamma : na;
    locus.corrected_se = report ? se : na;
    locus.resid_var_x = fit.resid_var_x;
    locus.resid_var_y = fit.resid_var_y;
    locus.resid_corr = fit.resid_corr;
    if (!fit.failed) {
        locus.niter = fit.iterations;
        locus.converged = fit.converged;
        locus.n_cs_b = b_sets.reported;
        locus.n_cs_a = a_sets.reported;
    }
    for (double value : {fit.resid_var_x, fit.resid_var_y, fit.resid_corr}) write_summary_value(fp, value);
    hprintf(fp, "\n");

    if (fit.failed) {
        for (int j = 0; j < p; ++j) {
            hprintf(rows.out.snps, "%s\t%.12g\t%.12g\tNA\tNA\tNA\tNA\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA",
                    rows.variant(j).to_string().c_str(), z(j,rows.x), z(j,1-rows.x), rows.keys.c_str());
            rows.write_variant_stats(rows.out.snps, j);
        }
        return 0;
    }
    const Eigen::VectorXd mean_b = b.alpha.cwiseProduct(b.mu).colwise().sum();
    const Eigen::VectorXd mean_a = a.alpha.cwiseProduct(a.mu).colwise().sum();
    for (int j = 0; j < p; ++j) {
        // The two effects that use the slope follow the reporting rule of the summary.
        const double mediated = report ? fit.gamma * mean_b(j) : na;
        const auto& b_ids = b_sets.membership[j];
        const auto& a_ids = a_sets.membership[j];
        hprintf(rows.out.snps, "%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%s\t%.12g\t%.12g",
                rows.variant(j).to_string().c_str(), z(j,rows.x), z(j,1-rows.x), b.pip(j), a.pip(j), mean_b(j), mean_a(j),
                rows.keys.c_str(), mean_b(j), mean_a(j));
        write_summary_value(rows.out.snps, mediated);
        write_summary_value(rows.out.snps, mean_a(j) + mediated);
        hprintf(rows.out.snps, "\t%.12g\t%.12g\t%s\t%s", b.pip(j), a.pip(j),
                b_ids.empty() ? "NA" : b_ids.c_str(), a_ids.empty() ? "NA" : a_ids.c_str());
        rows.write_variant_stats(rows.out.snps, j);
    }
    return b_sets.reported + a_sets.reported;
}

} // namespace

std::vector<UnitStatus> run_region(susie::SusieDesign& design, const Eigen::MatrixXd& y, const Eigen::MatrixXd& xty,
                const genotype_chunk& genotypes, const std::vector<std::vector<slr_sumstat_t>>& marginal,
                const std::string (&traits)[2], const std::string& region, const RegionOutputs& outputs,
                const Options& options, const std::string& direction, double rho, double coverage, double purity,
                const UnitStatus* preflight, std::vector<DirectionSummary>* summaries) {
    std::vector<UnitStatus> units;
    for (int x = 0; x < 2; ++x) {
        if ((x == 0 && direction == "reverse") || (x == 1 && direction == "forward")) continue;
        UnitStatus unit;
        unit.method = "fmmr";
        unit.unit = traits[x] + ">" + traits[1-x];
        units.push_back(unit);
    }
    // Header-only files for every direction.
    const auto skip = [&units](UnitState state, const std::string& reason, const std::string& message) {
        for (auto& unit : units) unit.set(state, reason, message);
        return units;
    };
    std::vector<int32_t> usable;
    for (int j = 0; j < design.p(); ++j)
        if (design.xtx()(j) > 0) usable.push_back(j);
    const int p = usable.size(), n = design.n();
    const int lbf_columns = std::max(options.Lx, options.Ly);
    write_headers(outputs, lbf_columns);
    if (preflight && preflight->state != UnitState::OK)
        return skip(preflight->state, preflight->reason, preflight->message);
    if (!p) {
        notice("Skipping FinemappingMR: no usable variants; writing header-only outputs");
        return skip(UnitState::SKIPPED, "no_usable_variants", "no usable variants");
    }

    const Eigen::Vector2d norms = y.colwise().norm();
    if (n < 2 || !norms.allFinite() || norms.minCoeff() <= 0) {
        warning("Skipping FinemappingMR: it requires two finite adjusted phenotypes with nonzero variance; writing header-only outputs");
        return skip(UnitState::SKIPPED, n < 2 ? "too_few_samples" : "zero_trait_variance",
                    "FinemappingMR requires two finite adjusted phenotypes with nonzero variance");
    }
    const double sample_r = y.col(0).dot(y.col(1)) / norms(0) / norms(1);
    const double singular_at = 8 * std::numeric_limits<double>::epsilon();
    const bool traits_singular = !std::isfinite(sample_r) || 1.0 - std::abs(sample_r) <= singular_at;
    const bool rho_given = !std::isnan(rho);
    if (!rho_given) rho = sample_r;
    if (!std::isfinite(rho) || 1.0 - std::abs(rho) <= singular_at) {
        char text[200];
        snprintf(text, sizeof(text), "the overlap covariance is singular (rho=%.12g): the adjusted traits are collinear", rho);
        warning("Skipping FinemappingMR: %s; writing header-only outputs", text);
        return skip(UnitState::SKIPPED, "singular_trait_correlation", text);
    }
    if (traits_singular) {
        warning("FinemappingMR: the adjusted traits are collinear (correlation %.12g) and the fit uses --fmmr-rho %g; the results are not meaningful",
                sample_r, rho);
        for (auto& unit : units) unit.reason = "singular_traits_explicit_corr";
    }

    const Eigen::VectorXd geno_sd = twotrait::geno_sd(design);
    const Eigen::MatrixXd& gram = design.XtX();
    Eigen::MatrixXd ld(p, p), z(p, 2);
    Eigen::VectorXd inv_norm(p);
    for (int j = 0; j < p; ++j) {
        const int v = usable[j];
        inv_norm(j) = 1.0 / std::sqrt(gram(v, v));
        z.row(j) = std::sqrt(n) * inv_norm(j) * xty.row(v).array() / norms.transpose().array();
        ld(j, j) = 1;
        for (int i = 0; i < j; ++i)
            ld(i,j) = ld(j,i) = gram(usable[i], v) * inv_norm(i) * inv_norm(j);
    }

    // Fit sequentially so that only one direction's posteriors occupy memory.
    size_t unit_index = 0;
    for (int x = 0; x < 2; ++x) {
        if ((x == 0 && direction == "reverse") || (x == 1 && direction == "forward")) continue;
        UnitStatus& unit = units[unit_index++];
        notice("FinemappingMR %s -> %s: n=%d, %d usable variants, rho=%.6g",
               traits[x].c_str(), traits[1-x].c_str(), n, p, rho);
        const Result result = fit(z.col(x), z.col(1-x), ld, n, rho, sample_r, options);
        const char* x_name = traits[x].c_str();
        const char* y_name = traits[1-x].c_str();
        if (options.start != Start::reference && !result.failed && !result.start_converged)
            warning("FinemappingMR %s -> %s: the exposure-only pass of the start did not converge in %d sweeps",
                    x_name, y_name, result.start_iterations);
        const double lead_z = z(result.lead, x);
        if (result.failed)
            warning("FinemappingMR %s -> %s failed (%s at sweep %d); fit_status is failed and the fit columns are NA",
                    x_name, y_name, result.failure, result.iterations);
        else if (!std::strcmp(result.status, "no_exposure_signal"))
            warning("FinemappingMR %s -> %s: no exposure effect was fitted (lead z_x %.3g); gamma is at its prior, "
                    "fit_status is no_exposure_signal and the slope is reported as NA", x_name, y_name, lead_z);
        else if (!std::strcmp(result.status, "max_iter"))
            warning("FinemappingMR %s -> %s did not converge in %d sweeps (--fmmr-max-iter); "
                    "fit_status is max_iter and the slope is reported as NA", x_name, y_name, result.iterations);
        else if (!std::strcmp(result.status, "weak_exposure"))
            warning("FinemappingMR %s -> %s: lead |z_x| %.3g is below --fmmr-min-exposure-z %g; "
                    "fit_status is weak_exposure and the slope is reported as NA",
                    x_name, y_name, std::abs(lead_z), options.min_exposure_z);
        else if (!std::strcmp(result.status, "starts_disagree")) {
            if (options.resolve_disagree) {
                warning("FinemappingMR %s -> %s: the two starts of --fmmr-start both disagree: gamma %.6g (%s start, ELBO %.6g) "
                        "against gamma_alt %.6g (ELBO %.6g), more than one SE (%.3g) apart; fit_status is starts_disagree and "
                        "the reported slope and interval are those of the fit with the higher ELBO, one of two modes and not "
                        "a robust estimate (--fmmr-both-on-disagree resolve)",
                        x_name, y_name, result.gamma, start_name(result.start), result.elbo, result.gamma_alt,
                        result.elbo_alt, std::sqrt(result.total_var));
                if (result.conservative_se && options.se == Se::automatic && options.residual == Residual::total)
                    notice("FinemappingMR %s -> %s: |rho| >= 0.5, the SE and interval use the conservative variance (--fmmr-se auto)",
                           x_name, y_name);
            } else
                // The reported fit would only be the mode with the higher ELBO.
                warning("FinemappingMR %s -> %s: the two starts of --fmmr-start both disagree: gamma %.6g (%s start, ELBO %.6g) "
                        "against gamma_alt %.6g (ELBO %.6g), more than one SE (%.3g) apart; fit_status is starts_disagree "
                        "and the slope is reported as NA (--fmmr-both-on-disagree resolve reports the fit with the higher ELBO)",
                        x_name, y_name, result.gamma, start_name(result.start), result.elbo, result.gamma_alt,
                        result.elbo_alt, std::sqrt(result.total_var));
        } else {
            notice("FinemappingMR %s -> %s: converged in %d sweeps from the %s start, gamma %.6g",
                   x_name, y_name, result.iterations, start_name(result.start), result.gamma);
            if (result.conservative_se && options.se == Se::automatic && options.residual == Residual::total)
                notice("FinemappingMR %s -> %s: |rho| >= 0.5, the SE and interval use the conservative variance (--fmmr-se auto)",
                       x_name, y_name);
        }
        if (!result.failed && options.residual == Residual::estimate)
            notice("FinemappingMR %s -> %s: estimated residual variances %.6g (exposure), %.6g (outcome), correlation %.6g",
                   x_name, y_name, result.resid_var_x, result.resid_var_y, result.resid_corr);
        DirectionRows rows{outputs, genotypes, marginal, usable, geno_sd, x, n, traits[x] + "\t" + traits[1-x] + "\t" + region};
        DirectionSummary locus;
        const int n_sets = write_direction(rows, result, z, ld, rho, options, design, coverage, purity, lbf_columns, locus);
        if (summaries) summaries->push_back(locus);
        if (result.failed) {
            unit.set(UnitState::FAILED, failure_code(result.failure),
                     std::string(result.failure) + " at sweep " + std::to_string(result.iterations));
        } else {
            unit.niter = result.iterations;
            unit.converged = result.converged;
            unit.n_cs = n_sets;
            unit.message = std::string("fit_status ") + result.status;
        }
    }
    return units;
}

} // namespace fmmr
