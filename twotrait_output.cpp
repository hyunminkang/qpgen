#include "twotrait_output.h"

#include "qpgen_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace twotrait {

bool parse_residual_mode(const std::string& text, ResidualMode& mode) {
    if (text == "estimate") mode = ResidualMode::estimate;
    else if (text == "total") mode = ResidualMode::total;
    else return false;
    return true;
}

const char* residual_mode_name(ResidualMode mode) {
    return mode == ResidualMode::estimate ? "estimate" : "total";
}

ResidualMode residual_mode_option(const char* option, const std::string& value) {
    ResidualMode mode = ResidualMode::total;
    if (!parse_residual_mode(value, mode))
        error("--%s must be estimate or total (got '%s')", option, value.c_str());
    return mode;
}

Eigen::VectorXd geno_sd(const susie::SusieDesign& design) {
    if (design.standardized()) return design.col_scale();
    return (design.xtx() / std::max(1.0, design.n() - 1.0)).sqrt().matrix();
}

std::string variant_block_header(const char* k1, const char* k2) {
    std::string header = "\tREF\tALT\tALT_AF\tMAF\tALT_AC\tAN\tn_genotyped\tn_fit";
    for (const char* k : {k1, k2})
        for (const char* stat : {"beta", "se", "log10p"})
            header += std::string("\tmarginal_") + stat + "_" + k;
    return header + "\tgeno_sd";
}

void write_variant_block(htsFile* fp, const genotype_chunk& genotypes, int j, int n_fit,
                         const slr_sumstat_t& first, const slr_sumstat_t& second, double geno_sd) {
    const auto& counts = genotypes.var_cnts[j];
    const auto& variant = genotypes.v_cpra[j];
    const double af = counts.ac / static_cast<double>(counts.an);
    hprintf(fp, "\t%s\t%s\t%.12g\t%.12g\t%.12g\t%d\t%d\t%d"
                "\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\n",
            variant.ref.c_str(), variant.alts.c_str(), af, std::min(af, 1.0-af), counts.ac,
            counts.an, counts.an / 2, n_fit, first.beta, first.se, first.log10p,
            second.beta, second.se, second.log10p, geno_sd);
}

std::string lbf_header(int L) {
    return susie::lbf_header(L);
}

std::string number(double value) {
    if (std::isnan(value)) return "NA";
    char buffer[40];
    std::snprintf(buffer, sizeof(buffer), "%.12g", value);
    return buffer;
}

} // namespace twotrait
