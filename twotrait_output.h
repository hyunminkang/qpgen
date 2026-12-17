#pragma once

// Output pieces shared by the methods of region-assoc-twotraits: the residual-mode
// vocabulary, the per-variant block of the SNP and credible-set tables, and the
// fixed-width LBF columns.

#include "assoc_utils.h"
#include "susie_utils.h"

#include <string>

namespace twotrait {

// Residual (co)variance of a fine-mapping model: re-estimated every sweep, or
// fixed at the total (co)variance of the adjusted traits.
enum class ResidualMode { estimate, total };
bool parse_residual_mode(const std::string& text, ResidualMode& mode);
const char* residual_mode_name(ResidualMode mode);
// Value of --<option>; error() naming the option when it is neither estimate nor total.
ResidualMode residual_mode_option(const char* option, const std::string& value);

// SD (n - 1) of each adjusted ALT genotype on the fitted samples, whether or not
// the design is standardized; 0 for an unusable column. An effect per genotype SD
// and trait SD times trait_sd / geno_sd is the effect per ALT allele.
Eigen::VectorXd geno_sd(const susie::SusieDesign& design);

// Per-variant block that ends the rows of the SNP and credible-set tables of
// mvSuSiE and FinemappingMR. k1, k2: suffixes of the marginal columns (trait1 and
// trait2, or x and y). Both start with a tab; write_variant_block ends the line.
std::string variant_block_header(const char* k1, const char* k2);
void write_variant_block(htsFile* fp, const genotype_chunk& genotypes, int j, int n_fit,
                         const slr_sumstat_t& first, const slr_sumstat_t& second, double geno_sd);

// "\tlbf.L1 ... \tlbf.L<L>": the LBF tables always have the requested number of
// columns, also when they are header-only.
std::string lbf_header(int L);

// %.12g, NA for NaN.
std::string number(double value);

} // namespace twotrait
