"""Run with python3 tests/output_open.py bin/qpgentools."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def expect_output_error(binary, command, args, suffix, inputs=()):
    # A directory at the exact destination reliably prevents opening for writing,
    # even when the test runs as root. All analysis inputs are deliberately absent,
    # except 'inputs' (empty files) for a command that checks them first.
    with TemporaryDirectory() as work:
        for name in inputs:
            (Path(work) / name).touch()
        prefix = Path(work) / "result"
        blocked = Path(str(prefix) + suffix)
        blocked.mkdir()
        result = subprocess.run(
            [binary, command, *args, "--out", str(prefix)],
            cwd=work, capture_output=True, text=True,
        )
        if result.returncode == 0 or f"Cannot open output file {blocked} for writing" not in result.stderr:
            raise AssertionError(f"{command} did not fail on {blocked.name}\n{result.stderr}")


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve(strict=True)
    genotype = ["--pgen-list", "missing.list"]
    region = [*genotype, "--pheno", "missing.pheno", "--region", "1:10-20"]
    paired = [*region, "--trait1", "X", "--trait2", "Y", "--susie", "--output-lbf", "--coloc", "--fmmr", "--mvsusie"]
    paired_inputs = ("missing.list", "missing.pheno")  # region-assoc-twotraits needs readable input files
    for suffix in (".assoc.tsv.gz", ".susie.cs.tsv.gz", ".susie.lbf.tsv.gz", ".susie.effects.tsv.gz",
                   ".coloc.tsv.gz",
                   ".coloc.snp.tsv.gz", ".fmmr.tsv.gz", ".fmmr.snp.tsv.gz", ".fmmr.cs.tsv.gz",
                   ".fmmr.components.tsv.gz", ".fmmr.lbf.tsv.gz", ".mvsusie.signals.tsv.gz",
                   ".mvsusie.prior.tsv.gz", ".mvsusie.cs.tsv.gz", ".mvsusie.snp.tsv.gz", ".mvsusie.lbf.tsv.gz",
                   ".mvsusie.patterns.tsv.gz",
                   ".status.tsv", ".locus.tsv"):
        expect_output_error(binary, "region-assoc-twotraits", paired, suffix, paired_inputs)
    expect_output_error(binary, "region-assoc-twotraits", [*paired, "--coloc-snp-suffix", ".custom"], ".custom", paired_inputs)
    expect_output_error(binary, "region-assoc-twotraits", [*paired, "--status-suffix", ".custom"], ".custom", paired_inputs)
    expect_output_error(binary, "region-assoc-twotraits", [*paired, "--mvsusie-patterns-suffix", ".custom"], ".custom", paired_inputs)

    for command, args, suffix in [
        ("region-assoc", [*region, "--traits", "X"], ".assoc.tsv.gz"),
        ("pair-assoc", [*genotype, "--pheno", "missing.pheno", "--pairs", "missing.pairs"], ""),
        ("pair-assoc-v0", ["--pgen", "g", "--psam", "s", "--pivar", "v", "--pheno", "p", "--pairs", "missing.pairs"], ""),
        ("pair-prs", [*genotype, "--pairs", "missing.pairs"], ".prs.tsv.gz"),
        ("rect-assoc", [*genotype, "--pheno", "missing.pheno", "--var-list", "missing.vars"], ""),
        ("match-prs-pheno", ["--prs", "missing.prs", "--pheno", "missing.pheno"], ".match.all.tsv.gz"),
        ("match-plp-geno", ["--bfile", "missing", "--plp", "missing.plp", "--var", "missing.var"], ".full.tsv.gz"),
        ("join-plp-geno", ["--bfile", "missing", "--plp", "missing.plp", "--var", "missing.var", "--id", "S1"], ""),
        ("geno2tsv", ["--bfile", "missing", "--var", "missing.var"], ""),
        ("pgen2tsv", ["--pfile", "missing", "--region", "1:10-20"], ""),
    ]:
        expect_output_error(binary, command, args, suffix)
