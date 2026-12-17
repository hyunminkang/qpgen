"""Option validation of region-assoc-twotraits. Run with python3 tests/validation.py bin/qpgentools.

Every check on option values runs before any output file is opened, so the input
files only have to exist (they are empty): a directory sits at the path of the
association output, and a command line that passes validation stops at "Cannot
open output file".
- invalid value: non-zero exit, the message names the option, no output was opened
- option given without the method that uses it: a warning, and validation passes;
  with --strict an error before any output is opened
- input file that cannot be read: an error naming the option, no output was opened
- option that is used: no warning about ignored options
"""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

INPUTS = ["in.list", "in.pheno"]  # empty files
BASE = ["--pgen-list", "in.list", "--pheno", "in.pheno", "--trait1", "X", "--trait2", "Y"]
REGION = ["--region", "1:10-20"]
OPENED = "Cannot open output file"
IGNORED = "will be ignored"

# (arguments, text expected in the error message)
INVALID = [
    (["--region", "1:abc-def"], "--region must be CHROM:BEG-END"),
    (["--region", "1:6000-1"], "--region must be CHROM:BEG-END"),
    (["--region", "1:0-10"], "--region must be CHROM:BEG-END"),
    (["--region", "1:5"], "--region must be CHROM:BEG-END"),
    (["--region", "1:5-"], "--region must be CHROM:BEG-END"),
    (["--region", "chr1"], "--region must be CHROM:BEG-END"),
    (["--region", "1:1-99999999999"], "--region must be CHROM:BEG-END"),
    # the region parser splits at the first colon
    (["--region", "HLA:A:5-10"], "--region must be CHROM:BEG-END"),
    (["--region", " 1:1-5"], "--region must be CHROM:BEG-END"),
    ([*REGION, "--pheno-format", "bogus"], "--pheno-format must be"),
    ([*REGION, "--cov-format", "bogus"], "--cov-format must be"),
    # integers out of the 32-bit range (the option parser would wrap them)
    ([*REGION, "--susie", "--max-finemap-vars", "4294967297"], "--max-finemap-vars 4294967297 is out of the range"),
    ([*REGION, "--susie", "--susie-L", "99999999999"], "--susie-L 99999999999 is out of the range"),
    ([*REGION, "--fmmr", "--fmmr-samples", "99999999999"], "--fmmr-samples 99999999999 is out of the range"),
    ([*REGION, "--threads", "-99999999999"], "--threads -99999999999 is out of the range"),
    ([*REGION, "--min-af", "0.9", "--max-af", "0.1"], "--min-af"),
    ([*REGION, "--min-af", "-1"], "--min-af"),
    ([*REGION, "--max-af", "2"], "--max-af"),
    ([*REGION, "--min-ac", "50", "--max-ac", "10"], "--min-ac"),
    ([*REGION, "--min-ac", "-1"], "--min-ac"),
    ([*REGION, "--icol-pivar-idx", "0"], "--icol-pivar-idx"),
    ([*REGION, "--jump-thres-bp", "-5"], "--jump-thres-bp"),
    ([*REGION, "--max-cat-levels", "1"], "--max-cat-levels"),
    ([*REGION, "--max-allowed-vars", "0"], "--max-allowed-vars"),
    ([*REGION, "--max-finemap-vars", "0"], "--max-finemap-vars"),
    ([*REGION, "--threads", "-1"], "--threads"),
    ([*REGION, "--susie", "--susie-L", "0"], "--susie-L"),
    ([*REGION, "--mvsusie", "--susie-L", "0"], "--susie-L"),
    ([*REGION, "--susie", "--susie-coverage", "1.5"], "--susie-coverage"),
    ([*REGION, "--susie", "--susie-coverage", "0"], "--susie-coverage"),
    ([*REGION, "--susie", "--susie-coverage", "-0.5"], "--susie-coverage"),
    ([*REGION, "--fmmr", "--susie-coverage", "0"], "--susie-coverage"),
    ([*REGION, "--mvsusie", "--susie-coverage", "2"], "--susie-coverage"),
    ([*REGION, "--susie", "--susie-min-abs-corr", "7"], "--susie-min-abs-corr"),
    ([*REGION, "--susie", "--susie-min-abs-corr", "-0.1"], "--susie-min-abs-corr"),
    ([*REGION, "--fmmr", "--susie-min-abs-corr", "2"], "--susie-min-abs-corr"),
    ([*REGION, "--mvsusie", "--susie-min-abs-corr", "2"], "--susie-min-abs-corr"),
    ([*REGION, "--susie", "--susie-max-iter", "0"], "--susie-max-iter"),
    # the SuSiE fits also run for the mvSuSiE start
    ([*REGION, "--mvsusie", "--susie-max-iter", "0"], "--susie-max-iter"),
    ([*REGION, "--susie", "--susie-tol", "-1"], "--susie-tol"),
    ([*REGION, "--susie", "--susie-tol", "0"], "--susie-tol"),
    ([*REGION, "--mvsusie", "--susie-tol", "0"], "--susie-tol"),
    ([*REGION, "--susie", "--susie-residual", "fixed"], "--susie-residual"),
    ([*REGION, "--coloc"], "--coloc requires --susie"),
    ([*REGION, "--susie", "--coloc", "--coloc-p1", "0"], "--coloc-p1"),
    ([*REGION, "--susie", "--coloc", "--coloc-p2", "1"], "--coloc-p2"),
    ([*REGION, "--susie", "--coloc", "--coloc-p12", "-1"], "--coloc-p12"),
    ([*REGION, "--susie", "--coloc", "--coloc-p1", "0.6", "--coloc-p2", "0.6"], "--coloc-p1 + --coloc-p2 + --coloc-p12"),
    ([*REGION, "--susie", "--coloc", "--coloc-abf", "sometimes"], "--coloc-abf"),
    ([*REGION, "--susie", "--coloc", "--coloc-abf-prior-sd", "0"], "--coloc-abf-prior-sd"),
    ([*REGION, "--mvsusie", "--mvsusie-max-iter", "0"], "--mvsusie-max-iter"),
    ([*REGION, "--mvsusie", "--mvsusie-residual", "plugin"], "--mvsusie-residual"),
    ([*REGION, "--mvsusie", "--mvsusie-start", "warm"], "--mvsusie-start"),
    ([*REGION, "--mvsusie", "--mvsusie-pip-min-lbf", "-1"], "--mvsusie-pip-min-lbf"),
    ([*REGION, "--mvsusie", "--mvsusie-residual-corr", "1"], "--mvsusie-residual-corr"),
    ([*REGION, "--mvsusie", "--mvsusie-residual-var", "0.5"], "--mvsusie-residual-var"),
    ([*REGION, "--mvsusie", "--mvsusie-prior", "coloc", "--coloc-p12", "0"], "--coloc-p12"),
    ([*REGION, "--mvsusie-prior", "canonical"], "require --mvsusie"),
    ([*REGION, "--mvsusie-residual-corr", "0.1"], "require --mvsusie"),
    ([*REGION, "--fmmr", "--fmmr-Lx", "0"], "--fmmr-Lx"),
    ([*REGION, "--fmmr", "--fmmr-Ly", "0"], "--fmmr-Ly"),
    ([*REGION, "--fmmr", "--fmmr-max-iter", "0"], "--fmmr-max-iter"),
    ([*REGION, "--fmmr", "--fmmr-tol", "0"], "--fmmr-tol"),
    ([*REGION, "--fmmr", "--fmmr-samples", "1"], "--fmmr-samples"),
    ([*REGION, "--fmmr", "--fmmr-seed", "-1"], "--fmmr-seed"),
    ([*REGION, "--fmmr", "--fmmr-direction", "sideways"], "--fmmr-direction"),
    ([*REGION, "--fmmr", "--fmmr-start", "susie"], "--fmmr-start"),
    ([*REGION, "--fmmr", "--fmmr-start", "both", "--fmmr-both-on-disagree", "keep"], "--fmmr-both-on-disagree must be mask or resolve"),
    # checked also when the start makes the option an ignored one
    ([*REGION, "--fmmr", "--fmmr-both-on-disagree", "keep"], "--fmmr-both-on-disagree must be mask or resolve"),
    # the option this one replaced is unknown, not an alias
    ([*REGION, "--fmmr", "--fmmr-start", "both", "--fmmr-keep-disagree"], "Command line parameter --fmmr-keep-disagree"),
    ([*REGION, "--fmmr", "--fmmr-se", "robust"], "--fmmr-se"),
    ([*REGION, "--fmmr", "--fmmr-residual", "susie"], "--fmmr-residual"),
    ([*REGION, "--fmmr", "--fmmr-rho", "1"], "--fmmr-rho"),
    ([*REGION, "--fmmr", "--fmmr-gamma-tol", "-1"], "--fmmr-gamma-tol"),
    ([*REGION, "--fmmr", "--fmmr-min-exposure-z", "-1"], "--fmmr-min-exposure-z"),
    ([*REGION, "--fmmr", "--fmmr-residual", "estimate", "--fmmr-rho", "0.2"], "--fmmr-rho cannot be used"),
    # cross-method options
    ([*REGION, "--susie", "--compare-preset", "matched"], "--compare-preset must be none or harmonised"),
    ([*REGION, "--susie", "--residual-variance", "susie"], "--residual-variance must be method, estimate or total"),
    ([*REGION, "--fmmr", "--residual-variance", "estimate", "--fmmr-rho", "0.2"], "(set by --residual-variance)"),
    ([*REGION, "--mvsusie", "--compare-preset", "harmonised", "--coloc-p12", "0"], "--coloc-p12"),
    ([*REGION, "--locus-suffix", ".status.tsv"], "Output files collide"),
    # two outputs under one name
    ([*REGION, "--susie", "--coloc", "--coloc-suffix", ".x", "--coloc-snp-suffix", ".x"], "Output files collide"),
    ([*REGION, "--susie", "--susie-cs-suffix", ".assoc.tsv.gz"], "Output files collide"),
    ([*REGION, "--status-suffix", ".assoc.tsv.gz"], "Output files collide"),
    ([*REGION, "--fmmr", "--assoc-suffix", ".fmmr.tsv.gz"], "Output files collide"),
    ([*REGION, "--mvsusie", "--mvsusie-patterns-suffix", ".mvsusie.signals.tsv.gz"], "Output files collide"),
    ([*REGION, "--mvsusie", "--assoc-suffix", ".mvsusie.patterns.tsv.gz"], "Output files collide"),
    # rejected by the option parser itself
    ([*REGION, "--susie", "--susie-tol", "nan"], "--susie-tol"),
    ([*REGION, "--susie", "--susie-L", "ten"], "--susie-L"),
]

# (arguments, input file that is absent or None, text expected in the error message)
UNREADABLE = [
    ([], "in.pheno", "Cannot read the input file of --pheno: in.pheno"),
    ([], "in.list", "Cannot read the input file of --pgen-list: in.list"),
    (["--cov", "nope.cov"], None, "Cannot read the input file of --cov: nope.cov"),
    (["--sample", "nope.ids"], None, "Cannot read the input file of --sample: nope.ids"),
    (["--pred", "nope.list"], None, "Cannot read the input file of --pred: nope.list"),
    (["--loco1", "nope1.loco", "--loco2", "nope2.loco"], None, "Cannot read the input file of --loco1: nope1.loco"),
    (["--susie", "--fmmr", "--cov", "."], None, "Cannot read the input file of --cov: ."),
]

# (arguments, text expected in the warning)
IGNORED_CASES = [
    (["--fmmr-rho", "0.1"], "--fmmr-rho given without --fmmr"),
    (["--fmmr-Lx", "10", "--fmmr-seed", "1"], "--fmmr-Lx, --fmmr-seed given without --fmmr"),
    (["--mvsusie-max-iter", "5"], "--mvsusie-max-iter given without --mvsusie"),
    (["--mvsusie-start", "both"], "--mvsusie-start given without --mvsusie"),
    (["--mvsusie-patterns-suffix", ".x"], "--mvsusie-patterns-suffix given without --mvsusie"),
    # an option set to its default value is still an option that was given
    (["--coloc-p1", "1e-4"], "--coloc-p1 given without --coloc or --mvsusie-prior coloc"),
    (["--mvsusie", "--coloc-p12", "1e-5"], "--coloc-p12 given without --coloc or --mvsusie-prior coloc"),
    (["--susie", "--coloc-abf", "always"], "--coloc-abf given without --coloc"),
    (["--coloc-abf-prior-sd", "0.2"], "--coloc-abf-prior-sd given without --coloc"),
    (["--coloc-suffix", ".x"], "--coloc-suffix given without --coloc"),
    (["--fmmr", "--susie-max-iter", "50"], "--susie-max-iter given without --susie"),
    (["--mvsusie", "--mvsusie-start", "default", "--susie-residual", "total"], "--susie-residual given without --susie"),
    (["--fmmr", "--susie-no-standardize"], "--susie-no-standardize given without --susie"),
    (["--fmmr", "--susie-tol", "1e-3"], "--susie-tol given without --susie or --mvsusie"),
    (["--fmmr", "--susie-L", "5"], "--susie-L given without --susie or --mvsusie"),
    (["--susie-coverage", "0.9"], "--susie-coverage given without --susie, --mvsusie or --fmmr"),
    (["--max-finemap-vars", "100"], "--max-finemap-vars given without --susie, --mvsusie or --fmmr"),
    (["--output-lbf"], "--output-lbf requires --susie, --mvsusie or --fmmr"),
    (["--susie-cs-suffix", ".x"], "--susie-cs-suffix given without --susie"),
    (["--susie", "--susie-lbf-suffix", ".x"], "--susie-lbf-suffix given without --output-lbf"),
    (["--compare-preset", "harmonised"], "--compare-preset given without --susie, --mvsusie or --fmmr"),
    (["--residual-variance", "total"], "--residual-variance given without --susie, --mvsusie or --fmmr"),
    (["--fmmr", "--fmmr-start", "ratio", "--fmmr-both-on-disagree", "resolve"], "--fmmr-both-on-disagree has no effect without --fmmr-start both"),
    # the default start is one start (reference), and the default value is still an option that was given
    (["--fmmr", "--fmmr-both-on-disagree", "mask"], "--fmmr-both-on-disagree has no effect without --fmmr-start both"),
    (["--fmmr-both-on-disagree", "resolve"], "--fmmr-both-on-disagree given without --fmmr"),
    (["--fmmr", "--fmmr-residual", "estimate", "--fmmr-se", "standard"], "--fmmr-se standard is ignored"),
    # --fmmr-robust: an ignored option without --fmmr; an explicit start still decides
    # whether --fmmr-both-on-disagree applies
    (["--fmmr-robust"], "--fmmr-robust given without --fmmr"),
    (["--susie", "--fmmr-robust", "--fmmr-se", "auto"], "--fmmr-se, --fmmr-robust given without --fmmr"),
    (["--fmmr", "--fmmr-robust", "--fmmr-start", "ratio", "--fmmr-both-on-disagree", "resolve"], "--fmmr-both-on-disagree has no effect without --fmmr-start both"),
    (["--fmmr", "--fmmr-robust", "--fmmr-residual", "estimate", "--fmmr-se", "standard"], "--fmmr-se standard is ignored"),
]

# options that are used: no warning
USED = [
    ["--susie", "--coloc", "--mvsusie", "--fmmr", "--output-lbf"],
    [],
    # the mvSuSiE start runs the SuSiE fits with the --susie-* settings
    ["--mvsusie", "--susie-max-iter", "50", "--susie-residual", "total", "--susie-no-standardize"],
    ["--mvsusie", "--mvsusie-start", "default", "--susie-L", "5", "--susie-tol", "1e-3", "--susie-coverage", "0.9"],
    ["--mvsusie", "--mvsusie-prior", "coloc", "--coloc-p1", "1e-3"],
    ["--mvsusie", "--mvsusie-patterns-suffix", ".x", "--strict"],
    ["--fmmr", "--susie-coverage", "0.9", "--susie-min-abs-corr", "0.6", "--max-finemap-vars", "100"],
    ["--susie", "--coloc", "--coloc-abf", "never", "--coloc-suffix", ".x", "--susie-cs-suffix", ".y"],
    ["--susie", "--output-lbf", "--susie-lbf-suffix", ".x", "--strict"],
    # the preset and the umbrella option set options of methods that are off without a warning
    ["--susie", "--compare-preset", "harmonised", "--strict"],
    ["--fmmr", "--residual-variance", "estimate", "--strict"],
    ["--susie", "--mvsusie", "--fmmr", "--compare-preset", "harmonised", "--residual-variance", "method", "--susie-tol", "1e-3"],
    # fixed mvSuSiE values take the place of a mode set by --residual-variance
    ["--mvsusie", "--residual-variance", "estimate", "--mvsusie-residual-corr", "0.2"],
    ["--locus-suffix", ".x"],
    ["--fmmr", "--fmmr-start", "both", "--fmmr-both-on-disagree", "resolve", "--strict"],
    ["--fmmr", "--fmmr-start", "both", "--fmmr-both-on-disagree", "mask", "--strict"],
    # --fmmr-robust sets the start to both, so --fmmr-both-on-disagree applies
    ["--fmmr", "--fmmr-robust", "--strict"],
    ["--fmmr", "--fmmr-robust", "--fmmr-both-on-disagree", "resolve", "--strict"],
    ["--fmmr", "--fmmr-robust", "--fmmr-max-iter", "500", "--fmmr-se", "conservative", "--compare-preset", "harmonised", "--strict"],
    # standard is the default SE: with --fmmr-residual estimate only an explicit one is an ignored option
    ["--fmmr", "--fmmr-residual", "estimate", "--strict"],
    ["--fmmr", "--fmmr-robust", "--fmmr-residual", "estimate", "--strict"],
    ["--fmmr", "--residual-variance", "estimate", "--compare-preset", "harmonised", "--strict"],
]


def run(binary, args, absent=None):
    with TemporaryDirectory() as work:
        prefix = Path(work) / "result"
        Path(str(prefix) + ".assoc.tsv.gz").mkdir()
        for name in INPUTS:
            if name != absent:
                (Path(work) / name).touch()
        result = subprocess.run([binary, "region-assoc-twotraits", *BASE, *args, "--out", str(prefix)],
                                cwd=work, capture_output=True, text=True)
        left = sorted(p.name for p in Path(work).iterdir() if p.name not in ("result.assoc.tsv.gz", *INPUTS))
        return result.returncode, result.stdout + result.stderr, left


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve(strict=True)
    failures = []

    def expect(condition, args, what, text):
        if not condition:
            failures.append(f"{' '.join(args)}: {what}\n{text[-600:]}")

    for args, message in INVALID:
        code, text, left = run(binary, args)
        expect(code != 0, args, "exit status 0", text)
        expect(message in text, args, f"message lacks '{message}'", text)
        expect(OPENED not in text and not left, args, "an output file was opened", text)
    for args, absent, message in UNREADABLE:
        args = [*REGION, *args]
        code, text, left = run(binary, args, absent)
        expect(code == 1, args, f"exit status {code}, expected 1", text)
        expect(message in text, args, f"message lacks '{message}'", text)
        expect(OPENED not in text and not left, args, "an output file was opened", text)
    for args, message in IGNORED_CASES:
        args = [*REGION, *args]
        code, text, left = run(binary, args)
        expect(message in text, args, f"warning lacks '{message}'", text)
        expect(OPENED in text, args, "validation did not pass with a warning", text)
        code, text, left = run(binary, [*args, "--strict"])
        expect(code != 0 and message in text and "--strict:" in text, args, "no error with --strict", text)
        expect(OPENED not in text and not left, args, "an output file was opened with --strict", text)
    for args in USED:
        args = [*REGION, *args]
        code, text, left = run(binary, args)
        expect(IGNORED not in text and "has no effect" not in text, args, "unexpected warning about an ignored option", text)
        expect(OPENED in text, args, "validation did not pass", text)

    n = len(INVALID) + len(UNREADABLE) + 2 * len(IGNORED_CASES) + len(USED)
    for failure in failures:
        print("FAIL", failure)
    print(f"validation: {n} command lines, {len(failures)} failed checks")
    sys.exit(1 if failures else 0)
