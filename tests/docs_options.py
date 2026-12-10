"""Documentation of region-assoc-twotraits against the binary and the golden headers.
Run with python3 tests/docs_options.py bin/qpgentools.

docs/tools/region_assoc_twotraits.md, section "## Option reference":
- every option printed by "region-assoc-twotraits --help" has a table row, with the
  default printed by --help ("not set" for an empty default, "off" for a flag;
  numbers compare as numbers, other values as text) and a description
- every option in the tables is printed by --help, and none is listed twice
Defaults restated elsewhere:
- the table under "### Defaults and `--fmmr-robust`": the default of each option is
  the one --help prints, and the options and values of the last column are those in
  the --help text of --fmmr-robust
- the table under "### `--compare-preset harmonised`": the options and preset values
  are those in the --help text of --compare-preset, and the "Default" column
  ("same" = the preset value) is the default --help prints (for an option with an
  empty default in the brackets, the value its --help text marks "(default")
Section "## Output columns", one "### `<suffix>`" heading per output file:
- every column of every header in tests/golden/headers/ is in the first cell of a
  table row under the heading of its file, and every column listed there is in one
  of that file's golden headers. Per-trait and per-slot columns are written
  generically: BETA.<trait>, lbf.L<k>, p_pattern.<name>. Every row has a description.
- every column of "### Variant block (shared columns)" (name_* stands for the
  per-trait suffixes) is in the golden header of each of the four files that end
  with the block
- the default of every --*-suffix option has a heading and a golden header
Not checked: the wording of the descriptions, defaults quoted in running text, and
an output file that has neither a golden header nor a heading (schema.R compares
the files a run writes with the golden headers).
"""

from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DOC = HERE.parent / "docs" / "tools" / "region_assoc_twotraits.md"
GOLDEN = HERE / "golden" / "headers"

failures = []
HELP_TEXT = {}  # option -> description printed by --help


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (f": {detail}" if detail and not ok else ""))
    if not ok:
        failures.append(name)


def section(text, title):
    """Lines of the '## title' section, up to the next '## ' heading."""
    lines = text.splitlines()
    try:
        start = next(i for i, line in enumerate(lines) if line.strip() == "## " + title)
    except StopIteration:
        return None
    end = next((i for i in range(start + 1, len(lines)) if lines[i].startswith("## ")), len(lines))
    return lines[start + 1:end]


def table_rows(lines):
    """Cells of the body rows of every markdown table in lines."""
    rows = []
    for line in lines:
        s = line.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if all(re.fullmatch(r":?-+:?", c) for c in cells):
            continue  # separator
        rows.append(cells)
    return rows


def help_options(binary):
    out = subprocess.run([binary, "region-assoc-twotraits", "--help"], capture_output=True, text=True)
    text = out.stdout + out.stderr
    opts = {}
    for line in text.splitlines():
        m = re.match(r"^\s+(--\S+)\s+\[(\w+): ?(.*?)\]\s+:(.*)$", line)
        if m:
            opts[m.group(1)] = (m.group(2), m.group(3))
            HELP_TEXT[m.group(1)] = m.group(4).strip()
    return opts


def same_value(a, b):
    a, b = a.replace("`", "").strip(), b.replace("`", "").strip()
    try:
        x, y = float(a), float(b)
    except ValueError:
        return a == b
    return x == y or abs(x - y) <= 1e-12 * max(abs(x), abs(y))


def subsection(lines, title):
    """Lines of the '### title' subsection, up to the next heading."""
    try:
        start = next(i for i, line in enumerate(lines) if line.strip() == "### " + title)
    except StopIteration:
        return None
    end = next((i for i in range(start + 1, len(lines)) if lines[i].startswith("#")), len(lines))
    return lines[start + 1:end]


OPTION = r"--[A-Za-z0-9][A-Za-z0-9-]*"


def check_robust_table(text, opts):
    """Defaults and robust values of the '--fmmr-robust' table against --help."""
    lines = subsection(text.splitlines(), "Defaults and `--fmmr-robust`")
    check("robust.section", lines is not None, "no '### Defaults and `--fmmr-robust`' subsection")
    in_help = dict(re.findall(rf"({OPTION}) ([^\s,;]+)", HELP_TEXT.get("--fmmr-robust", "")))
    check("robust.help_parsed", len(in_help) >= 1, "no '--option value' in the --help text of --fmmr-robust")
    seen = set()
    for cells in table_rows(lines or []):
        names = re.findall(rf"`({OPTION})`", cells[0])
        if len(names) != 1 or len(cells) < 3:
            continue
        name = names[0]
        seen.add(name)
        default = re.sub(r"\s*\(.*\)\s*$", "", cells[1])
        kind, value = opts.get(name, ("", None))
        check(f"robust.default {name}", value is not None and same_value(value, default),
              f"--help [{kind}: {value}], table '{cells[1]}'")
        check(f"robust.value {name}", name in in_help and same_value(in_help[name], cells[2]),
              f"--help text of --fmmr-robust '{in_help.get(name)}', table '{cells[2]}'")
    check("robust.all_listed", seen == set(in_help),
          "table and --help text differ: " + ", ".join(sorted(seen ^ set(in_help))))


def check_preset_table(text, opts):
    """Preset values and defaults of the '--compare-preset harmonised' table against --help."""
    lines = subsection(text.splitlines(), "`--compare-preset harmonised`")
    check("preset.section", lines is not None, "no '### `--compare-preset harmonised`' subsection")
    in_help = {}
    m = re.search(r"\((--.*?)\)\.", HELP_TEXT.get("--compare-preset", ""))
    for group in (m.group(1).split(";") if m else []):
        names = re.findall(OPTION, group)
        for name in names:
            in_help[name] = group.split()[-1]
    check("preset.help_parsed", len(in_help) >= 1, "no option list in the --help text of --compare-preset")
    seen = set()
    for cells in table_rows(lines or []):
        names = re.findall(rf"`({OPTION})`", cells[0])
        if not names or len(cells) < 3:
            continue
        values = [v.strip() for v in cells[1].split(",")]
        if len(values) == 1:
            values *= len(names)
        defaults = [v.strip() for v in cells[2].split(",")]
        if len(defaults) == 1:
            defaults *= len(names)
        if len(values) != len(names) or len(defaults) != len(names):
            check(f"preset.row {cells[0]}", False, "one value, or one per option, expected")
            continue
        for name, value, default in zip(names, values, defaults):
            seen.add(name)
            check(f"preset.value {name}", name in in_help and same_value(in_help[name], value),
                  f"--help text of --compare-preset '{in_help.get(name)}', table '{value}'")
            kind, help_default = opts.get(name, ("", None))
            if default == "same":
                default = value
            if help_default == "":  # no default in the brackets: --help names it as "<value> (default"
                ok = (default.replace("`", "") + " (default") in HELP_TEXT.get(name, "")
            else:
                ok = help_default is not None and same_value(help_default, default)
            check(f"preset.default {name}", ok, f"--help [{kind}: {help_default}], table '{default}'")
    check("preset.all_listed", seen == set(in_help),
          "table and --help text differ: " + ", ".join(sorted(seen ^ set(in_help))))


def same_default(kind, help_value, doc_value):
    doc_value = doc_value.replace("`", "").strip()
    if kind == "FLG":
        return doc_value.lower() == help_value.lower()
    if help_value == "":
        return doc_value.startswith("not set")
    if kind in ("INT", "FLT"):
        try:
            a, b = float(help_value), float(doc_value)
        except ValueError:
            return False
        return a == b or abs(a - b) <= 1e-12 * max(abs(a), abs(b))
    return doc_value == help_value


def generic(column, stem):
    column = column.lstrip("#")
    if re.fullmatch(r"lbf\.L\d+", column):
        return "lbf.L<k>"
    if column.startswith("p_pattern."):
        return "p_pattern.<name>"
    if stem == "assoc":
        column = re.sub(r"^(BETA|SE|TSTAT|ZSTAT|LOG10P)\..+$", r"\1.<trait>", column)
    return column


# the files that end with the variant block, and the suffixes that stand for name_*
BLOCK_FILES = {"fmmr.snp": ("x", "y"), "fmmr.cs": ("x", "y"),
               "mvsusie.snp": ("trait1", "trait2"), "mvsusie.cs": ("trait1", "trait2")}


def golden_suffix(stem, headings):
    # assoc.score and mvsusie.signals.coloc-prior are variants of one file; the
    # extension is that of the documented heading (plain .tsv or .tsv.gz)
    base = re.sub(r"\.(score|coloc-prior)$", "", stem)
    for suffix in ("." + base + ".tsv", "." + base + ".tsv.gz"):
        if suffix in headings:
            return base, suffix
    return base, "." + base + ".tsv.gz"


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: python3 tests/docs_options.py bin/qpgentools")
    binary = sys.argv[1]
    text = DOC.read_text()

    # ---- options --------------------------------------------------------------
    opts = help_options(binary)
    check("help.parsed", len(opts) > 50, f"{len(opts)} options parsed from --help")
    lines = section(text, "Option reference")
    check("docs.option_section", lines is not None, "no '## Option reference' section")
    documented = {}
    for cells in table_rows(lines or []):
        m = re.fullmatch(r"`(--[^`\s]+)`", cells[0])
        if not m or len(cells) < 2:
            continue
        name = m.group(1)
        check(f"option.once {name}", name not in documented, "listed twice")
        documented[name] = cells[1]
        check(f"option.described {name}", len(cells) >= 3 and len(cells[-1]) > 0, "empty description")
    for name, (kind, value) in opts.items():
        if name not in documented:
            check(f"option.documented {name}", False, "missing from the option table")
            continue
        check(f"option.default {name}", same_default(kind, value, documented[name]),
              f"--help [{kind}: {value}], docs '{documented[name]}'")
    for name in documented:
        check(f"option.in_help {name}", name in opts, "in the docs but not in --help")
    check_robust_table(text, opts)
    check_preset_table(text, opts)

    # ---- output columns -------------------------------------------------------
    lines = section(text, "Output columns")
    check("docs.column_section", lines is not None, "no '## Output columns' section")
    by_suffix, current, block = {}, None, None
    for line in lines or []:
        if line.strip() == "### Variant block (shared columns)":
            current, block = None, set()
            continue
        if block is not None and current is None and not line.startswith("### "):
            for cells in table_rows([line]):
                block.update(re.findall(r"`([^`]+)`", cells[0]))
            continue
        m = re.match(r"^### `(\.[^`]+)`\s*$", line)
        if m:
            current = m.group(1)
            check(f"columns.heading_once {current}", current not in by_suffix, "heading repeated")
            by_suffix[current] = set()
            continue
        if line.startswith("### "):
            current = None
            continue
        if current is None:
            continue
        for cells in table_rows([line]):
            names = re.findall(r"`([^`]+)`", cells[0])
            by_suffix[current].update(names)
            if names and cells[0] != "Column":
                check(f"columns.described {current} {names[0]}", len(cells) >= 2 and len(cells[-1]) > 0,
                      "empty description")
    golden = {}
    files = sorted(GOLDEN.glob("*.txt"))
    check("golden.found", len(files) > 0, f"no headers in {GOLDEN}")
    for path in files:
        stem = path.name[:-len(".txt")]
        base, suffix = golden_suffix(stem, by_suffix)
        columns = [generic(c, base) for c in path.read_text().rstrip("\n").split("\t")]
        if stem in BLOCK_FILES:
            expected = set()
            for name in block or ():
                expected.update([name[:-1] + s for s in BLOCK_FILES[stem]] if name.endswith("_*") else [name])
            absent = sorted(expected - set(columns))
            check(f"columns.variant_block {path.name}", block is not None and len(expected) > 0 and not absent,
                  "in the variant block table but not in the header: " + ", ".join(absent))
        golden.setdefault(suffix, set()).update(columns)
        if suffix not in by_suffix:
            check(f"columns.file {suffix}", False, f"no '### `{suffix}`' table for {path.name}")
            continue
        missing = [c for c in columns if c not in by_suffix[suffix]]
        check(f"columns.documented {path.name}", not missing, "not in the docs: " + ", ".join(missing))
    for suffix, names in by_suffix.items():
        if suffix not in golden:
            check(f"columns.file_has_header {suffix}", False, "documented file without a golden header")
            continue
        extra = sorted(names - golden[suffix])
        check(f"columns.in_header {suffix}", not extra, "documented but not in the header: " + ", ".join(extra))

    # every --*-suffix option names a documented file with a golden header
    for name, (kind, value) in opts.items():
        if name.endswith("-suffix"):
            check(f"suffix.heading {name}", value in by_suffix, f"no '### `{value}`' table for the default of {name}")
            check(f"suffix.golden {name}", value in golden, f"no golden header for the default of {name} ({value})")

    print(f"docs_options: {len(failures)} failed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
