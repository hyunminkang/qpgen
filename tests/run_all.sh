#!/usr/bin/env bash
# Runs every tests/*.py and tests/*.R against one binary, one at a time.
#   tests/run_all.sh bin/qpgentools [--reference] [--fmmr-ref DIR] [--rlib PATHS] [NAME ...]
# --reference  also run the comparisons with R packages; a skipped test then fails
# --fmmr-ref   finemappingMR checkout for tests/fmmr_overlap.R (or QPGEN_FMMR_REF)
# --rlib       colon-separated R library paths searched first (or QPGEN_TEST_RLIB)
# NAME         run only tests whose file name contains NAME
# Per test: PASS, SKIP (exit 77: a tool or package is missing) or FAIL. Known
# defects are expected failures listed in the XFAIL vector at the top of each R
# test; they are printed as 'XFAIL' and do not fail the run. Exit 1 if any test failed,
# 2 on a usage error or when NAME matches no test.
set -u
usage() { sed -n '2,11p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
[ $# -ge 1 ] || usage
case "$1" in -h|--help) usage ;; esac
exe=$1; shift
[ -x "$exe" ] || { echo "not an executable: $exe" >&2; exit 2; }
exe=$(cd "$(dirname "$exe")" && pwd)/$(basename "$exe")
reference=0
names=()
while [ $# -gt 0 ]; do
    case "$1" in
        --reference) reference=1 ;;
        --fmmr-ref) export QPGEN_FMMR_REF=$2; shift ;;
        --rlib) export QPGEN_TEST_RLIB=$2; shift ;;
        -h|--help) usage ;;
        -*) echo "unknown option $1" >&2; exit 2 ;;
        *) names+=("$1") ;;
    esac
    shift
done
here=$(cd "$(dirname "$0")" && pwd)
logs=$(mktemp -d "${TMPDIR:-/tmp}/qpgen-tests.XXXXXX")
n_pass=0; n_skip=0; n_fail=0; n_xfail=0
failed=""
for t in "$here"/*.py "$here"/*.R; do
    [ -f "$t" ] || continue
    name=$(basename "$t")
    if [ ${#names[@]} -gt 0 ]; then
        hit=0
        for want in "${names[@]}"; do case "$name" in *"$want"*) hit=1 ;; esac; done
        [ $hit = 1 ] || continue
    fi
    log=$logs/$name.log
    case "$name" in
        *.py) runner=python3; cmd=(python3 "$t" "$exe") ;;
        *.R)  runner=Rscript; cmd=(Rscript --vanilla "$t" "$exe")
              [ $reference = 1 ] && cmd+=(--reference) ;;
    esac
    start=$(date +%s)
    if command -v "$runner" > /dev/null; then
        "${cmd[@]}" > "$log" 2>&1
        status=$?
    else
        echo "SKIP: $runner is not on PATH" > "$log"
        status=77
    fi
    secs=$(( $(date +%s) - start ))
    nx=$(grep -c '^XFAIL ' "$log")
    n_xfail=$((n_xfail + nx))
    note=""
    [ "$nx" -gt 0 ] && note=", $nx expected failures"
    if [ $status = 0 ]; then
        result=PASS; n_pass=$((n_pass + 1))
    elif [ $status = 77 ] && [ $reference = 0 ]; then
        result=SKIP; n_skip=$((n_skip + 1)); note="$note, $(grep -m1 '^SKIP' "$log")"
    else
        result=FAIL; n_fail=$((n_fail + 1)); failed="$failed $name"
        [ $status = 77 ] && note="$note, skipped with --reference"
    fi
    printf '%-4s %-22s (%ds%s)\n' "$result" "$name" "$secs" "$note"
    if [ $result = FAIL ]; then
        grep -E '^(FAIL|XPASS) ' "$log" | sed 's/^/     /'
        tail -n 15 "$log" | sed 's/^/     | /'
    fi
done
if [ $n_xfail -gt 0 ]; then
    echo "Expected failures (known defects, see the XFAIL list of each test):"
    for log in "$logs"/*.log; do
        grep '^XFAIL ' "$log" | sed "s/^XFAIL /  $(basename "$log" .log): /" | cut -c1-150
    done
fi
if [ $((n_pass + n_skip + n_fail)) = 0 ]; then
    echo "no test matched: ${names[*]:-(no tests/*.py or tests/*.R found)}" >&2
    exit 2
fi
echo "$n_pass passed, $n_skip skipped, $n_fail failed, $n_xfail expected failures (logs: $logs)"
[ $n_fail = 0 ] || { echo "failed:$failed"; exit 1; }
exit 0
