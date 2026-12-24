#!/bin/sh
# Reruns all programs, compares their output with output/, redraws the figures and rebuilds the paper.
# Usage: [CENSUS=<directory with the Census tables>] [FULL=1] sh run_all.sh <scratch directory>
#   The scratch directory must not exist yet or must be empty, and must lie outside this package.
#   All files are written there; no existing file is deleted or overwritten.
#   FULL=1 also reruns all 40 blocks of Proposition 5 (NPROC processes, default 4; about an hour on four cores);
#   without it one block is rerun.
# A certificate passes if its exit code is 0 and its conclusion (last line) is the stored one.  Any other program passes if its exit code
# is 0 and its output equals the stored one up to one unit in the last printed digit.  See code/compare_output.py.
# Exit code: 0 if every step passes; 1 if a step fails; 2 if the arguments are refused; 3 if no step fails but some could not be run
#   because software is missing.
set -u
fail() { echo "run_all.sh: $*" >&2; exit 2; }

[ $# -eq 1 ] || fail "usage: sh run_all.sh <scratch directory that does not exist or is empty>"
[ -n "$1" ] || fail "empty scratch directory name"
PKG=$(cd "$(dirname "$0")" && pwd -P) || fail "cannot resolve the package directory"

if [ -n "${CENSUS:-}" ]; then
  [ -d "$CENSUS" ] || fail "CENSUS is not a directory: $CENSUS"
  CENSUS=$(cd "$CENSUS" && pwd -P) || fail "cannot enter the CENSUS directory"
fi

# Resolve and check the target before anything is written.
if [ -e "$1" ] || [ -L "$1" ]; then
  { [ -d "$1" ] && [ ! -L "$1" ]; } || fail "target exists and is not a plain directory: $1"
  W=$(cd "$1" && pwd -P) || fail "cannot enter the target directory: $1"
  NEW=0
else
  base=$(basename "$1")
  case "$base" in .|..) fail "invalid target name: $1" ;; esac
  parent=$(cd "$(dirname "$1")" 2>/dev/null && pwd -P) || fail "parent directory of the target does not exist: $1"
  W="$parent/$base"
  NEW=1
fi
case "$W/" in "$PKG/"*) fail "target overlaps the package directory: $W" ;; esac
case "$PKG/" in "$W/"*) fail "target contains the package directory: $W" ;; esac
if [ "$NEW" -eq 1 ]; then
  mkdir "$W" || fail "cannot create the target directory: $W"
else
  listing=$(ls -A "$W") || fail "cannot read the target directory: $W"
  [ -z "$listing" ] || fail "target directory is not empty: $W"
fi

cp -R "$PKG/code" "$PKG/paper" "$PKG/output" "$PKG/docs" "$W"/ || { echo "run_all.sh: copy into $W failed" >&2; exit 1; }
mkdir "$W/logs" "$W/newfig" "$W/tmp" || { echo "run_all.sh: cannot create directories in $W" >&2; exit 1; }
cd "$W" || { echo "run_all.sh: cannot change into $W" >&2; exit 1; }
TMPDIR="$W/tmp"; MPLCONFIGDIR="$W/tmp"; PYTHONDONTWRITEBYTECODE=1; export TMPDIR MPLCONFIGDIR PYTHONDONTWRITEBYTECODE

bad=0; missing=0; skipped=""
note() { echo "$1" | tee -a logs/exit_codes.txt; }
have() { python3 -I -c "import $1" > /dev/null 2>&1; }
for m in numpy scipy mpmath; do have $m || { echo "run_all.sh: Python module $m is missing" >&2; exit 3; }; done
FLINT=1; have flint || FLINT=0
notrun() { missing=1; note "$1 NOT RUN ($2 is missing)"; }
compare() { python3 -I code/compare_output.py "$@"; }
step() {     # step <kind> <name> <program> [arguments]     kind: cert (part of a proof) or check
  k=$1; n=$2; shift 2
  python3 -I -W ignore "$@" > "logs/$n.txt" 2> "logs/$n.err"; c=$?
  if [ "$k" = cert ]; then r=$(compare --verdict "logs/$n.txt" "output/$n.txt"); d=$?; else r=$(compare "logs/$n.txt" "output/$n.txt"); d=$?; fi
  { [ "$c" -eq 0 ] && [ "$d" -eq 0 ]; } || bad=1
  note "$n exit=$c output: $r"
}
fstep() { if [ "$FLINT" -eq 1 ]; then step "$@"; else notrun "$2" python-flint; fi; }     # programs that need python-flint
simple() {   # simple <name> <command...>
  n=$1; shift
  "$@" > "logs/$n.txt" 2>&1; c=$?
  [ "$c" -eq 0 ] || bad=1
  note "$n exit=$c"
}

for n in certify_logistic certify_three_states certify_three_states_fp; do fstep cert $n code/$n.py; done
fstep cert certify_marriage_block code/certify_marriage.py incl .44 .62 1.2 2
for n in certify_examples certify_cor3 certify_application certify_labor; do step cert $n code/$n.py; done
for n in check_integer_arithmetic check_marriage_slopes; do fstep check $n code/$n.py; done
fstep cert test_failure_modes code/test_failure_modes.py
for n in check_multipliers check_three_states redraw_thresholds check_tables check_prop1_extension check_theorem5; do step check $n code/$n.py; done
step check application_table code/application_table.py search
if [ "${FULL:-0}" != 1 ]; then skipped="$skipped run_marriage"; note "run_marriage skipped (FULL not set)"
elif [ "$FLINT" -eq 0 ]; then notrun run_marriage python-flint
else
  python3 -I code/run_marriage.py marriage_blocks "${NPROC:-4}" > logs/run_marriage.txt 2> logs/run_marriage.err; c=$?
  r=$(compare --verdict marriage_blocks/summary.txt output/run_marriage_summary.txt); d=$?
  { [ "$c" -eq 0 ] && [ "$d" -eq 0 ]; } || bad=1
  note "run_marriage exit=$c output: $r"
fi
if [ -z "${CENSUS:-}" ]; then skipped="$skipped check_census_inputs"; note "check_census_inputs skipped (CENSUS not set)"
elif have xlrd && have openpyxl; then step check check_census_inputs code/check_census_inputs.py "$CENSUS"
else notrun check_census_inputs "xlrd or openpyxl"; fi

if have matplotlib && [ $FLINT -eq 1 ]; then
  simple make_figures python3 -I -W ignore code/make_figures.py newfig
  simple figure_data compare newfig/fig3_region.txt output/fig3_region.txt
  simple figure_copy cp newfig/fig1_ratio.pdf newfig/fig2_multiplicity.pdf newfig/fig3_region.pdf paper/figures/
else notrun make_figures "matplotlib or python-flint"; fi
if command -v latexmk > /dev/null 2>&1 && command -v pdflatex > /dev/null 2>&1; then
  # The copied PDF is moved aside so that the paper has to be rebuilt.
  simple pdf_aside mv paper/main.pdf paper/main.copied.pdf
  cd paper || exit 1
  latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex > ../logs/latex.txt 2>&1; c=$?
  cd .. || exit 1
  [ "$c" -eq 0 ] || bad=1
  # infwarerr is a package whose description contains the word "warning".
  if grep -v "^Package: infwarerr" paper/main.log | grep -qi "warning\|undefined\|multiply defined"; then r="warnings in paper/main.log"; bad=1; else r="no warnings"; fi
  note "latex exit=$c $r"
else notrun latex "latexmk or pdflatex"; fi

[ -z "$skipped" ] || echo "Skipped because not requested:$skipped"
if [ "$bad" -ne 0 ]; then echo "SOME STEP FAILED; see $W/logs" >&2; exit 1; fi
if [ "$missing" -ne 0 ]; then echo "INCOMPLETE: no step failed, but software is missing for some; see $W/logs/exit_codes.txt" >&2; exit 3; fi
echo "ALL STEPS PASS"
