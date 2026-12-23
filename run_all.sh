#!/bin/sh
# Reruns all programs, compares their output with output/, redraws the figures and rebuilds the paper.
# Usage: [CENSUS=<directory with the Census tables>] sh run_all.sh <scratch directory>
#   The scratch directory must not exist yet or must be empty, and must lie outside this package.
#   All files are written there; no existing file is deleted or overwritten.
# Exit code: 0 only if every step succeeds; 1 if a step fails; 2 if the arguments are refused.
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

cp -R "$PKG/code" "$PKG/paper" "$PKG/output" "$W"/ || { echo "run_all.sh: copy into $W failed" >&2; exit 1; }
mkdir "$W/logs" "$W/newfig" "$W/tmp" || { echo "run_all.sh: cannot create directories in $W" >&2; exit 1; }
cd "$W" || { echo "run_all.sh: cannot change into $W" >&2; exit 1; }
TMPDIR="$W/tmp"; MPLCONFIGDIR="$W/tmp"; export TMPDIR MPLCONFIGDIR

bad=0
note() { echo "$1" | tee -a logs/exit_codes.txt; }
step() {
  n=$1; shift
  python3 -I -W ignore "$@" > "logs/$n.txt" 2> "logs/$n.err"; c=$?
  if cmp -s "logs/$n.txt" "output/$n.txt"; then s=same; else s=DIFFERENT; bad=1; fi
  [ "$c" -eq 0 ] || bad=1
  note "$n exit=$c output=$s"
}
simple() {   # simple <name> <command...>
  n=$1; shift
  "$@" > "logs/$n.txt" 2>&1; c=$?
  [ "$c" -eq 0 ] || bad=1
  note "$n exit=$c"
}

for n in certify_examples certify_cor3 certify_application certify_labor redraw_thresholds check_tables \
         check_prop1_extension test_failure_modes check_general_theorem2; do step "$n" "code/$n.py"; done
step application_table code/application_table.py search
if [ -n "${CENSUS:-}" ]; then step check_census_inputs code/check_census_inputs.py "$CENSUS"
else note "check_census_inputs skipped (CENSUS not set)"; fi

simple make_figures python3 -I -W ignore code/make_figures.py newfig
simple figure_data_same cmp newfig/fig2_region.txt output/fig2_region.txt
simple figure_copy cp newfig/fig1_multiplicity.pdf newfig/fig2_region.pdf paper/figures/
# The copied PDF is moved aside so that the paper has to be rebuilt.
simple pdf_aside mv paper/main.pdf paper/main.copied.pdf
cd paper || exit 1
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex > ../logs/latex.txt 2>&1; c=$?
cd .. || exit 1
[ "$c" -eq 0 ] || bad=1
note "latex exit=$c"

if [ "$bad" -ne 0 ]; then echo "SOME STEP FAILED; see $W/logs" >&2; exit 1; fi
echo "ALL STEPS PASS"
