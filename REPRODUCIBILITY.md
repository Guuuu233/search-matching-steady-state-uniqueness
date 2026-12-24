# Reproducing the results

## Requirements

Python 3 with NumPy, SciPy, mpmath, python-flint and Matplotlib; `check_census_inputs.py` also needs xlrd and
openpyxl. Rebuilding the paper needs a TeX distribution with `latexmk` and `pdflatex`. `VERSIONS.txt` lists the
versions used.

## Programs

| Program | What it does | Used in | Status |
|---|---|---|---|
| `certify_three_states.py` | three steady states of the economy with hazard rates 1 and 5.8284 | Proposition 3 | part of the proof |
| `certify_logistic.py` | thresholds for logistic shocks, 5 values and 40 intervals of r/δ | Corollary 1, Table 1, Proposition 5 | part of the proof |
| `certify_marriage.py`, `run_marriage.py` | uniqueness in the calibrated marriage market with σ√(UV), a_max ≥ .30 | Proposition 5 | part of the proof |
| `certify_application.py` | the conditions of Corollary 3(b) in the calibration, a_max ≤ .30 | Section 6 | part of the proof |
| `certify_examples.py` | steady states of the other economies with several steady states | Section 4.3, Proposition 4 | part of the proofs |
| `certify_cor3.py` | constants of Corollary 3 | Table 3 | part of the proof |
| `certify_labor.py` | the .66 threshold | Section 7 | part of the proof |
| `certify_three_states_fp.py` | Proposition 3 again, with double-precision matrix products and rounding bounds | | second verification |
| `check_three_states.py` | residuals of the original equations in that economy | | cross-check |
| `check_integer_arithmetic.py [N]` | the integer matrix products of `certify_three_states.py` against exact integers of Python | | program test |
| `check_multipliers.py [N]` | Theorem 3 and identities of Appendix A at random points | | cross-check |
| `check_marriage_slopes.py` | slope of G from a separate floating-point computation | | cross-check |
| `check_tables.py` | closed-form bounds, Corollary 2, Table 2, magnitudes of the H = 7 economy | Sections 3 to 5 | floating point |
| `application_table.py search` | points of the calibration, random starting values | Section 6 | floating point |
| `redraw_thresholds.py` | thresholds for redrawn shocks | Appendix C | floating point |
| `make_figures.py DIR` | Figures 1 to 3 | | floating point |
| `check_census_inputs.py DIR` | calibration inputs from the original tables, compared with those in the certificates | Section 6 | see `DATA.md` |
| `compare_output.py` | comparison of outputs for `run_all.sh` | | |
| `check_theorem5.py [N]` | identity (E4) and Theorem 5 on N random economies (default 20,000) | | cross-check |
| `check_prop1_extension.py` | construction in the proof of Proposition 1 on random parameters | | cross-check |
| `test_failure_modes.py` | the certificates report failure when a claim is made false | | program test |

Theorems 1 to 5 and Proposition 2 do not depend on any program.

The certificates use the interval arithmetic of mpmath, the ball arithmetic of Arb (python-flint) or exact integer
arithmetic, and exit with code 0 only if every claim is verified. Each program can be run alone with
`python3 -I code/NAME.py`. [docs/ERROR_BOUNDS.md](docs/ERROR_BOUNDS.md) derives the bounds used for Propositions 3 and 5. The
economy of Proposition 3 is in `code/example_threestates.json`; its numbers are written in hexadecimal so that they are
read without rounding.

## Full rerun

```sh
[FULL=1] [NPROC=4] [CENSUS=<directory>] sh run_all.sh <new or empty directory outside this one>
```

The script copies the package into the given directory and works only there. It runs the programs, compares
their output with `output/`, redraws the figures and rebuilds the paper from them. Logs are kept in
`<dir>/logs/`.

- A certificate passes if its exit code is 0 and its conclusion, the last line of its output, is the stored one. The exit code
  rests on strict inequalities in interval, ball or integer arithmetic. The numbers of boxes, optimized constants and printed bounds may
  depend on the processor, the BLAS library and the number of threads, and do not decide.
- Any other program passes if its exit code is 0 and its output equals the stored one up to one unit in the last printed digit.
- The paper passes if LaTeX succeeds and its log contains no warning.

Exit codes: 0 if every step passes, 1 if a step fails, 3 if no step fails but some could not be run because python-flint, xlrd,
openpyxl, Matplotlib or LaTeX is missing; these are listed as NOT RUN. A target that is not empty, is not a plain
directory or overlaps this package is refused with code 2, and no existing file is overwritten or deleted.

- Proposition 5 is split into 40 blocks. By default one block is rerun. With `FULL=1` all are rerun and the summary is
  compared with `output/run_marriage_summary.txt`, which records the exit code and the SHA-256 of the output of every
  block.
- `run_marriage.py DIR` can also be used alone. It refuses a directory that is not empty, writes one output file and one
  record per block, and exits with 0 only if every block is verified. `--resume DIR` continues an interrupted run and
  repeats every block whose record, output or program version does not match.
- The step that needs the Census tables runs only if CENSUS names a directory with the four files listed in `DATA.md`.

Steps that were not run are reported as skipped. The rebuilt PDF can differ in its bytes from the stored one when fonts or
TeX versions differ.
