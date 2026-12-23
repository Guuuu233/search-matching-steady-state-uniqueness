# Reproducing the results

## Requirements

Python 3 with NumPy, SciPy, mpmath and Matplotlib; `check_census_inputs.py` also needs xlrd and openpyxl.
Rebuilding the paper needs a TeX distribution with `latexmk` and `pdflatex`. `VERSIONS.txt` lists the
versions used.

## Programs

| Program | What it does | Used in | Status |
|---|---|---|---|
| `certify_examples.py` | steady states of the economies with several steady states | Section 4, Proposition 3 | part of the proofs |
| `certify_cor3.py` | constants of Corollary 3 | Table 3 | part of the proofs |
| `certify_application.py` | parameter ranges of the marriage-market model | Section 6 | part of the proofs |
| `certify_labor.py` | the .66 threshold | Section 7 | part of the proofs |
| `check_tables.py` | H*, Tables 1 and 2, magnitudes of the H = 7 economy | Sections 3 to 5 | floating point |
| `application_table.py search` | points of the calibration, random starting values | Section 6 | floating point |
| `redraw_thresholds.py` | thresholds for redrawn shocks | Appendix C | floating point |
| `make_figures.py DIR` | Figures 1 and 2 | | floating point |
| `check_census_inputs.py DIR` | calibration inputs from the original tables | Section 6 | see `DATA.md` |
| `check_general_theorem2.py [N]` | identity (E4) and Theorem 2 on N random economies (default 20,000) | | cross-check |
| `check_prop1_extension.py` | construction in the proof of Proposition 1 on random parameters | | cross-check |
| `test_failure_modes.py` | the certificates report failure when a claim is made false | | program test |

The certificates use the interval arithmetic of mpmath and exit with code 0 only if every claim is verified.
Each program can be run alone with `python3 -I code/NAME.py`.

## Full rerun

```sh
sh run_all.sh <new or empty directory outside this one>
```

The script copies the package into the given directory and works only there. It runs the programs, compares
their output with `output/`, redraws the figures and rebuilds the paper from them. Logs are kept in
`<dir>/logs/`. It exits with code 0 only if every step succeeds. A target that is not empty, is not a plain
directory or overlaps this package is refused with code 2, and no existing file is overwritten or deleted.

The step that needs the Census tables runs only if the variable CENSUS names a directory with the four files
listed in `DATA.md`; otherwise it is reported as skipped.

The rebuilt PDF can differ in its bytes from the stored one when fonts or TeX versions differ.
