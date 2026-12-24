# When Is the Steady State of a Search-and-Matching Market Unique?

Dawei Liu, Shanxi Normal University. Version 2.0.0, December 2026.

This directory contains the paper, its LaTeX source and figures, and the programs behind its
computer-assisted steps, tables and figures.

## Summary

In random-search matching markets with two-sided heterogeneity, who accepts whom determines who remains
unmatched, and the unmatched pool determines who accepts whom. The paper asks when the steady state is unique
in the transferable-utility model with match-specific shocks and Nash bargaining.

With quadratic meetings, symmetric bargaining and nondecreasing hazard rates, let H be the ratio of the largest
to the smallest hazard rate.

- For every discount rate there are economies with at least three steady states and H below 3 + 2√2 ≈ 5.83, the
  value above which economies with symmetric types can have several steady states in which all types share one
  outside option (Theorem 4). The proof is analytic and gives no explicit H.
- The steady state is unique for every type distribution and meeting rate if H is at most
  (25 + 4√34)/9 ≈ 5.369 without discounting, and at most an explicit function of the discount rate otherwise
  (Theorem 3). The proof is analytic.
- One economy without discounting and with H = 5.8284 is verified by computer to have three steady states
  (Proposition 3). This is a bound from one example. The critical value of H is not known.
- For logistic shocks of a common scale the condition becomes a bound on net match output, 3.47 times the scale
  without discounting (Corollary 1).
- With constant returns to scale in meetings, uniqueness under quadratic meetings can fail to carry over. The
  paper gives an example and additional sufficient conditions, and verifies uniqueness in a marriage-market model
  calibrated to U.S. data over a wide range of parameters (Proposition 5).

The paper was written with substantial help from AI systems (Claude, ChatGPT and Gemini) and has not been peer
reviewed; [AI_DISCLOSURE.md](AI_DISCLOSURE.md) describes who did what.

## Contents

| Path | |
|---|---|
| `paper/main.pdf`, `paper/main.tex`, `paper/figures/` | The paper, its source and figures |
| `code/` | Programs and the data of the constructed economies; [REPRODUCIBILITY.md](REPRODUCIBILITY.md) says what each one does |
| `docs/ERROR_BOUNDS.md` | Derivation of the error bounds behind Propositions 3 and 5 |
| `output/` | Stored output of the programs |
| `run_all.sh` | Reruns everything in a scratch copy and rebuilds the paper |
| `logs/` | Exit codes of the reference rerun |
| [DATA.md](DATA.md) | Census tables: sources and conversion |
| `VERSIONS.txt`, `SHA256SUMS.txt` | Software versions; checksums (`sha256sum -c SHA256SUMS.txt`) |

## Quick start

```sh
sh run_all.sh /tmp/steady-state-rerun                         # about two minutes on four cores
FULL=1 sh run_all.sh /tmp/steady-state-rerun                  # also all 40 blocks of Proposition 5, about an hour more
CENSUS=/path/to/tables sh run_all.sh /tmp/steady-state-rerun  # also recomputes the calibration inputs
```

## Literature consulted

Some related work was not available in full.

- Bonneton and Sandmann, "The limit of search: Discrete choice and matching" (2026), is cited in their other
  work, but no public text was found, so an overlap with this paper cannot be excluded.
- Burdett and Coles (1997): Proposition 4 is described from later papers that discuss it.
- Lauermann, Nöldeke and Tröger (2020), Chade and Kircher (2023), Lauermann and Nöldeke (2025) and Pęski
  (2022): read in working-paper or authors' versions, the first two in excerpts.
- Borovičková and Shimer (revision of December 11, 2026): opening pages and Section 2 only.
- Lentz (2010) and Coles and Francesconi (2019): abstracts, slides or working-paper versions.
- Recent papers that cite Lauermann, Nöldeke and Tröger (2020) were screened by title and source, not read in full.

## Licence

The paper, figures, stored outputs, logs and documentation are licensed under CC BY 4.0
([LICENSE-CC-BY-4.0.md](LICENSE-CC-BY-4.0.md)); the code (`code/`, `run_all.sh`) under the MIT License
([LICENSE](LICENSE)). To cite the paper, see [CITATION.cff](CITATION.cff).
