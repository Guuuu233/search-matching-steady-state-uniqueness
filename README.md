# When Is the Steady State of a Search-and-Matching Market Unique?

Dawei Liu, Shanxi Normal University. Version 1.0.0, December 2026.

This directory contains the paper, its LaTeX source and figures, and the programs behind its
computer-assisted steps, tables and figures.

## Summary

In random-search matching markets with two-sided heterogeneity, who accepts whom determines who remains
unmatched, and the unmatched pool determines who accepts whom. The paper gives conditions under which the
steady state is unique in the transferable-utility model with match-specific shocks and Nash bargaining.

- With quadratic meetings, symmetric bargaining, no discounting and nondecreasing hazard rates, the steady
  state is unique for every type distribution and meeting rate if the supremum of the hazard rates is at
  most five times their infimum. For every ratio above 3 + 2√2 ≈ 5.83 there are economies with at least
  three steady states.
- For logistic shocks of a common scale the condition becomes a bound on net match output.
- With constant returns to scale in meetings, uniqueness under quadratic meetings can fail to carry over.
  The paper gives an example and additional sufficient conditions, and applies them to a marriage-market
  model calibrated to U.S. data.

The paper was written with substantial help from AI systems (Claude and ChatGPT) and has not been peer
reviewed; [AI_DISCLOSURE.md](AI_DISCLOSURE.md) describes who did what.

## Contents

| Path | |
|---|---|
| `paper/main.pdf`, `paper/main.tex`, `paper/figures/` | The paper, its source and figures |
| `code/` | Programs; [REPRODUCIBILITY.md](REPRODUCIBILITY.md) says what each one does |
| `output/` | Stored output of the programs |
| `run_all.sh` | Reruns everything in a scratch copy and rebuilds the paper |
| `logs/` | Exit codes of the reference rerun |
| [DATA.md](DATA.md) | Census tables: sources and conversion |
| `VERSIONS.txt`, `SHA256SUMS.txt` | Software versions; checksums (`sha256sum -c SHA256SUMS.txt`) |

## Quick start

```sh
sh run_all.sh /tmp/steady-state-rerun                        # about two minutes on four cores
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

## Licence

The paper, figures, stored outputs, logs and documentation are licensed under CC BY 4.0
([LICENSE-CC-BY-4.0.md](LICENSE-CC-BY-4.0.md)); the code (`code/`, `run_all.sh`) under the MIT License
([LICENSE](LICENSE)). To cite the paper, see [CITATION.cff](CITATION.cff).
