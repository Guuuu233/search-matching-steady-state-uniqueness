# Use of AI systems

This paper was produced with substantial participation of AI systems, at the request and under the direction of
the author. None of them is listed as an author.

## Claude (Anthropic)

- Proposed the question after a literature search, derived the results and wrote the proofs, in both versions.
- Wrote the programs, the interval certificates, the figures and the text.
- Carried out the literature search and the internal checks. For version 2.0.0 these included a review by a separate
  instance of the same model.

## ChatGPT (GPT-6.2, OpenAI)

Version 1.0.0:

- Reviewed the work at four points, the last time with the complete paper and the package. In that review it
  checked the revised proof of Proposition 1 and reported a complete rerun of the programs, except for the
  recomputation from the Census tables, and a rebuild of the paper.
- Contributed to the content: asked for the uniform inverse bound and the continuation argument on general
  type spaces; suggested replacing a numerical threshold for logistic shocks by an analytical one; pointed
  out the two readings of the example in Proposition 4; asked for the monotonicity argument and the interval
  verification in Section 6; proposed the explicit construction in the proof of Proposition 1; drafted a
  version of the abstract; asked for the statement on data conversion and the safeguards in `run_all.sh`.

Version 2.0.0:

- Assessed the suggestions of Gemini and drafted the research plan.
- Reviewed the new proofs before this paper was written. It reported that interval programs of its own confirm
  Proposition 3 and Corollary 1, and that it did not rerun all blocks of Proposition 5. Those programs were not
  received.
- Asked for the separation of the three kinds of bounds in Section 4.2, the restriction of Lemma A.10 to finitely many
  steady states, the written error analysis in `docs/ERROR_BOUNDS.md`, and safeguards in `run_marriage.py`.
- Reviewed the paper and this package once more. It asked for the precise range of the uniqueness statement in Section 4.1, a
  correction in Section 4.2, and direct ball comparisons in place of floating-point margins in `certify_marriage.py`.
- Reviewed them a third time. It found that a program for the Census inputs computed people without a degree in a different way
  from the paper, that the comparison of outputs depended on the number of threads, and that some links in the PDF had no unique
  target; it asked for the induction argument on the covering in `docs/ERROR_BOUNDS.md` and suggested the remark on discount rates
  in Section 7. It reported that interval programs of its own again confirm Proposition 3 and Corollary 1, and that it could not
  run the programs that need python-flint, the 40 blocks of Proposition 5 or the step that uses the Census tables. The programs and
  logs of this review were received and kept with the records of the project. They cover the economy of Proposition 3 (interval
  residual and Jacobian with bounds for double-precision products), the 45 cases behind Corollary 1, and 220 random cases of the
  integer matrix products. They are not part of this package.
- Confirmed the corrected version: it checked the hashes of all files, the records of the 40 blocks, the integer widths and the
  comparison of outputs, rebuilt the paper and checked its links. Its rerun of the package stopped at a time limit; the programs
  that had finished reproduced the stored output, and those that need python-flint were not run.

## Gemini (Google, exact version not verified)

- For version 2.0.0: suggested looking at potential functions on the matching network, a symmetric perturbation
  argument for 3 + 2√2 as the critical value, and a direct verification of the constant-returns branch in Section 6.
  The first two did not lead to a proof; Theorem 4 shows that 3 + 2√2 is not critical. The third led to Proposition 5
  by a different argument.

Since these systems contributed to the paper, their checks are technical checks and not independent review.

No one other than Claude has rerun in full the two programs for Proposition 3 (`certify_three_states.py`,
`certify_three_states_fp.py`), the 40 blocks of Proposition 5 or `check_census_inputs.py`.

## The author

Dawei Liu initiated and directed the project, decided at each stage whether and how to proceed, and takes
responsibility for the content.

## Status

The paper has not been peer reviewed.
