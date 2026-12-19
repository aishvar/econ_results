# An optimal prior-independent auction for two regular bidders

**Proposed theorem.** Two bidders have i.i.d. values from an unknown regular distribution: the quantile revenue curve is concave and a top atom is allowed. Over DSIC, ex-post IR mechanisms, the best worst-case ratio of revenue to the Bayesian optimum is

ρ\* = ρ0 = 0.53213640314015068297138781439047845…

The mechanism runs second price with probability ≈ 0.3376. Otherwise it runs a random-favorite auction with discount ≈ 0.91355 and markup ≈ 2.19698. ρ0 is defined exactly as an isolated stationary point, certified by interval Newton.

This proves the conjecture of J. Anunrojwong, *Robust Scale-Free Auctions*, [arXiv:2608.02479v2](https://arxiv.org/abs/2608.02479), Section 8 and Appendix H. That paper already proved the upper bound ρ\* ≤ ρ0 for scale-free mechanisms and identified the candidate mechanism and the three-triangle worst-case law. The contribution here is the matching **lower bound**. The draft also removes the scale-free restriction from the upper bound, classifies the equality cases, and proves stability.

## Files

| File | What |
|------|------|
| [`paper/auction-proof.pdf`](paper/auction-proof.pdf) | Full paper, 44 pp. The main proof is in Sections 1–45. Equality and stability are in Sections 46–48. Section 49 shows the answer is 0 under an interpolated discrete-regularity convention, by the Bernoulli argument of Allouah–Besbes (2020, Lemma 2). The addendum is on pp. 39–44. |
| [`paper/addendum.pdf`](paper/addendum.pdf) | The addendum alone, *What every optimal auction must do*: rigidity of optimal allocations, real nonuniqueness of optimal auctions, and no countably additive least-favorable prior. It is cut from the same PDF by `make_addendum.py`. |
| `paper/auction-proof.tex` | Source. `tectonic auction-proof.tex` reproduces the PDF. |
| [`verifier/`](verifier/) | Numerical certificates (Python with python-flint, C++). See [`verifier/README.txt`](verifier/README.txt) for what each file checks and the expected output. |
| [`verifier/logs/replay-2026-12-18.log`](verifier/logs/replay-2026-12-18.log) | A full successful replay. |

## Why the addendum ships inside the paper

The addendum uses the main paper's notation and cites its Sections 2, 6, 46 and 48. Its results are conditional on the main theorem. Keeping a single source avoids two drifting versions. `addendum.pdf` is provided for readers who only want Part 2; its pages keep the paper's numbering (39–44).

## Verification status

- **Machine-checked:** all finite inequalities used by the proof, in interval or exact arithmetic.
- **Needs human refereeing:**
  - the analytic reduction from arbitrary regular laws to the finite checks (Sections 2–45);
  - the faithfulness of the C++ encodings;
  - the addendum's limit arguments.
- **Independent cross-checks** in [`../independent-checks/`](../independent-checks/) found no counterexample.

## Revision history

- **rev. 4 (18 Dec 2026):** attribution edits only, with pagination unchanged; see the end of `verifier/README.txt`.
- **rev. 3 (17 Dec 2026):** integrated the separate discrete-regularity theorem and the addendum.
- **rev. 2:** added a direct tie-sensitive upper bound and equality and stability sections.
