# The exact price of anarchy of proportional first-price autobidding

Research draft, 18 December 2026. Not peer reviewed; independent verification is welcome.

**Model.** This follows Cai et al., *Efficiency of Generalized Proportional First-Price Auctions Under Auto-bidding*, [arXiv:2609.38698](https://arxiv.org/abs/2609.38698), Definition 2.5 and Section 4.
- Value-maximizing autobidders face a return-on-spend constraint in expectation.
- Each query is sold separately. The allocation is proportional to b^r, and the winner pays their bid.
- Welfare is measured as liquid welfare.

**Results.**
- **Theorem 1:** for n ≥ 2 bidders and every r > 0, the worst case over pure equilibria is exactly PoA_n(r) = 1 + ((n−1)r^r)^{1/(r+1)}/(1+r). It is minimized only at r = n−1, with value 2 − 1/n.
- **Existence:** every finite instance has a pure equilibrium, and the supremum is unchanged when all bids and values are required to be strictly positive.
- **Theorem 2:** under the stated hypotheses, every per-query mechanism has PoA at least 2 − 1/n.
- **Theorem 3:** an exact two-branch formula for undominated profiles (single-coordinate deviations). For three bidders the best exponent is r ≈ 8.443321 with ratio ≈ 1.871924.

**Relation to prior work.**
- Cai et al. prove PoA ≤ 1.5 for two bidders at r = 1 and a matching two-bidder lower bound. For undominated profiles their Lemmas 5.3–5.4 give the bound 1 + 1/c for every r, where (n−1)c^{r+1} + c = r; this is the first branch of Theorem 3. They highlight r = 2n, which gives 2 − 1/(4n+1).
- Liaw–Mehta–Perlroth ([arXiv:2207.03630](https://arxiv.org/abs/2207.03630)) prove a lower bound of (2n+4)/(n+4) for even n under different hypotheses.
- The general-r formula, the optimal exponent n−1, the 2 − 1/n lower bound, existence, the sharpness of the first undominated branch, and the second undominated branch are new in this draft.

## Files

| File | What |
|------|------|
| [`paper/Autobidding-PoA.pdf`](paper/Autobidding-PoA.pdf) | The paper, 8 pp. Sections 2–3 cover Theorem 1, Section 4 existence, Section 5 the mechanism lower bound, Sections 6–7 undominated profiles, and Section 8 scope and literature. |
| `paper/autobidding.tex`, `paper/build.py` | Source and build script. Install Tectonic, `pypdf` and `reportlab`, then run `python3 build.py`; the output goes to `output/pdf/`. `--cached` requires pre-cached TeX packages. The TeX also typesets on its own, without the running page marks. |
| [`checks/checks.py`](checks/checks.py), [`checks/verification.txt`](checks/verification.txt) | Numerical checks and their expected output. Run `python3 checks.py` (Python 3.10+, no extra packages, not with `-O`) and compare with `verification.txt`. The n = 3 statements use exact rational arithmetic with outward bounds on the exponential Taylor series. The other cases are sanity checks; the all-n arguments are mathematical. |

## Literature search (as of 18 December 2026)

Searches covered the exact title, the arXiv identifier, author and topic combinations, and variants of the formulas. They included recent arXiv postings and web-indexed Zenodo, SSRN and OpenReview records. No earlier proof of these statements was found. This is not a guarantee of priority.
- The companion Cogentic paper ([arXiv:2609.40324](https://arxiv.org/abs/2609.40324)) reports only the r = 1 and r = 2n results of Cai et al.
- Thang ([arXiv:2604.12799](https://arxiv.org/abs/2604.12799)) studies a different payment rule, discussed in Section 8.
- [arXiv:2609.40267](https://arxiv.org/abs/2609.40267) concerns a two-sided market with a different welfare benchmark.
