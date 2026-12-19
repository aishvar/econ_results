# Econ results

Research drafts in auction theory and mechanism design. Each comes with its LaTeX source and machine-checkable evidence. **None of this work has been peer reviewed.** Independent checking is welcome; please open an issue.

| # | Result | Kind | Where |
|---|--------|------|-------|
| 1 | **An optimal prior-independent auction for two regular bidders.** The best worst-case revenue ratio for two i.i.d. regular bidders is ρ\* = 0.532136403140150682971…, attained by a mixture of second price and a random-favorite auction. This proves a conjecture of Anunrojwong (2026). | Computer-assisted proof draft (rev. 4) | [`prior-independent-auction/`](prior-independent-auction/) |
| 2 | **What every optimal auction must do.** Every optimal auction has the same expected allocation up to the favorite's bias. Optimal auctions are nonetheless not unique in revenue. No countably additive least-favorable prior exists. | Analytic addendum to 1; assumes 1 | Final part of the same paper, also cut out as [`addendum.pdf`](prior-independent-auction/paper/addendum.pdf) |
| 3 | **The exact price of anarchy of proportional first-price autobidding.** For n bidders and exponent r, PoA_n(r) = 1 + ((n−1)r^r)^{1/(r+1)}/(1+r). It is minimized at r = n−1 with value 2 − 1/n. That value is optimal among per-query mechanisms satisfying the hypotheses of Theorem 2. The paper also gives the exact answer for undominated profiles. | Analytic draft with exact-arithmetic checks | [`autobidding-poa/`](autobidding-poa/) |

## 1–2. Two regular bidders

**Setting.** One item and two bidders with i.i.d. values from an unknown regular distribution. Regular means the quantile revenue curve is concave; a top atom is allowed, as in Anunrojwong (2026). The seller wants the best worst-case ratio of revenue to the optimal revenue of a seller who knows the distribution (Myerson 1981). Mechanisms are DSIC and ex-post IR.

**Relation to prior work.**
- Fu, Immorlica, Lucier and Strack (2015) showed that randomization beats second price.
- Allouah and Besbes (2020) bounded ρ\* between 0.519 and 0.556.
- Hartline, Johnsen and Li ([arXiv:2510.21231](https://arxiv.org/abs/2510.21231)) solved the case where only the highest bidder can win: about 0.524413.
- Anunrojwong ([arXiv:2608.02479](https://arxiv.org/abs/2608.02479), Aug 2026) gave a random-favorite mechanism with 0.524829. He also proved ρ\* ≤ 0.532136… for scale-free mechanisms (Prop. H.3, with the three-triangle witness) and conjectured that a specific mixture attains this bound.
- Hartline's survey ([arXiv:2610.01805](https://arxiv.org/abs/2610.01805), Oct 2026) lists the exact value as open.

**New here.**
- The matching lower bound, which proves the conjecture: the mixture earns at least ρ0·OPT on every regular distribution.
- An interval-arithmetic certificate for the defining stationary point.
- Removal of the scale-free restriction, using the log-scale argument of Hartline–Johnsen–Li.
- A classification of the equality cases and stability.
- Part 2, the addendum.
- A short remark that the answer is 0 under the interpolated "discrete regularity" convention. The argument is the Bernoulli long-shot example of Allouah–Besbes (2020, Lemma 2) for arbitrary distributions; the remark only observes that this convention admits it.

**Status.** The proof combines a written analytic reduction (Sections 2–45) with numerical certificates in interval and exact arithmetic (`verifier/`). All certificates replay successfully; see the [log of 18 Dec 2026](prior-independent-auction/verifier/logs/replay-2026-12-18.log). The certificates check finite inequalities only. The analytic reduction and its translation into those inequalities still need human refereeing.

## 3. Autobidding

**Setting.** Value-maximizing autobidders with a return-on-spend constraint. Each query is sold by an r-proportional first-price auction: allocation proportional to b^r, and the winner pays their bid. The benchmark is liquid welfare, and the paper uses pure equilibria. This is the model of Cai et al. ([arXiv:2609.38698](https://arxiv.org/abs/2609.38698), Sep 2026). They proved PoA ≤ 1.5 for two bidders with r = 1. For undominated profiles they proved the bound 1 + 1/c for every r, where c solves (n−1)c^{r+1} + c = r (their Lemmas 5.3–5.4), and highlighted r = 2n, which gives 2 − 1/(4n+1).

**New here.**
- The exact PoA for every n and every r > 0, with matching instances.
- The optimal exponent r = n − 1, giving PoA 2 − 1/n.
- Existence of pure equilibria for every finite instance.
- A lower bound of 2 − 1/n for every per-query mechanism that meets Theorem 2's hypotheses. Those include existence of a pure equilibrium on one test instance. For comparison, Liaw–Mehta–Perlroth prove (2n+4)/(n+4) for even n under different hypotheses.
- The exact two-branch worst case for undominated profiles. On the first branch the Cai et al. bound 1 + 1/c is attained; the second branch, where that bound is not tight, is new.

## Reproducing

| What | Command | Time |
|------|---------|------|
| Auction certificates (all) | `cd prior-independent-auction/verifier && sh replay.sh` (needs `python-flint==0.9.0`, g++ with C++20) | About 70 min on 2 cores |
| Autobidding checks | `cd autobidding-poa/checks && python3 checks.py`, then compare with `verification.txt` | Seconds |
| Independent cross-checks | See [`independent-checks/README.md`](independent-checks/README.md) | Minutes |
| PDFs | `tectonic auction-proof.tex`; `python3 build.py` (needs `pypdf`, `reportlab`); `python3 make_addendum.py` | Seconds |

`SHA256SUMS` lists checksums of the released PDFs.

## Independent checks

[`independent-checks/`](independent-checks/) contains a separate implementation used to audit the claims:
- **Auction:** a revenue evaluator for the auction on arbitrary regular distributions. It reproduces ρ0 = 0.532136403140151 and the upper-bound threshold inequalities. Searches over 683 global random starts and 314 starts near the extremal law found no distribution beating ρ0.
- **Autobidding:** checks of the PoA formula, the optimal exponents and the tight instances, plus 20,000 random exact equilibria. None exceeds the bound.

These checks are evidence, not proof.
