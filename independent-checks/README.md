# Independent cross-checks

This is a separate implementation, written without reusing the papers' verifier code, to audit the claims. It is evidence, not proof. It was run on 18 December 2026; logs are in `logs/`.

## Prior-independent auction (results 1–2)

| Script | What it does | Result |
|--------|--------------|--------|
| `m0eval.py` | Evaluates the revenue of the candidate mixture M0 on any regular law with a piecewise-linear concave revenue curve, including a top atom. It uses direct Gauss–Legendre quadrature with breakpoints, not the paper's closed forms. | On the paper's extremal law F0 it gives 0.532136403140151, against the paper's 0.5321364031401507. The stationarity identity K_γ + K_r = 2K_1 holds to 1e−16. |
| `thresholds.py` | Scans the threshold revenues K_t on F0, which drive the upper bound. | The sup over t < 1 is at t = γ (1.028920935·K_1). The sup over s ≥ 1.06 is at s ≈ r (0.971079·K_1). Reciprocal pairs satisfy K_t + K_{1/t} ≤ 2K_1, and K_s decreases on (1, 1.06]. These agree with Anunrojwong's Lemma H.1. |
| `search.py` | Global search for a regular law on which M0 earns less than ρ0. It uses random concave revenue curves with 2–10 linear pieces and a top atom, refined by Nelder–Mead. Usage: `python3 search.py SECONDS SEED`. | 683 starts. The minimum found was 0.532222, so nothing beat ρ0. |
| `localsearch.py` | Local search started from perturbations of F0 with up to 5 extra knots. Usage: `python3 localsearch.py SECONDS SEED`. | 314 runs. All returned to ratio ≥ ρ0; the closest gap was +1.3e−14. |

## Autobidding (result 3)

`autobid_check.py` needs `mpmath`. It checks four things:
- **Optimal exponents:** it reproduces the optimal exponents and ratios in the paper's table for both notions: r = n−1 with 2 − 1/n for pure equilibria, and the undominated branch.
- **Random equilibria:** it builds 20,000 random exact equilibria with the paper's inverse construction, for n = 2–5 and r from 0.1 to 10. None exceeds 1 + L_n(r); the worst case reached 96% of the bound.
- **Tight instances:** it confirms that the Section 3 instances attain the formula.
- **Undominated branches:** it computes U_2(1) = 1 + 1.3247… (second branch) and U_3(2) (first branch).

The analytic proofs of Theorems 1–3 and of the existence proposition were also checked by hand.

## Not covered

These checks do not replace refereeing. For the auction, the main gap is the analytic reduction (Sections 9–45 of the paper) from arbitrary regular laws to the finite inequalities the verifier checks. The searches here only probe that the claimed guarantee holds; they cannot certify it.
