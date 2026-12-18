AUTOBIDDING | RESEARCH DRAFT | 17 December 2026
===============================================

Read Autobidding-PoA.pdf for the proof, hypotheses and sources.
Sections 2–3 prove the exact pure-equilibrium formula for every positive exponent.
Section 4 gives existence and robustness to all-positive bids and valuations.
Section 5 is the broader mechanism lower bound.
Sections 6–7 cover the distinct, single-coordinate notion of undominated profiles.
Section 8 records limitations and related literature.

Reproduce the numerical checks
------------------------------
Run "python3 checks.py" (Python 3.10+; no additional packages; no -O).
Compare against verification.txt. The n=3 numerical statements use exact
rational arithmetic with outward bounds on the exponential Taylor series.
The sample identities and cases are sanity checks, not a formal proof.
The all-n arguments are mathematical and do not depend on test coverage.

Rebuild
-------
Install Tectonic, pypdf and reportlab. Run "python3 build.py" from this directory.
Use "python3 build.py --cached" to require pre-cached TeX packages.
The output appears as output/pdf/Autobidding-PoA.pdf.
The TeX source can also be typeset independently without the running page marks.

Scope of the search
-------------------
The primary model is Cai et al., arXiv:2609.38698v1, including Definition 2.5
and the hypotheses of Section 4, with the root calculation in Lemmas 5.3–5.4.
Relevant history, neighboring payment schemes and direct source links are on
page 8. Searches included the exact title, arXiv identifier, author and topic
combinations, spelling variants of autobidding, generalized/quasi-proportional
first-price auctions, price of anarchy, return on spend, equilibrium existence
and variants of the proposed formulas, including recent arXiv results and
web-indexed Zenodo, SSRN and OpenReview records. No indexed matching later
proof was located. Direct Zenodo/DataCite/citation APIs were not accessible
during this review; this is not a guarantee of priority or an exhaustive index.
Treat the results as a draft for independent review, not peer-reviewed work.

For clarity, the web-indexed Zenodo hit https://zenodo.org/records/18308975
is a January 2026 code deposit on uncertainty quantification, not a solution
of the proportional-auction question. Also screened https://arxiv.org/abs/2609.40267,
which concerns a two-sided market and a different welfare benchmark.

