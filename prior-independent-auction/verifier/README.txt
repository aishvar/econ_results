An optimal prior-independent auction for two regular bidders
Computer-assisted proof draft, revision 4, December 18, 2026.
Manuscript: ../paper/auction-proof.pdf. Source: ../paper/auction-proof.tex.

Claim: under the regularity convention of Anunrojwong (concavity of the
actual quantile revenue curve), rho* equals the isolated stationary value
0.53213640314015068297138781439047845108090066... . This is a research draft
to be independently checked. No assertion of peer review, formalization
or scientific priority is intended.

Different convention, different theorem (Section 49, p. 38): if regularity
means concavity of the polygon interpolating posted-price revenue points
across gaps in finite supports, with the support unknown, the optimal
ratio is ZERO. The proof needs only two support points and no computer.

The manuscript supplies the analytic proof; the code verifies specific
finite inequalities. Neither suffices without the other. The proposed
exact optimum is defined by the isolated root in Sections 6 and 7, not a
rounded parameter vector. The lower bound uses a universally truthful
auction. The upper bound also permits truthfulness in expectation.

Replay all certificates (tested on Linux/x86-64, CPython 3.12.16, GCC
14.2, python-flint 0.9.0; replayed again on 18 Dec 2026 with CPython 3.12.3,
GCC 13.3, python-flint 0.9.0, see logs/). Run from this directory. With Python 3.11+
and g++ supporting C++20 and __int128:

    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0
    sh replay.sh

With OpenMP, optional parallelization of the largest independent
subtrees only:
    OMP_NUM_THREADS=4 USE_OPENMP=1 sh replay.sh

No network is needed once dependencies are installed. Expect minutes,
not milliseconds, especially for band.cpp. C++ requires IEEE binary64
round-to-nearest and correctly rounded sqrt; use normal assertions,
no fast-math and no contraction. Do not disable Python assertions or
pass -DNDEBUG. For the optional LaTeX build, run tectonic auction-proof.tex in ../paper.

Files and output landmarks:
  saddle_certificate.py  Arb isolated root, upper bound, local checks.
    Markup subranges: 626 leaves; root and ratio printed as balls.
  candidate_outer.py     Rational outer regions and 22 middle q intervals.
  localization.py        Arb localization; 1491 and 448 accepted leaves.
  single_hessian.py      Arb center and positive principal minors.
  single.cpp             Tail and one-knot: 37855 and 141147 nodes.
  local2.cpp             Terminal localization: 105261 nodes.
  bpeak.cpp              Smooth peak exclusion: 431973 nodes.
  pen.cpp                Integral upper bounds: 511 nodes plus x >= .27.
  band.cpp               Last 4D estimate: 1753193 nodes, depth 35.

Optional intermediate lower bounds (also included in replay.sh):
  certificate_5301.py    Independent .5301 proof, 20 intervals.
  outer.py + inner.cpp   .5317 proof (59697 accepted inner leaves).

The four-variable check starts from the localization of Section 36,
the necessary inequalities in Sections 35, 42 and the class theorem in
Section 30. Notes on variable names in band.cpp:
  k = 1 - g; K = g*a; l = g*K; x=s(K)/T(a); theta=(zeta-l)/(K-l).
  Xview::V(t), Y(t) in normalized coordinate t refer to V(z), V(z/g)
  with z=K*(g+k*t). R0 is Section 39's R. plus is a lower bound for R_+.
  tail, where used in earlier tests, denotes mathcal T, not T(z).
  mslack=n; roomleft=capacity1-kappa(a)*n; capacity0=kappa(.58)*n;
  capacity1=Xmax-J_a-I_V. Whi and -Wlo are affine endpoint bounds on
  Delta before applying the smaller capacity. zslack = Z'.
  Lower and upper enclosures are intersected with centered derivative
  estimates. The parameter 'Hess' can be off once second derivatives are
  no longer needed. Variables in different C++ files have local scope.

Two limitations on the positive-ratio result:
  * The convention is not regularity after interpolation across support
    gaps or ironing of otherwise nonconcave quantile curves.
  * This is not a claim that the particular normalized three-triangle
    law defeats every absolute-reserve auction on that law alone.
    See Section 8 on rescalings and atomless approximations.

Primary starting points and earlier work are cited on page 11.

Revision 2 (37 pages) gives a direct tie-sensitive upper bound in Section 30
so no smoothing leaves the three-triangle subclass. It expands Sections 37
and 40, adds equality and stability arguments in Sections 46-48, and
includes two optional implementation checks. The main verifier is unchanged.
The same exact result is proposed; this revision supersedes the 34-page draft.

Revision 3 (44 pages) integrates the separate discrete regularity theorem
and the optional addendum on allocation rigidity, exceptional prices
and nonattainment of a proper least-favorable prior (pp. 39-44).
This package supersedes revision 2 and the standalone addendum. No
executable verifier changes.

Optional implementation checks, not needed in the main proof:
    python3 pad_replay.py
Uses a different 16-ULP pad and altered subdivision/search settings for
the five main C++ files (terminal search: 1,707,915 nodes). This is a
sensitivity check of the same underlying proof and source, not independent
mathematical verification.
    python3 -m pip install mpmath==1.3.0
    python3 band_audit.py
Compares 10 values and 40 derivatives at each of 10 selected parameter
points against a separate calculation using 65-decimal working precision,
direct numerical integration, and complex-step derivatives. All 500
comparisons passed. This numerical audit of the formula translations is
not itself a proof over the full parameter range.

Revision 4 (18 December 2026) changes attribution text only: page 1 now
credits the upper bound to Anunrojwong [1, Prop. H.3] and states that the
new contribution is the matching lower bound; page 11 adds reference [5]
(Hartline's survey, which lists the problem as open); page 38 notes that the
two-point family is the classical long-shot example and, as of 19 December
2026, cites the Bernoulli argument of Allouah-Besbes [3, Lemma 2]. No mathematical
statement, proof step or verifier file changed, and the pagination of all
44 pages is unchanged, so every page reference remains valid.
