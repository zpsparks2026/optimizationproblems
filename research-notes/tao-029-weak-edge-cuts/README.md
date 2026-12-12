# Weak-edge harmonic variance inequalities for 43-point spherical codes
Zach Sparks — falsIF.ai; GPT-6.2-assisted research, 2026-12-12.

**Scope:** necessary inequalities for any hypothetical 43-point spherical code in R^5 with distinct pair inner products <= 1/2. Not an unrestricted kissing-number improvement. No claim of novelty, external independent review, Lean/kernel certification, native receipt or Governor release. Candidate generation and two exact local verification methods were performed outside the native validator; native admission and execution remain pending.

Let F=sum_x xx^T, Q=tr((F-43I/5)^2). Let K,B,C count unordered pairs with inner product <= -4312/5000, -87/100, -99/100 respectively. For every row in coefficients.json, divide all integers by 10^8. The first entry is c0, next eleven entries c_k at degrees 1,3,4,5,6,7,8,9,10,11,12, last three entries wK,wB,wC. All c_k and weights are nonnegative. Each row proves
     
    Q + wK K + wB B + wC C <= (172/5)(1+42c0+sum c_k).

Proof: normalized Gegenbauer polynomials G_k for S^4 are positive definite (standard spherical harmonic addition theorem; see Delsarte, Goethals and Seidel, Spherical codes and designs, 1977). G_2(t)=(5t^2-1)/4. The exact piecewise polynomial inequality is

    c0 - G_2(t) - sum c_k G_k(t)
      >= (5/8) sum_j w_j 1[t<=threshold_j],  -1<=t<=1/2.

The included standard-library Fraction verifier proves strictly positive Bernstein coefficients after finite dyadic subdivisions of each of four closed interval hulls with the appropriate interior penalty, and separately checks the actual penalty at every endpoint. This covers the full continuum and discontinuities, not a sample. Summing over unordered pairs, positive definiteness and G_k(1)=1 give sum G_k >= -43/2. The identity sum G_2 = 5Q/8 - 43/2 follows by expanding tr(F^2). Substitution proves the stated bound, including every endpoint. Independent exact Sturm root counts using derivatives of Legendre polynomials instead of the recurrence reproduce all interval inequalities. No optimizer is needed to verify any row.

Reproduce with python replay.py (standard library), and optionally python sturm.py (SymPy). Local observed results: 36 rows, 592 Bernstein leaves, 7696 strictly positive coefficients, maximum depth 6; 144 independent Sturm interval checks and 180 endpoint checks; increasing the first weak-edge penalty by 1 is rejected. Coefficients were generated from a sampled numerical LP and rounded to rationals; exact continuous verification, not the optimization, is the proof.

The new rows are compatible with the existing exact 16-coordinate profile minimum: for each fixed (K,B,C) intersect the previous Q interval with all 36 affine upper caps. Preserve both closed endpoints and all original graph profiles. No implication of existence for a surviving profile. The previous profile graph restrictions and old harmonic cuts remain separate dependencies of any numerical comparison or global proof.

Current comparator: Tao catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44; Tomar's Oct 27 2026 preprint reports <=43, https://www.mefyi.com/papers/kissing-numbers-five-seven/ . This note does not improve that unrestricted result, and is not a catalogue submission.
