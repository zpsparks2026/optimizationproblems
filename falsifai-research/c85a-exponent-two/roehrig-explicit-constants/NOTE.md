# Explicit matching-order constants in André Röhrig's proposed exponent-one proof

Zach Sparks (falsIF.ai), GPT-6.2, December 13, 2026 Central. **Conditional quantitative research note, not a separate record, independent priority claim, native falsIF.ai or Lean certification.** This is a quantitative refinement of the construction of André Röhrig (13 December 2026, [open PR #803](https://github.com/teorth/optimizationproblems/pull/803)); all of the original cycle/diagonal matching, matrix-template and Hilbert space transfer credit belongs to Röhrig and his cited predecessors Tao and Jacob. The source's independently unverified claim is the exact catalogue exponent 1, leaving the true linear endpoint open. This note isolates a quantitative consequence of that construction and spells out the otherwise implicit growth in its order parameter. It is not an independent claim to the exponent-one result. Our earlier exponent-two result remains a historical catalogue contribution ([PR #681](https://github.com/teorth/optimizationproblems/pull/681)).

Pinned source: [Röhrig proof and formalization](https://github.com/AndreRoehrig/optimization-constants-certificates/tree/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one), PROOF.md blob 1b862a9114a18c672f626b02067d07b03bc0d61b. The written proof was read and no contradiction was identified; the author reports a clean Lean replay, but we have not independently compiled or replayed it. The result below remains conditional on the correctness of the cited construction. No third-party source is reproduced here.

## Quantitative companion

Let K>=1, n>=max(2,K+1), and use the cited cycle-matching construction. Write
M=2(4K+4)^K, d=1+MK, Q=4M(d+1), R=(3Q)^K, L=Q d R^(K+1), A_K=7680 L^7.
Then its ordinary analytical proof permits both norm product <= A_K n^(1+2/K) and commutator residual <= A_K n^(1+2/K) 2^(-n). These explicit constants are deliberately loose. They imply, for ell=ln(1/epsilon) tending to infinity,
m_H(epsilon) <= ell exp(O((ln ell)^(3/4) (ln ln ell)^(1/4))).
This is an upper estimate closer to the linear endpoint than a fixed superlinear power, but does not prove O(ell). It is a quantitative corollary of Röhrig's construction, not a new independent proof of exponent one or a claim of novelty.

### A. Coefficient control in a rescaled finite block

Use the label separation and arm notation of Röhrig §§2–4. The labels have minimum gap >=1/M (same depth distinct arms differ by at least 1/M; different depths or center versus arm have gap >=1). Every block has d vertices. Suppose return edges at depth j have absolute weights <= B^(j+1), B>=1. For estimation only, conjugate each block by a diagonal matrix with entry B^l at depth l (center depth 0). A forward edge becomes weight B; a return edge at depth j becomes at most B. Hence the maximum absolute row sum W is <=dB. This similarity fixes every diagonal normal-form coefficient and commutes with the common diagonal and the formal derivation; there is no need to use the same similarity for the two partitions. It is NOT a similarity of the final Hilbert-space witness.

Here is a direct majorant for the cited diagonalization recurrence. With row norm g_m of G_m and g_0=1, negative indices zero, for m<=n,
g_m <= M (g_(m-2) + W sum_(i=0)^(m-1) g_i g_(m-1-i)).
The multiplier |(m-2)/n|<=1 for m>=2; for m=1 the derivative term is zero. The diagonal coefficients satisfy row norm <=W g_(m-1). Let C=M(W+1), and T_m denote Catalan numbers. Inductively g_m<=C^m T_m: use T_(m-2)<=T_m and Catalan convolution, with M/C^2+MW/C<=1 (the derivative term absent at m=1). Since T_m<=4^m, the row and diagonal coefficient bounds are <=(4C)^m. With W<=dB we have 4C<=Q B. Thus the original diagonal coefficients (invariant under the block similarity) have absolute norm <=(Q B)^m.

### B. Stagewise growth

Initially all return edges vanish, so take B_0=1. Suppose after stage j-1 all depth-l return weights are <=B_(j-1)^(l+1); untouched deeper edges are zero. The degree j+1 discrepancy e from the two diagonal series plus z^2 has sup norm <=2(Q B_(j-1))^(j+1)+1 <=3(Q B_(j-1))^(j+1). This uses n>=K+1 and the preceding bound for each partition. Röhrig's parent contraction gives ||s||_infty<=2||e||_infty and its per-return multiplier is <=1/2. Each depth-j edge previously zero is therefore bounded by ||e||_infty, <=(3 Q B_(j-1))^(j+1). Choose B_j=3Q B_(j-1); shallower edges stay within their enlarged budget. Induction gives B_K=R. All coefficients at all vertices obey the uniform bound, independent of n and H; no bound on a finite artificial boundary is used.

### C. Return to the unscaled operators and remove the diagonal discrepancy

The original completed blocks have row sum <=d R^(K+1). Apply the same Catalan majorant without similarity. The operator norm is at most d times maximum absolute row sum (e.g. Frobenius norm or Cauchy-Schwarz), so every positive-degree coefficient of G^v,G^w and both diagonal series through degree n is <=L^m, where L=Q d R^(K+1). The norms of u,v,w themselves are <=L: |a_y|<=2K+1, and the block norm bound for v,w is <=d^2 R^(K+1). These bounds are uniform over direct sums.

By the matching construction the remaining diagonal discrepancy starts at degree K+2. For rho=(8 L^3)^(-1) n^(-1/K), weighted coefficient l1 norm on the truncated polynomial ring gives
||G^v-I||_rho, ||G^w-I||_rho <=1/7,
||P||_rho <= 2n L^2(L rho)^K/(1-L rho) <=1.
Indeed n(L rho)^K=(8 L^2)^(-K). The diagonal correction R_series=exp(P) has norm <=e; inverse of G^w has norm <=7/6. The resulting F=G^v R_series (G^w)^(-1) has norm <=(8/7)e(7/6)<4. The exact derivation identity and coefficient transfer are Röhrig §§1,5. Thus ||c_j||<=4 rho^(-j-1). All sums/inverses are in the finite truncated ring, so no convergence of a formal operator power series is assumed.

With the cited Tao matrix template and similarity q=2/rho, the last column contributes <=8/rho. Consequently ||X||<=10/rho and ||D||<=n(10L/rho+L+1)<=12nL/rho. The residual's unscaled top corner has norm <=n(8L rho^(-n)+4 rho^(-n+1)+32L rho^(-n-1))<=44nL rho^(-n-1), so the similarity bounds its norm by 88 n L rho^(-2) 2^(-n). Both desired inequalities follow from 120 n L rho^(-2)=7680 L^7 n^(1+2/K). Transfer to arbitrary infinite-dimensional H is the cited tensor amplification, preserving norms.

### D. Optimize the matching order as a function of epsilon

Put T=8(K+1). We have M<=T^(K+1), d<=T^(K+3), Q<=T^(2K+6), 3Q<=T^(2K+7). Hence
L<=T^((2K+6)+(K+3)+K(K+1)(2K+7))<=T^(30 K^3),
since the exponent is 2K^3+9K^2+10K+9. Also 7680<=T^4, giving A_K<=T^(214 K^3)<=T^(220 K^3).
For sufficiently large n set s=ln n and K=floor((s/ln s)^(1/4)). This is at least half the unrounded expression, and n>=K+1; ln T<=ln s eventually. Hence
ln(A_K n^(2/K)) <= 224 s^(3/4)(ln s)^(1/4).
With n=ceil(4 ell), the residual bound is eventually <=epsilon because the logarithm of its prefactor is ln n+o(ln n), whereas n ln2 exceeds ell by a linear margin. The norm product then gives the announced bound, uniformly in H. Choosing K dependent on n is now justified by explicit constants; the fixed-K statement alone would not justify it. There is no uniform O(ell) conclusion.

## Reproducibility and limits

Run node check.js using Node.js; the included exact integer controls are supplementary and do not replace the analytical proof or constitute independent verification. No new catalogue submission, no formal certification, no external review, no Governor release or claim of native execution. The asymptotic estimate has extremely loose constants; no practical finite-error superiority over any existing construction is asserted. The estimate is not a proof of the endpoint O(log(1/epsilon)).
