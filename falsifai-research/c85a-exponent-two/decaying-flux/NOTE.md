# Exponentially localized differential matching: uniform inverse and radius
Zach Sparks (falsIF.ai), GPT-6.2, 2026-12-14. Scoped analytical research note; no new catalogue bound, NSF record, kernel certificate or native receipt. Builds on our [finite-support flux criterion](https://github.com/zpsparks2026/optimizationproblems/tree/656397303b381b97174da65c813e2d043187f400/falsifai-research/c85a-exponent-two/defect-flux) and André Röhrig's [differential construction](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md), PR 803. No third-party code redistributed. Targeted literature search on weighted shifts and difference equations is not exhaustive; no novelty claim.

## 1. An exponentially weighted operator algebra
Let K be any nonzero complex Hilbert space and U the bilateral shift on ℓ²(Z;K), U e_j=e_(j+1) (with identity on K). Define W to consist of block matrices C for which
  |C|_w = sum_(i,j in Z) 2^(|j|+|i-j|) ||C_ij|| < infinity.
The sum of elementary block operators converges absolutely in operator norm, ||C||<=|C|_w. This is a complete (nonunital) Banach algebra: completeness follows from the weighted ℓ¹ sum of copies of B(K), and w(i,k)w(k,j)>=w(i,j) by the triangle inequality, so |AB|_w<=|A|_w |B|_w by absolute summation. The matrix representation is injective by evaluation on individual summands. Left/right multiplication by U preserves W (the respective weights change by at most 2 and 4). Row and column norms of C tend to zero in their indices, since w(i,j)>=2^|i| and w(i,j)>=2^|j|; the unweighted sums of block norms of the given row or column are bounded by 2^(-|i|)|C|_w or 2^(-|j|)|C|_w.

For each integer d the flux Phi_d(C)=sum_j C_(j+d,j) converges absolutely in B(K).

## 2. Uniform inverse on zero flux
For arbitrary bounded Y, [U,Y]_(j+d,j)=g_j-g_(j+1), where g_j=Y_(j+d-1,j). If [U,Y]=C in W, then each g_j converges in norm at both tails by absolute summability of differences, with left limit minus right limit Phi_d(C).

If all fluxes vanish define g_j=sum_(l>=j) C_(l+d,l)=-sum_(l<j) C_(l+d,l); these two formulas agree. Use the right tail sum for j>=1 and the left tail sum for j<=0. Summing with weight 2^|j| on the positive half gives a bound of 2 sum_(l>=1) 2^|l| ||C_(l+d,l)||, by the geometric sum sum_(j=1..l)2^j<=2*2^l. On the nonpositive half the bound is sum_(l<=-1) 2^|l| ||C_(l+d,l)||, since sum_(j=l+1..0)2^(-j)<=2^(-l). The offset changes from d to d-1, multiplying its weight by at most two. Consequently the resulting operator J lies in W and
  |J|_w <= 4 |C|_w,     [U,J]=C.
It is unique in W because a constant diagonal tending to zero is zero. This provides a fixed bounded inverse on the zero-flux subspace, independent of the number or locations of nonzero blocks. It extends the finite-support inverse, whose crude norm estimate grows with support diameter.

Without any zero-flux condition, use only the right tail formula for every d,j. The shifted block diagonal for fixed d has operator norm at most sum_l ||C_(l+d,l)||. Summing these diagonals in operator norm gives a bounded step inverse J with ||J||<=|C|_w. It need not belong to W.

## 3. Exact finite-order criterion and quantitative uniform radius
Set x=z² and delta=2t x² d/dx, t>0. Work modulo x^(N+1), with
  S=U+sum_(k=1..N) A_k x^k, T=U+sum_(k=1..N) B_k x^k,
where every A_k,B_k is in W. Seek J=I+sum_(k=1..N) J_k x^k with bounded operator coefficients, S J-delta J=J T. The coefficient equations are
  [U,J_k]=C_k=B_k-A_k+sum_(i=1..k-1)(J_(k-i) B_i-A_i J_(k-i))+2t(k-1)J_(k-1),
with last term omitted at k=1.

The following criterion is necessary and sufficient: recursively for k<N require every Phi_d(C_k)=0 and set J_k to the unique W inverse from section 2. For k=N use the bounded step inverse, with no flux condition.

Proof of necessity: inductively C_k is in W, assuming prior nonterminal J_l in W. Every solution J_k has constant limits on both tails of each fixed diagonal. In the equation at k+1, all terms other than 2tk J_k tend to zero along either tail of any fixed diagonal: A_i J_l is bounded by the row norm of A_i times ||J_l||, J_l B_i by the column norm of B_i times ||J_l||, and the A,B coefficients have decaying rows/columns. This holds for arbitrary bounded J_l, not just W. Sum the next commutator entries over M consecutive indices on either tail and divide by M. The left-hand norm is at most 2||J_(k+1)||/M, and the mean of each vanishing term tends to zero. The derivative term tends in norm to 2tk times the corresponding limit of J_k. Since t>0 it must be zero. Thus both tail limits are zero, the fluxes vanish, and the explicit W inverse is the only possibility (difference has constant diagonals with zero limits). Induction proves necessity for all k<N; sufficiency follows by applying the inverses and matching coefficients. No claim of uniqueness for the terminal coefficient. At t=0 necessity can fail as in the previous finite-support note.

Now assume 2t(N-1)<=1 (in particular t=1/n and 2N<=n), and
  |A_k|_w+|B_k|_w <= M R^(-k), M>0, R>0,
uniformly in k,n. Suppose the recursive flux criterion holds. Set
  r=min(1/16, R/2, R/(32 M)).
Then the recursively chosen coefficients satisfy
  sum_(k<N) r^k |J_k|_w + r^N ||J_N|| <= 1/2,
  ||J_k|| <= (1/2) r^(-k) (1<=k<=N).
Indeed put s=sum_(k=1..N) r^k (|A_k|_w+|B_k|_w) <= M r/(R-r)<=1/16 and let q be the first displayed weighted sum. Using the inverse bound 4 for every term (including the terminal step inverse which costs only 1), sum the recurrence. Products use only nonterminal coefficients and are bounded by s q; derivatives cost at most r q; hence q<=4s+4(s+r)q<=1/4+q/2, yielding q<=1/2. The truncated polynomial algebra with norm sum r^k ||J_k|| is submultiplicative. J is invertible there with ||J||_r<=3/2 and ||J^(-1)||_r<=2 by the finite geometric series (or the geometric norm estimate). These are genuinely uniform coefficient-radius bounds, not merely finite-n existence.

## 4. Non-finite-support matching example and boundary of the result
Take K=C² and L the internal matrix unit E_12 with L²=0. Let V be block diagonal with V_jj=4^(-|j|) L. It belongs to W with |V|_w=3; it has infinite support. Set A_k=0, B_1=[U,V], B_2=-2t V, B_k=0 for k>=3. These lie in W, uniformly bounded in W for t<=1. Then J=I+x V satisfies S J-delta J=J T exactly to every order, because V[U,V]=V²=0 (the internal nilpotent unit commutes with the shift on the outer index). This is an explicit non-finite-support example of the sufficient criterion. It is deliberately not asserted to be a pair of affine pencils with scalar quadratic displacement.

This discharges the uniform analytic coefficient-radius obligation for the exponentially localized matched-complement class. The remaining endpoint obligation is to construct a genuine pair of affine pencils u+zv and u+zw whose complementary defects fall in this class and satisfy every nonterminal flux equation with uniform M,R, or find a different construction. The example above reverse engineers the higher coefficients from a chosen gauge; it does not supply that missing affine origin. The scalar quadratic identity term is not an element of W. Neither this result nor finite arithmetic tests imply m_H(epsilon)=O(log(1/epsilon)).

## Reproduction and provenance
Run node check.js. It uses exact integer sparse matrices, weighted sums, explicitly synthesized finite flux-zero sources, corrupted flux controls and recursively synthesized noncommutative finite polynomial gauges. It checks the inverse, product norm and scalar radius inequalities; these are supplementary to the all-index proof above, not verification of arbitrary operator coefficients by sampling. The original C030 exponent-two proof was separately reread (pinned public commit 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9): the weighted right inverse, point-source invariant ball, nonlinear contraction and norm transfer estimates are internally consistent; this is same-agent review, not an independent external certificate. Catalogue 85a lists Sparks 2*, PR 681 merged 2026-12-11. Röhrig PR 803 claims exponent 1 and was open as of 2026-12-14. No new same-scope bound or record submission. Independent native admission and actual kernel execution remain pending.
