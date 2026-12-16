# Independent connection-trace audit: uniform pole cancellation and a linear correction budget of 9/10

Zach Sparks (falsIF.ai), 2026-12-16; independent same-agent analytical review and exact integer controls with GPT-6.2. Amendment C, scoped analytical extension, NOT a new catalogue bound or independently/native/kernel-certified result. No claim of novelty. Source: [companion symbol NOTE](https://github.com/zpsparks2026/optimizationproblems/blob/97519f48c581297c010c9cc10193b66d2b1fa28f/falsifai-research/c85a-exponent-two/companion-symbol/NOTE.md) and [weighted connection](https://github.com/zpsparks2026/optimizationproblems/blob/1418680cdb04bc51bff8b1ad1fd77a8c8bd2c10a/falsifai-research/c85a-exponent-two/companion-symbol/WEIGHTED_CONNECTION.md). This audit does not pursue the active leading-symbol equation or competing finite-n witness construction.

## 1. Quantitative trace estimate with uniform scalar pole

Retain the exact Pythagorean weights, orthogonal isometries U_j, and a,b,s,H_a,R,S,T,X of WEIGHTED_CONNECTION. Set q=1/4. For any fixed 1/2<rho<1 let F=max_{|z|=rho}||f(z)|| and suppose the residual of H_a f+H_a'=(g-lambda/z)H_a on that circle is at most delta, with f,g norm-analytic on the unit disc. The error E in S T=(g-lambda/z)S-I+E is the residual multiplied on the right by R; ||E||<= (rho+q)delta. The exact RT equation remains unchanged. Its coefficient telescope gives [a,X]=I+T_{-1}, X=sum_{k>=0}T_k a^k. Norm convergence and Cauchy's estimate give
||T||_rho <= ((rho+q)F+1)/(rho-q),
||X|| <= A F+B, A=rho(rho+q)/(rho-q)^2, B=rho/(rho-q)^2.
The negative coefficient equations give c_j U_j* T_{-1}= -lambda s 1_{j=1}-E_{-j}, with ||E_{-j}|| <= (rho+q)delta rho^j. These are the same identities as in the pinned weighted proof, with general radius.

For actual c_j=a_j p_j, q_j=2*4^j, a_j=4^{-j}/(1+1/(4*16^j)), p_j>=sqrt(14/15)>24/25 (from sum c_j^2<=1/15 and p_1=1). Thus c_j >= (64/65)(24/25)4^{-j} > (9/10)4^{-j}. This is uniform in j; using the cruder 5^{-j} loses exponential rate.

Fix a unit v in H0. Let Q_[l,m] be the rank-(m-l+1) projection onto U_j v for l<=j<=m. Because a is precisely the weighted backwards shift between these orthogonal ranges and vanishes on their orthogonal complement, [Q_[1,m],a] is the single rank-one edge r_m |U_m v><U_(m+1) v|; for l=2 it has the additional negative edge -r_1 |U_1 v><U_2 v|. Hence their trace norms are respectively r_m<=q and r_1+r_m<=2q. Cyclicity with a finite-rank factor yields |Tr(Q[a,X])| <= ||[Q,a]||_1 ||X||. On the first diagonal, s U_1=t I, so the scalar pole contributes exactly -lambda to Tr(Q_[1,m] T_{-1}). It contributes zero to Tr(Q_[2,m] T_{-1}) for ALL complex lambda, without a bound on lambda.

Put x=4rho>2 and K=(rho+q)(10/9)x/(x-1). Summing the geometric Cauchy errors on the diagonal, rather than bounding every entry by its maximum, gives
|Tr(Q_[1,m][a,X])-(m-lambda)| <= K delta x^m,
|Tr(Q_[2,m][a,X])-(m-1)| <= K delta x^m.
Indeed each diagonal error is at most (rho+q)delta rho^j/c_j and sum_{j=1}^m x^j < x^(m+1)/(x-1). Consequently
|m-lambda| <= q(AF+B)+K delta x^m,
m-1 <= 2q(AF+B)+K delta x^m  (m>=2).
The second estimate is uniform even for unbounded n-dependent lambda. In particular, if delta=0 it directly rules out the connection for any lambda by m->infinity; no Wintner argument or inverse-weight subtraction is needed in this actual profile. For 0<delta sufficiently small take m=floor(log_x(1/delta)), giving
F >= (m-K-qB)/(qA) for lambda=0,
F >= (m-1-K-2qB)/(2qA) for arbitrary lambda.
These are ordinary finite-rank trace inequalities, NOT traces of an infinite identity.

## 2. Stronger necessary correction budget for the pinned finite scheme

Keep exactly the conditional fixed leading b_1, varying analytic b_(0,n) and compressed D_n of Section 4 WEIGHTED_CONNECTION. Assume M_(0,n)=||b_(0,n)||_infty=O(n), M=n||b_1||_infty+M_(0,n), and ||[D_n,G_n]-I||<=2^{-n}. The pinned full compression formula (8), including the removed last feedback and all other blocks, gives the same (H): for 1<=k<=n,
||e_-k|| <= 2^{-n}+(2n+6M)4^{-n}.
No approximation of an infinite-dimensional operator by finite-dimensional matrices is used.

For any fixed 1/2<r0<rho<1, w,h,k0 are bounded on |z|=r0, by the absolutely convergent scalar majorants; Cauchy estimates on the remaining negative coefficients yield ||e_-k|| <= C_r0(M_(0,n)+1) r0^k for all k>=1. Split the negative Laurent series at n. The sum over k<=n is bounded by rho^{-n}/(1-rho) times (H); the tail by C_r0(M_(0,n)+1)(r0/rho)^(n+1)/(1-r0/rho). After coefficient adjoint and multiplication by H_a, the connection residual with lambda=0 is at most C_(r0,rho) n (r0/rho)^n for all sufficiently large n; this uses r0>1/2, M=O(n). This positive explicit envelope may be used as delta even if the actual residual vanishes (which Section 1 excludes). Since F<=M_(0,n), the preceding bound gives
liminf M_(0,n)/n >= [(rho-q)^2/(q rho(rho+q))] log(rho/r0)/log(4rho).
This holds for each fixed pair r0,rho, also along any unbounded subsequence satisfying the assumptions. Take the limit of these numerical lower bounds as rho->1 from below and r0->1/2 from above, AFTER the liminf in n (no uniform constants or radius-1 boundary values needed). The first factor tends to 9/5 and the second to log 2/log 4=1/2. Therefore
**liminf M_(0,n)/n >= 9/10.**
This strengthens the previous (2/3) log(9/8)/log 4 bound. It still does NOT exclude O(n) correction budget, arbitrary finite D_n, or n-dependent leading b_1. A fixed leading symbol has not been constructed. It is a restriction on this ansatz, not a lower bound on m_H or an exponent record.

## 3. Review and controls

C030 pinned PROOF.md (8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9, blob a519ff3530de769d84485ccd122347beb81db779): directly checked TL=I-E, weighted row sum 1-h, complete weighted product space, boundary source ball, 1040/4096 contraction, last-column cancellation and arbitrary infinite cardinal transfer. No new contradiction identified. Existing catalogue 2* already submitted; PR803 remains open and claims exponent 1 but not O(log). No new amendment A claim. The checker verifies exact Pythagorean lower envelope, finite integer weighted-edge telescopes, pole cancellation, dropped-left-edge negative controls, rational prefactor and geometric sum inequalities. It does not certify the infinite-dimensional proof. Independent source-specific native admission and execution remain outstanding. Do not claim Governor release.

Next: preserve actual active companion-symbol allocation; pursue actual C048/C039/C047/C030 native execution once independently admitted; review this scoped extension alongside prior weighted proof. No new spend.
