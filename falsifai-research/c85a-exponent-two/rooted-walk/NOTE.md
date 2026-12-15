# Rooted-walk differential contraction at the full residue radius

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, 14 December 2026 (Central; 15 December UTC). Provisional conventional analytical refinement, no external review, claim-specific native execution, Lean certification, Governor release or independent exponent-one priority. Credits: André Röhrig's cycle matching and Terence Tao's block transfer; pinned [harmonic transfer](https://github.com/zpsparks2026/optimizationproblems/blob/81f6c104aa3f4e9736df121278b7743a1014671b/falsifai-research/c85a-exponent-two/harmonic-transfer/NOTE.md), [global residue](https://github.com/zpsparks2026/optimizationproblems/blob/c38c75bf19eaac60781378eb1dfe7b5bff8201e4/falsifai-research/c85a-exponent-two/global-residue/NOTE.md), [interlaced geometry](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), [PR803](https://github.com/teorth/optimizationproblems/pull/803). No third-party code redistributed.

**Candidate theorem.** Uniformly on every infinite-dimensional complex Hilbert space, with s=log_2(1/eps) tending to infinity,

    m_H(eps) = O(s (log s)^3 log log s).

This removes the exponential matching-order threshold in the preceding O(s (log s)^5/(log log s)^2) proof. It is a quantitative improvement, not O(s), and does not improve the exponent over the earlier PR803.

## 1. Column-wise resolvent in a truncated coefficient algebra

Use the pinned interlaced two-arm geometry with K>=1, M=K+1, N=8K+1, ell=ceil(log_2 N), and tau=1/n with n>=M. Every directed edge either goes forward one level on an arm, or returns to the center from depth j with weight s_(c,j) P_j(c)/2. The forward weight is one. For each prefix cycle its nodes are distinct; P_j(c) is the product of gaps from the center to the other nodes, and center minimality gives |P_j(c)/P_j(x)|<=1 for each node x in the prefix. For any root y in its block the reciprocal gap sum H_y=sum_(x!=y)1/|a_y-a_x| is bounded by H0=5K ell, by the pinned harmonic estimate. The underlying vertex set and both partitions are unchanged.

Use the complete truncated coefficient-family norm ||f||_r=sum_m r^m sup_y |f_(y,m)|, with r=1/(100 sqrt(K ell)), q=4r^2. Write S(z)=sum_(j=1)^K sup_c |s_(c,j)| z^(j+1); then ||S||_r=||s||_r. Work modulo z^(M+1). For each fixed y let w_y be a positive-degree scalar series; impose g_y=1 and solve for all other components g_x of the y-column of the normalizing matrix via

    (a_y-a_x + w_y + tau z^3 d/dz) g_x = z sum_p B_xp g_p, x!=y.
    Phi_y(s,w)= z sum_p B_yp g_p.

Here the displayed operator means multiplication by the scalar gap plus multiplication by w_y plus the indicated derivative. Its inverse exists by a finite Neumann series because the perturbation raises degree; similarly the off-diagonal system has a unique solution by degree induction. Phi is the diagonal equation w=Phi(s,w). This is exactly the normalized differential recurrence (no approximation to the tau term). There are no self-edges, so all Phi have degree >=2. The sums below are finite after truncation.

Let W(z)=sum_m sup_y |w_(y,m)| z^m. On absolute coefficients the operator w_y+tau z^3 d/dz is dominated by multiplication by E(z)=W(z)+tau M z^2. Thus a normalized gap inverse (a_y-a_x) times the inverse operator above is majorized coefficientwise by (1-E/|a_y-a_x|)^(-1). Compositions with edge multiplication by z obey the same majorization (use coefficientwise absolute values; the actual operators need not commute). The product over any subset of distinct nonroot vertices is majorized by A=(1-H0 E)^(-1): expanding the product, the complete homogeneous polynomial of order k in nonnegative inverse gaps is at most their sum to power k. This argument also bounds telescoped differences by the corresponding positive majorant derivatives, because each power is a composition of multiplication/derivative operators and a difference replaces one factor at a time. The majorants are independent of y degreewise, so they control the sum of coefficient suprema, not merely a supremum of individual column norms.

## 2. Rooted walks and exact path grouping

Iterate the off-diagonal system in degree. Each term of Phi is a directed closed walk from y to y with no intermediate visit to y, one factor z per edge, and the indicated inverse operator at every internal vertex occurrence. In the graph of two forward arms with returns to their common center c, each simple directed cycle is a prefix and contains c. If y=c, all first-return walks are simple cycles. If y is on an arm, a first-return walk consists of one simple cycle containing y, rotated to start at y, with a (possibly empty) ordered sequence of simple cycles avoiding y inserted at its unique center visit. Indeed the walk from y first follows its arm to some return at depth j>=depth(y); from c it either follows the unique forward path to y, or traverses an avoiding prefix and returns to c. This gives a bijection and no multiplicity omission.

Factor out the scalar gap inverses. For a simple cycle C containing y the absolute constant multiplying z^(j+1) is |s_(c,j) P_j(c)/(2 P_j(y))|<=|s_(c,j)|/2. There are at most two such cycles of each length, hence the sum is dominated by S. For an inserted cycle C avoiding y, its internal denominator includes every vertex of C once (including the additional visit to c), giving the constant

    |s_(c,j)/2| * |P_j(c)/prod_(x in C)(a_y-a_x)| <= |s_(c,j)| H0/2.

The last inequality follows from partial fractions of 1/prod_(x in C)(lambda-a_x), evaluated at a_y, center minimality, and the reciprocal-gap sum. Again at most two cycles per length. Each root cycle and each inserted cycle has a distinct-vertex inverse product, majorized by A; for a repeated vertex across different cycles use a separate factor. Edge order and inverse order are retained in the actual path computation; only the scalar absolute majorant commutes. The total majorant for Phi is therefore

    F(S,E) = S A sum_(l>=0)(H0 S A)^l = S/(1-H0(E+S)).

The terms linear in S with no perturbation insertion and no extra loop give exactly the static residue R_y in the pinned global-residue note. In particular the majorant for Phi-R is F-S. For the difference of two inputs, expand actual walks and inverse series into words. Replace a source or a w factor one at a time, keep all other absolute factors majorized by the positive series at the larger norm bounds, and sum. Differentiating the positive scalar majorant therefore supplies Lipschitz bounds for Phi and Phi-R. More explicitly, for two inputs, one can interpolate along the straight line segment and use the termwise derivative of these finite polynomials; the absolute coefficient sum of each derivative is bounded by evaluation of the formal positive majorant derivative at the uniform norm bounds. This avoids taking coefficientwise maxima of different sources and accidentally doubling the radius.

## 3. A full-radius Banach contraction, including the differential term

On ||s||_r<=q, ||w||_r<=2q one has ||E||_r<=2q+tau M r^2<=9q/4 since n>=M. H0 q=1/500. Put d=1-H0(13q/4)>=99/100. Evaluation of the positive majorant gives

    ||Phi||_r <= q/d <2q,
    Lip_w(Phi) <= H0 q/d^2 <1/100,
    Lip_s(Phi) <= 1/d^2 <103/100.

So for each s the unique fixed point w(s) exists on the complete 2q-ball and is Lipschitz with constant <2. Because the leading residue R is exactly the unperturbed single-cycle term, the majorant F-S gives Lip_s(Phi-R) <= 1/d^2 -1 with w fixed, while Lip_w is unchanged. Therefore

    Lip(w(s)-R(s)) <= d^(-2)-1 + 2 H0 q d^(-2) <1/16.

This is a bound on the full coefficient-family norm for the actual differential equation, at the original radius r; there is no exponential n threshold or rescaling loss. At zero source there are no closed walks, so w(0)=R(0)=0. For the difference of the two partitions, the linear residue map has inverse norm <=2 by the pinned half-leakage parent-map argument. The nonlinear remainder of their difference has Lipschitz <=1/8. The source map s -> -L_linear^(-1)(z^2 I+Q(s)) has Lipschitz <=1/4 and value at zero of norm <=2r^2=q/2; hence it preserves the radius-q ball and has a fixed point. This matches every coefficient of the actual differential diagonal difference through M=K+1. Degree induction identifies the resulting diagonal with the normalized recurrence used in the transfer. The construction is on bounded coefficient families, not a finite-dimensional proxy.

## 4. Transfer and optimization

Use the permanent block balancing A0=2/r from the pinned harmonic note, giving b<=8/r=800 sqrt(K ell) for both operators and common unitary diagonal u. The source ball is the same as there. Extend the normalized recurrence to degree n using the actual tau=1/n; the pinned Fourier/Catalan estimate gives ||G_m||,||Lambda_m||<=L^m with L=10000 K sqrt(K ell). The split transfer uses rho=(8L)^(-1)(nL^2)^(-1/K), the truncated diagonal exponential, and the last-column operator identity. Its bound is

    B(n,K)=7680 L^(2+4/K) n^(1+2/K),
    ||D||||X||<=B(n,K), ||[D,X]-I||<=B(n,K) 2^(-n).

All inherited hypotheses (common diagonal, bounded operator families, matching through M, n>=M, coefficient bounds, arbitrary-H amplification) hold. Choose K=ceil(log_2 n), n>=4, so K+1<=n and n^(2/K)<=4. Then L^(4/K) stays bounded as K grows and L^2=10^8 K^3 ell. Therefore B=O(n (log n)^3 log log n). For sufficiently large s choose n=ceil(2s), since B<=2^(n/2) eventually. The claimed bound follows. Popa's lower bound and the earlier PR803 distinguish the exponent-one result from the still-open linear-log endpoint.

## 5. Evidence and limits

Run node check.js. Exact modular polynomial tests independently compare the direct off-diagonal recurrence with rooted-walk grouping for nonzero derivative, source and diagonal perturbations; exact scalar inequalities and a negative control supplement the analytic proof. Modular tests validate algebraic grouping only, not circular geometry or complex operator norms; those are the analytical inequalities above and in the pinned notes. No new catalogue exponent, NSF record, native receipt, independent admission, kernel or Governor release. The remaining target is reducing the K-dependent norm bound L (or replacing the transfer tail estimate), not the now-removed exponential differential threshold.
