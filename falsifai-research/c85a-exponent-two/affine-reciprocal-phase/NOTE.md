# Reciprocal-phase affine deformation: exact all-center gauge and ordered-derivative obstruction

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, December 15, 2026. Scoped research note, not a new universal commutator bound or catalogue record. Independent external review, claim-specific native execution and kernel certification pending. Credit Tao's block template and André Röhrig's cycle matching ([PR803](https://github.com/teorth/optimizationproblems/pull/803)). Follows the original [sector/mixed-length note](https://github.com/zpsparks2026/optimizationproblems/blob/b84f60219e7d7a70099be07b594bd0dad3e64562/falsifai-research/c85a-exponent-two/sector-mixed-length/NOTE.md) and [rooted-walk differential recurrence](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md). Standard interpolation, geometric-series and commutator identities are not asserted novel. No third-party source redistributed.

## 1. A genuine affine, phase-changing escape from the scalar sector barrier

Let N>=2, a_v=exp(2 pi i v/N) for v=0,...,N-1. Move all vertices coherently by the affine pencil b_v(t)=a_v+t/a_v. For |t|<1, all b_v remain distinct since for v!=j,

    b_v(t)-b_j(t)=(a_v-a_j)(1-t/(a_v a_j)).

Define F_v(t)=prod_(j!=v) (a_v-a_j)/(b_v(t)-b_j(t)), the ratio of old to new barycentric denominator at every center v. Since the set of 1/(a_v a_j) over all j is precisely the set of Nth roots of unity,

    F_v(t) = (1-t/a_v^2)/(1-t^N).

The vertex-dependent gauge (1-t/a_v^2)^(-1) therefore gives the SAME corrected function at every center:

    G_v(t)=F_v(t)/(1-t/a_v^2)=1/(1-t^N).
    [t^k]G_v(t)=0 for 1<=k<N;
    sup_(|t|<=r) |G_v(t)| <= 1/(1-r^N) <= 1/(1-r^2), 0<r<1.

The gauge itself has norm bounded by 1/(1-r), independent of N. It is the inverse derivative of the map z -> z+t/z evaluated at a_v. This is an actual coherent vertex perturbation, not a set of independently chosen factors at different centers. The phases do not lie in a common fixed acute sector. In particular it meets the scalar uniform-disk and high-order-cancellation requirements after the explicitly stated vertex-dependent correction, without mixed lengths or large signed variation.

For arbitrary subset S excluding v, the analogous product is

    F_(v,S)(t)=prod_(j not in S)(1-t/(a_v a_j))/(1-t^N).

Thus the complementary numerator may have degree N-|S|; the complete-block gauge does not supply uniform bounds for arbitrary short prefixes. If one insists on a nested chain of complete regular polygons with a fixed common center *vertex* on the unit circle, their cardinalities divide successively: rotating the vertex to 1 makes every polygon exactly the group of roots of unity of its cardinality. Each strict inclusion at least doubles the cardinality. This prevents obtaining complete-polygon cancellation for every consecutive prefix length on a single such arm.

## 2. Why an ungauged all-center flat first jet cannot arise from a nontrivial affine shift

For arbitrary distinct complex labels a_1,...,a_N and slopes h_1,...,h_N, consider the affine displacement a_v+t h_v. Its normalized residue first derivative is minus

    (Dh)_v = sum_(j!=v) (h_v-h_j)/(a_v-a_j).

Interpolate the slopes by the unique polynomial p of degree <=N-1. Put S_l=sum_j a_j^l. For the monomial p(x)=x^d, d>=1, the row value is evaluation at a_v of

    Q_d(x)=sum_(l=0)^(d-1) S_l x^(d-1-l) - d x^(d-1).

Its degree is d-1 with leading coefficient N-d !=0. This follows directly by factoring the divided difference and removing the j=v term. Constants map to zero. Consequently D has kernel exactly the constant slopes and image exactly evaluations of polynomials of degree <=N-2 (triangular basis). If Dh is a constant c, p has degree <=1, with slope c/(N-1). In particular flat first jets at all centers force a common translation, and identical nonzero first jets force a common scaling plus translation. This proves a precise limitation on ungauged affine phase-cancellation proposals, irrespective of the complex geometry. The reciprocal construction escapes by using a nonconstant vertex gauge, not by violating this identity.

## 3. Actual full-block operator inverse transport, not just entrywise scalar bounds

On a Hilbert direct sum of N possibly infinite-dimensional summands, let A be the diagonal unitary with scalar blocks a_v I. Let B(t)=A+t A^(-1) and delta_A(X)=[A,X]. On the bounded-operator Banach space define M(Y)=A^(-1) Y A^(-1), an isometry with M^N=I. Direct expansion gives

    delta_B=(I-tM) delta_A,
    (I-tM)^(-1)=sum_(k>=0) t^k M^k
               = (sum_(k=0)^(N-1) t^k M^k)/(1-t^N),
    ||(I-tM)^(-1)|| <= 1/(1-|t|).

All maps preserve the zero-block-diagonal subspace. If R_A is a right inverse there for delta_A, then R_A (I-tM)^(-1) is a right inverse for delta_B, bounded in actual full operator norm by ||R_A||/(1-|t|). This is a genuine operator transfer for the relative affine perturbation, uniform in block size and Hilbert multiplicity; no conversion of entrywise estimates to operator norm is assumed. It does not eliminate the original gap inverse: a block from adjacent distinct eigenvalues gives ||R_A||>=1/(2 sin(pi/N)) for any right inverse on this subspace (the output block is forced). Hence the absolute inverse still grows at least linearly in N.

Nor is the identity a license to replace t by a noncentral operator T: if B=A+A^(-1)T then exactly

    [B,X]=[A,X]-A^(-1)[A,X]A^(-1)T+A^(-1)[T,X].

The additional term can be nonzero even when [A,X]=0, for example on a single outer block with T=diag(1,0), X the 2x2 matrix unit E12. The scalar identity cannot be used without controlling this term.

## 4. Actual ordered derivative insertion obstructs extending the scalar gauge naively

Fix a rooted simple cycle of N distinct unit-circle labels, root a_v, visiting the other N-1 vertices in order a_(j_1),...,a_(j_(N-1)). Put g_k=a_v-a_(j_k). Allow arbitrary holomorphic/formal scalar deformations g_k(z)=g_k+O(z) independent of a formal scalar parameter tau, e.g. the reciprocal affine pencil with t=t(z)=O(z). Let L_k=g_k(z)+tau z^3 d/dz. All inverses below exist coefficientwise by triangular induction since g_k!=0; no analytic convergence assumption is needed. For the ordered cycle define recursively f_0=1, f_k=L_k^(-1)(z f_(k-1)), and P=z f_(N-1), suppressing constant edge weights. This is exactly the single-cycle ordering in the pinned rooted-walk recurrence, with diagonal corrections held fixed independently of tau.

The coefficient of z^N in P is C=prod g_k^(-1). Differentiating the inverse at tau=0 inserts -g_k(z)^(-1) z^3 (d/dz) g_k(z)^(-1) at its actual location. For the coefficient of z^(N+2) in the derivative, only the degree-zero gaps and the leading monomial z^k before the k-th insertion can contribute: the derivative raises degree by two and every positive-degree gap correction raises it further. The relative coefficient is therefore exactly

    [z^(N+2)] (partial_tau P)|_(tau=0) / C
       = -sum_(k=1)^(N-1) k/g_k.

Since Re(a_v/(a_v-a_j))=1/2 for distinct unit-circle labels,

    Re(a_v sum_(k=1)^(N-1) k/g_k) = N(N-1)/4.

Thus the absolute coefficient is at least N(N-1)/4, for every visiting order and every deformation g_k(z)=g_k+O(z) independent of tau. Multiplying by a tau-independent normalized gauge 1+O(z) does not change this first derivative coefficient, since all earlier tau-derivative coefficients vanish. This rules out treating the entire differential recurrence as a commuting scalar product merely because the static corrected products are flat. It does NOT rule out a tau-dependent gauge, changes in edge weights, jointly solved diagonal corrections that depend on tau, mixed cycles, or the actual tau=1/n regime where the lowest-order factor tau*N^2 can be small. In particular it is not a universal commutator lower bound.

## 5. Audit and next obligation

Run node check.js for original exact finite-field and integer supporting controls. The modular tests take primes p=1 mod N, verify complete and complementary products, pairwise affine differences, the conjugate-pair analogue of the ordered derivative real-part identity, and reject omission of the center gauge. The integer tests verify the arbitrary-label divided-difference monomial identity and historical C030 scalar bounds. These are supporting algebraic checks only; the complex and operator assertions are proved analytically above. No independent external review, substantive native execution or Lean kernel claim is made.

The historical [C030 proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) was reread: the Cuntz TL=I-E identity, complete weighted norm and 1-1/(8n) contraction, last-row source invariant ball, actual nonlinear Lipschitz factor 1040/4096, residual and H^n-to-H unitary transfer are internally consistent. This is same-agent review, not external verification. Catalogue on December 15 still lists historical 2*, PR681 merged, while PR803 is open claiming exponent one; its stronger O(log(1/epsilon)) endpoint is explicitly open. A targeted Feng same-scope PR search found zero results, not exhaustive. No improved universal bound follows from the new result. The strongest prior provisional quantitative bound O(s(log s)^2/log log s), s=log_2(1/epsilon), is unchanged.

Next: incorporate a tau-dependent diagonal gauge and all-root derivative insertions into the actual two-partition nonlinear system, not merely the static complete-polygon identity. In particular account for the common root correction w_y, for which relative affine deformations do not supply a cancellation, and the noncentral commutator term in Section 3. Preserve previous evidence and seek actual independently admitted C048/C039 native replay; no new record or release claimed.
