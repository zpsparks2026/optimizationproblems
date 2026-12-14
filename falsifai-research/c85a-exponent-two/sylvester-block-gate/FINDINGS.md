# Quantitative obstruction to uniformly bounded finite-block differential matching

Zach Sparks (falsIF.ai), GPT-6.2, 2026-12-14. Restricted theorem, not a universal lower bound or catalogue record. Inspired by the two-partition finite-block differential intertwiner in André Röhrig's [PR #803](https://github.com/teorth/optimizationproblems/pull/803), pinned [written proof](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md) §1. No third-party source redistributed. Independent native and kernel verification pending.

## Proposition

Fix positive integers a,b,n, m=ab and n>=2m, 0<rho<=1. In a common Hilbert space let P,Q be orthogonal projections of ranks a,b with a common unit vector e. Suppose u,v,w are bounded, P reduces u,v and Q reduces u,w. Put U=||u||, V=max(||v||,||w||). Assume a truncated operator polynomial F(z)=I+sum_{j=1}^n F_j z^j satisfies, modulo z^(n+1),

    (u+zv+z^2 I)F - F(u+zw) = (1/n) z^3 F',
    ||F_j|| <= 4 rho^(-j), j=1,...,n.

Set r=rho/16 and C=2U+2Vr+r^2. Then necessarily

    n <= (64/165) sqrt(min(a,b)) (C/r^2)^(ab-1).

In particular a family with U,V uniformly bounded and rho bounded away from zero cannot keep even ONE intersecting pair of block sizes uniformly bounded as n tends to infinity. If both partitions have blocks of size at most d, then d=Omega(sqrt(log n)) under those uniform norm/radius hypotheses. This does not require distinct labels, diagonalizability, any gap hypothesis, or the center/arm arrangement.

## Proof

Let E=P H, G=Q H. Compress the identity to Z=P F Q as a map G -> E, writing A=u|E, B=u|G, V_E=v|E, W_G=w|G. Reducing projections give

    L(z)Z = (1/n) z^3 Z' mod z^(n+1),
    L(z)X = AX-XB + z(V_E X-X W_G) + z^2 X.

On the m-dimensional Hilbert-Schmidt space of rectangular matrices, L is a matrix polynomial whose quadratic leading coefficient is identity. Its determinant d(z) is monic of degree 2m. Its adjugate J(z) has degree at most 2(m-1). The polynomial identity J L=d I gives d Z = J (z^3/n)Z' in the truncated algebra. No invertibility assumption is involved.

Use the weighted coefficient norm ||Y||_r=sum r^j||Y_j||, with operator norm on the Sylvester maps and Hilbert-Schmidt norm on vectors. It is submultiplicative for compatible products, and truncation is contractive. We have ||L||_r<=C because left/right multiplication on Hilbert-Schmidt space costs at most the corresponding operator norm. Also ||J||_r<=C^(m-1). To prove the latter, identify the adjugate with the transpose of the (m-1)st exterior-power matrix in the signed complementary basis. The exterior power is the restriction of the tensor power to the alternating subspace, and weighted coefficient summation bounds its norm by ||L||_r^(m-1); transpose and fixed signed basis identifications preserve spectral norm. This applies coefficientwise, including m=1 (empty exterior power).

Let f(z)=<e,Z(z)e>, choosing the inner-product convention linear in Z. Its constant coefficient is 1, and ||f-1||_r<=4 sum_{j>=1}(1/16)^j=4/15. The truncated inverse of f exists with weighted norm <=15/11 by its geometric series. For derivative terms the rank bound ||P F_j Q||_HS<=sqrt(min(a,b))||F_j|| gives

    ||(z^3/n)Z'||_r
      <= (sqrt(min(a,b))/n) r^2 * 4 sum_{j>=1}j (1/16)^j
       = (64/225) sqrt(min(a,b)) r^2/n.

The scalar coordinate functional has Hilbert-Schmidt dual norm 1. Apply it to d Z=J (z^3/n)Z' and multiply by the truncated inverse of f. Since n>=2m the full determinant polynomial survives truncation and its leading term alone forces ||d||_r>=r^(2m). Hence

    r^(2m) <= (15/11) C^(m-1) (64/225) sqrt(min(a,b)) r^2/n.

Rearrangement gives the proposition. All inequalities are valid for arbitrary finite rectangular compressed blocks, and do not assume finite dimensionality of the full space.

For the asymptotic consequence, if n<2ab then d>=sqrt(n/2) already. Otherwise fix bounds U,V and rho>=rho0>0; then C/r^2=1+2U/r^2+2V/r<=C0 for a fixed C0>=1. With d>=max(a,b), n<=(64/165)sqrt(d) C0^(d^2-1). Taking logarithms gives log n<=O(d^2), with a constant depending only on U,V,rho0; this remains valid if C0=1 (use max(C0,2)). Thus d=Omega(sqrt(log n)).

## Significance and limits

The original block framework achieves a linear cost in n if u,v,w and the coefficient-growth radius can be held uniformly controlled. The theorem shows that a fixed-size finite-block differential matching design cannot achieve that sufficient condition, even with arbitrary complex block entries, repeated labels or alternative finite-graph topologies. Growing block sizes are necessary in this specific strategy. This is not a proof that the true endpoint m_H(eps)=O(log(1/eps)) is false, nor does it imply the norm product alone forces these auxiliary hypotheses. It does not rule out a growing-block construction with uniformly controlled norms and radius. Infinite block designs and other noncommutative methods remain viable.

The previous conditional graded-matching upper estimate remains unchanged. No new exponent submission, independent native claim, or Governor release. Run node check.js for exact supplemental determinant/adjugate, compression differential residual algebra, scalar inverse and negative controls. These finite identities are supporting evidence; the dimension-uniform estimate is the analytical argument above.
