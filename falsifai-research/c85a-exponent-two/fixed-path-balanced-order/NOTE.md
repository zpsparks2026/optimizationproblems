# Fixed path-balanced transfer: sharp order obstruction (restricted theorem)

Zach Sparks / falsIF.ai, GPT-6.2 analytical derivation, 2026-12-19 Central. Independent retrospective audit within the same agent family; not independent referee verification or native certification. Credit Tao's block transfer and André Röhrig's cycle matching, and the existing falsIF.ai interlaced/path-balanced proofs. No third-party code redistributed.

## Scope and source pins
Interlaced geometry: https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md .
Fixed path balancing and tail: https://github.com/zpsparks2026/optimizationproblems/tree/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced .
Split transfer: https://github.com/zpsparks2026/optimizationproblems/blob/81f6c104aa3f4e9736df121278b7743a1014671b/falsifai-research/c85a-exponent-two/harmonic-transfer/NOTE.md .
Earlier distinct barrier (arbitrary inner diagonal balancing and scalar/diagonal outer last block, first order): https://github.com/zpsparks2026/optimizationproblems/blob/62a4aa5199c74dbd73b26f1062e09fedbc95c1a3/falsifai-research/c85a-exponent-two/first-order-radius-barrier/NOTE.md . That gave product >=3nN/(8pi) and a conditional high-degree source bound; it did not establish the fixed-balancing n K^2 ell lower order below.

## Proposition
Fix integer K>=4, n>=K+1, N=8K+1, ell=ceil(log2 N), r=1/(100 sqrt(K ell)). Use precisely the two countable-basis partitions, labels, and fixed depth-gap inner similarities of path-balanced NOTE.md (each forward edge at depth i has positive weight 2 d_i/r, d_i=|a_child(i)-a_center|). Suppose the matched truncated differential diagonal series are obtained and the exact F transfer is formed as in TAIL.md. For any invertible outer **scalar block diagonal** similarity (and reciprocal rescaling), the transferred pair satisfies
    ||D|| ||X|| >= n K/(6r^2) = (5000/3) n K^2 ell.
This applies regardless of the matched return source values. It is NOT a lower bound on arbitrary commutators, arbitrary inner balancing, arbitrary operator-valued outer similarities, or the endpoint m_H(eps).

## 1. A two-step forward entry survives the full F2 cancellation
Take any center c in the v partition and its even-offset arm (+2,-2,+4,-4,...). Let y,z,x be the children at depths K-2,K-1,K respectively. All three vertices have the same color, opposite c; they have distinct labels within their v block. By the normalized recurrence, G1_xy=B_xy/(a_y-a_x) off diagonal, Lambda1=0, and the degree-two derivative contributes zero because d=(zformal^3/n)d/dzformal raises degree by two and annihilates G0=I. For x!=y,
    G2_xy = (B G1)_xy/(a_y-a_x).
Here the only directed two-edge path in the v block from y to x is y->z->x. Any path first returning to c reaches only a depth-one child on its next edge, whereas x has depth K>=4. Therefore
    (Gv2)_xy = [4 d_(K-1) d_K/r^2] / [(a_y-a_z)(a_y-a_x)].
The other partition w has y and x as distinct centers of distinct blocks. Thus (Gw2)_xy=(Gw1^2)_xy=0. Every nonzero entry in the y-column of Gw1 is at a child of y in the w partition, hence has color opposite x. In the v partition the only incoming edge to x at depth K>=2 is its forward predecessor z, of the same color as x (the return edges point to the center, not to x). Consequently (Gv1 Gw1)_xy=0. These support statements use the actual full partitions, not an approximation to a finite commutator.

Since Delta vanishes through K+1, P begins at degree K, so exp(P) contributes nothing to degree 2. The exact product F=Gv exp(P) (Gw)^(-1) gives
    F2 = Gv2 - Gw2 + Gw1^2 - Gv1 Gw1.
In this entry all other terms vanish exactly: (F2)_xy=(Gv2)_xy. This is stronger than a lower bound on an individual normalizer, which might otherwise be cancelled by the second partition.

## 2. Actual complex chord lower bound
For chord f(h)=2 sin(pi h/N), 4h/N<=f(h)<=2pi h/N<8h/N on 0<h<N/2 (sine concavity and sin t<=t). Even arm absolute offsets at depths K-1 and K are respectively >=K-1 and >=K. Thus d_(K-1)>=4(K-1)/N, d_K>=4K/N. The distance in label offsets from depth K-2 to K is exactly two, so |a_y-a_x|=f(2)<16/N; and |a_y-a_z|<=2 by unit modulus. The actual coefficient therefore obeys
    M := |(F2)_xy| >= 2K(K-1)/(N r^2) >= K/(6r^2)
because 12(K-1)>=8K+1 for K>=4. No lower bound on the high-depth return coefficient is used.

## 3. Convert to the actual outer norm product
The source-pinned outer matrices are X0=J+C_b and D0=n(J_u+V)+U+n C_(bu) with b_(n-1)=-F2. In the (n-1,n) block, the off-diagonal matrix entry x,y of X0 equals -(F2)_xy; in D0 it equals -n(F2)_xy a_y since the upper shift U has scalar identity entries and contributes zero at x!=y. Hence their absolute values are M and nM. In the (n,n-1) block, X0=I and D0=n u exactly (the last column is a different block). After an arbitrary invertible scalar block similarity S=diag(t_i I), let a=|t_(n-1)/t_n|>0. The corresponding compressions imply
    ||X||>=max(a M,1/a),   ||D||>=n max(a M,1/a).
Since max(a M,1/a)^2>=M (product of its two arguments), the claimed bound follows. Reciprocal scalar rescaling leaves the product unchanged. Tensor amplification to arbitrary infinite-dimensional H preserves these norms. The result is conditional on using the indicated constructed witness, not on the existence of an arbitrary commutator.

## 4. Consequence and decision
The preceding upper estimate B=7680*10^10 n K^2 ell holds for this very fixed balancing when the tail premise n K^(-K/2)<=1 and other pinned matrix-stage estimates hold. The new lower bound matches its **order in n,K,ell**, not coefficient. In particular under n=ceil(2s), K=Theta(log s/log log s) and ell=Theta(log log s), the actual product of these fixed witnesses has order s(log s)^2/log log s (conditional on the inherited upper proof), rather than merely an unnecessarily pessimistic absolute-path bound. Tightening scalar majorants or changing only the scalar outer similarity cannot improve the order for these fixed witnesses. This does not prove n>=c s for every choice, does not exclude different inner similarities or geometry, and does not rule out the universal linear-logarithmic endpoint. Preserve the previous arbitrary-balancing first-order obstruction and existing active companion-symbol/projection-shift work. Reorient new discovery to changed inner edge scaling/geometry with actual F coefficients and complete row residual, or a non-scalar outer similarity with full product control. No new catalogue improvement, independent priority or NSF record.

## Reproduction and limits
Run node check.js: exact finite-field sparse recurrence on the actual parent/child support, arbitrary nonzero forward and return coefficients, both partition colors and both arms; rational scalar margins and deliberate wrong-gap and same-partition controls. The finite field uses distinct residue labels within each block, not complex unit roots, and the checks establish only the algebra/support and scalar inequalities, not a finite-dimensional approximation or independent verification of the operator theorem. The complex chord and norm argument is the conventional proof above. Same-agent local replay; native admission, execution, external verification and Governor release absent. No expenditure or competing allocation.
