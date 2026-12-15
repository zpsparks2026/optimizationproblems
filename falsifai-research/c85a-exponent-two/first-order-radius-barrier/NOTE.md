# Actual first-order norm barrier for interlaced two-arm geometry

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, December 14 2026 Central / December 15 UTC. Restricted analytical result; external review, claim-specific native execution and Lean certification pending. Credits: André Röhrig's cycle matching and Terence Tao's block template. Inherited [interlaced geometry](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), [transfer](https://github.com/zpsparks2026/optimizationproblems/blob/fe16d2a4a727b3292d453e6cc7d2254fdcd3870e/falsifai-research/c85a-exponent-two/circular-two-arm/NOTE.md), [latest tail estimate](https://github.com/zpsparks2026/optimizationproblems/blob/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced/TAIL.md). No third-party code redistributed.

## 1. Necessary first-order cost in the actual transferred operators

Fix K>=2, n>=K+1, N=8K+1 and the pinned interlaced two-arm partitions of the common countable basis. The parent-child map is (b,g,h)->(1-b,g+offset(p),2K h+p), 0<=p<2K; first offsets on the even and odd arms are 2 and 1. Let f(d)=2 sin(pi d/N). The label diagonal u has entries of modulus one. Retain the two depth-one cycle products s_(c,1)(a_c-a_y)/2, where s_(c,1) is the normalized residue source at center c and y either depth-one child. Arbitrary nonzero diagonal similarities within each partition preserve these cycle products and the diagonal series. No positivity is needed.

The degree-two diagonal coefficient at a center is s_(c,1); at a child of depth one it is -s_(parent,1)/2, and at every child of depth >=2 it is zero. These statements follow directly from Lambda_2=diag(B G_1), with (G_1)_xy=B_xy/(a_y-a_x) off diagonal. There are no other two-edge closed walks or derivative contributions at that degree. Every vertex is a center in one partition and a child in the other. Choose any center c which is a depth-two child in the other partition (such vertices exist by the parent-map bijection). The matching condition Lambda^v_2+I=Lambda^w_2 forces |s_(c,1)|=1, independent of higher sources.

The two partitions have disjoint cross-color edge supports. A shared unordered cross-color pair would have to be a reciprocal parent-child pair. Its h coordinates obey h'=2K h+p and h=2K h'+p', hence h=h'=p=p'=0. But p=0 has offset +2 in both partitions, so reciprocal labels require 4=0 modulo N, impossible. This remains true after diagonal balancing.

Let F=I+F_1 z+... be the exact transfer series. For K>=2 the diagonal correction P starts in degree K, so F_1=G^v_1-G^w_1. On either chosen center's depth-one cycle, disjointness ensures that both entries of F_1 equal, up to a common sign, the single-partition G_1 entries. Their product has absolute value

    |(F_1)_(yc) (F_1)_(cy)| = 1/(2 |a_c-a_y|).

Set A=(|(F_1)_(yc)|) and C=(|(F_1)_(cy)|) over the two children. Column and row compressions give ||F_1||>=max(||A||_2,||C||_2). Cauchy-Schwarz then gives

    ||F_1||^2 >= ||A||_2 ||C||_2 >= sum_y A_y C_y
              = (1/2)(1/f(1)+1/f(2)) >= 3N/(8 pi) > 3N/32.

The actual outer matrices are X0=J+C_b, D0=n(J_u+V)+U+n C_(bu), b_n=c_0=-F_1. Their last diagonal blocks are X0_nn=-F_1 and D0_nn=n(v-F_1 u). At a v-exclusive entry the first-order equation gives v_xy=(a_y-a_x)(F_1)_xy, hence (v-F_1 u)_xy=-a_x(F_1)_xy. At a w-exclusive entry v_xy=0, hence it equals -a_y(F_1)_xy. Both multipliers have modulus one. On the same two row and column compressions D0_nn therefore has n times the absolute entries of X0_nn. For any scalar block diagonal similarity S=diag(t_i I), these last diagonal blocks are unchanged. The argument also holds when its last block is an invertible diagonal operator in the common basis: it commutes with u and the transformed cycle products are unchanged. A reciprocal scalar rescaling of D and X preserves their norm product. Thus

    ||D|| ||X|| >= n/2 * (1/f(1)+1/f(2)) >= 3n(8K+1)/(8 pi) > 3n(8K+1)/32.

This is an actual block norm lower bound, not merely a weakness of an absolute-walk majorant. This geometry and transfer with n comparable to s=log_2(1/eps) and K tending to infinity cannot attain O(s) through diagonal balancing or cancellation in F_1. It does not exclude n=o(s), general non-diagonal similarities, different geometries, different transfer identities, or the universal O(s) endpoint. It does not invalidate the preceding upper bounds. Any radius with ||F||_rho<4 satisfies rho <= 4 sqrt(8 pi/(3N)).

## 2. Conditional degree-two obstruction for arbitrary inner diagonal balancing

Take even K=2m and the even arm at c, with offsets +2,-2,+4,-4,...,+K,-K. Let w_i denote the balanced forward weights and R_K the depth-K return. Write L>=max(||B||,sqrt(||G_2||)). The degree-two recurrence has no derivative or Lambda_1 term. The unique forward two-edge path from depth 2h to 2h+2, 0<=h<m, gives a G_2 entry of absolute value

    |w_(2h+1) w_(2h+2)|/[f(4h+2) f(2)] <= L^2.

Also |R_K|<=L. The invariant full cycle product is |s_(c,K)|/2 times product_(h=0)^(m-1) f(2h+2)^2. Multiplying the inequalities gives

    L^(K+1) >= |s_(c,K)|/2 * product_(h=0)^(m-1) f(2h+2)^2/[f(4h+2) f(2)]
             >= |s_(c,K)| m!/(2*8^m).

All chord arguments are below N/2; 4d/N<=f(d)<=8d/N, so each ratio is >=(h+1)^2/(8h+4)>=(h+1)/8. No positive lower bound on the actual high-degree source is asserted. This conditional bound quantifies the cost of a nonnegligible high-depth cycle, not unconditional growth of L.

## 3. Reproduction and next direction

Run node check.js. Exact integer checks cover parent-map exclusion of reciprocal parents, chord surrogate comparisons, modular field identities for degree-two residues, the sign of F_1 and D_nn multiplier, and inverse balancing invariance. Rational controls verify squared Cauchy-Schwarz. Deliberate reciprocal-offset and sign mutations are rejected. These are finite supporting algebra/index checks, not a proof of the complex analytic inequality, which is given above. The next viable route must change geometry (especially avoid vanishing first-depth gaps at forced sources), use a different outer transfer, or prove a valid n=o(s) sizing without losing error control. Merely tightening the same interlaced absolute-path estimate cannot remove the actual first-order cost. No new record, external verification, native receipt or Governor release is claimed.
