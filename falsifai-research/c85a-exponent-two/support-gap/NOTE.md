# Uniform support gaps and a regular-star fourth-order barrier
Zach Sparks (falsIF.ai), with GPT-6.2, 2026-12-14. Scoped analytical result, not a new universal commutator bound or record. Inherits the two-partition differential diagonal matching method of André Röhrig, PR803, and our incidence-cut and transport-forest notes. Standard graph coloring and Fourier multiplier machinery; no novelty claim.

## 1. Common support gaps for both partitions
Let Z be countable and let two partitions into finite blocks carry real zero-sum targets alpha and beta, uniformly bounded in magnitude by M. Construct ordered greedy transportation forests on each block separately, as in the transport-forest note. For the union of these two forests on Z, every finite induced subgraph on k>=1 vertices has at most 2(k-1) distinct edges, hence has a vertex of degree <=3. Deleting one such vertex at a time and greedily coloring in reverse order gives four colors on every finite induced subgraph. Exhaust Z by finite sets and take a diagonal subsequence of colorings to get a common proper four-coloring. Assign globally distinct real labels a_x in the interval [c/4,c/4+1/8) for color c in {0,1,2,3}; possible since Z is countable. Thus every transport edge has |a_x-a_y|>=1/8, while all labels in either block are distinct and the total diameter is <=1. This does NOT give a uniform gap between all pairs in a block.

On a transport edge carrying f>0 from positive to negative target, use the previous signed square-root realization B with entry magnitudes sqrt(f |a_x-a_y|). The normalized first coefficient G1_xy=B_xy/(a_y-a_x) has entry magnitudes sqrt(f/|a_y-a_x|). The squared degree bounds are <=M and <=8M respectively, and both supports are the same ordered greedy caterpillar forest. Applying the weighted-caterpillar norm lemma separately to each finite block and taking direct sums gives
    ||B|| <= sqrt(2M),   ||G1|| <= 4 sqrt(M).
This controls the actual inverse gaps on first-order support uniformly even for unbounded finite block sizes; the quadratic diagonal coefficient is still exactly the target. Arbitrary inverse-gap operations on higher-order support are NOT controlled.

## 2. Uniform first three coefficients for regular center-arm stars
In the regular incidence model let m=d-1>=2, every block has one incoming center edge and m outgoing leaf edges. Let sigma=+1 on the first partition and -1 on the second. The sharp flow yields alpha_j=sigma/(m-1) on leaves j=1,...,m and alpha_0=-sigma*m/(m-1) at the center. On outgoing edges of first blocks assign labels 3/4+j/(4m), and on outgoing edges of second blocks assign j/(4m), using arbitrary local enumerations. Each edge has exactly one outgoing owner block; its label is shared with the other block where it is the center. All block labels are distinct, and g_j=a_j-a_0 has sign sigma and magnitude in [1/2,1]. This works also on directed cycles, since the block graph is bipartite. The scalar star B has B_0j=B_j0=sqrt(q_j), q_j=alpha_j*g_j>0, otherwise zero. Hence ||B||^2=sum q_j<=2.

Write the normalized differential equation (A+zB)G-t z^3 G'=G Lambda, G_0=I, diag G_k=0 for k>=1, Lambda diagonal, t real. Comparing coefficients gives Lambda_k=diag(BG_(k-1)) for k>=1, and for x!=y:
    G_k,xy=(BG_(k-1)-sum_(r=1)^(k-1) G_(k-r)Lambda_r-t(k-2)G_(k-2))_xy/(a_y-a_x),
with derivative term absent for k<=2. Odd G1 and G3 are star-supported; G2 is supported off-diagonally among the leaves. Lambda1=Lambda3=0, Lambda2=diag(alpha).
The first coefficient has norm <=sqrt(sum |alpha_j|/|g_j|)<=2. For distinct leaves i,j,
    G2_ij = sqrt(q_i) sqrt(q_j)/(g_j*(a_j-a_i)).
The leaf matrix factors as two diagonal multipliers times 4m times the finite compression of the skew discrete Hilbert kernel 1/(j-i), zero on the diagonal. Its norm is <=pi: the convolution kernel on the integers is given by Fourier coefficients of the bounded sawtooth i(theta-pi) (up to sign), and compression does not increase the multiplier norm. Thus ||G2||<=4m*pi*sqrt(1/(m-1))*sqrt(2/(m-1))<=8 sqrt(2) pi. At order three the numerator BG2-G1 Lambda2-tG1 is star-supported; dividing its star row and column by gaps of magnitude >=1/2 costs at most 2 in operator norm (the norm of a star matrix is the max of its row/column Euclidean norms). Consequently
    ||G3|| <= 2 (sqrt(2)*8 sqrt(2) pi +(2+|t|)*2) = 32 pi+8+4|t|.
All three bounds are independent of m. They do not imply a full uniform power-series radius.

## 3. Exact fourth-order obstruction for this realization
The same coefficient equations give the center and leaf formulas
    Lambda4_00 = -(alpha_0+t) sum_j alpha_j/g_j,
    Lambda4_jj = alpha_j sum_(i!=j, i>=1) alpha_i/(a_j-a_i) + alpha_j (alpha_0-t)/g_j.
Indeed G3_i0=-(alpha_0+t)G1_i0/(a_0-a_i), since (BG2)_i0=0. For the leaf, substituting G2_ij into the star row G3_0j gives alpha_j/g_j times [sum_(i!=j) q_i/(a_j-a_i)-alpha_j-t]; using g_i=g_j-(a_j-a_i) and sum_(i>=1) alpha_i=-alpha_0 yields the displayed result. These formulas are valid also with nonzero t; signs of the two derivative contributions are important.

If |t|<=1/4, the center magnitude is >=3/4, since |alpha_0+t|>=3/4 and every alpha_j/g_j is positive, with sum>=m/(m-1)>=1. For equispaced leaves,
    |Lambda4_jj| <= 4m H_(m-1)/(m-1)^2 + (9/2)/(m-1).
Here H_s=sum_(r=1)^s 1/r; the signed reciprocal gap sum is 4m(H_(j-1)-H_(m-j)), of magnitude <=4m H_(m-1). If m>=512 and 2^k<=m<2^(k+1), k>=9, harmonic grouping gives H_(m-1)<=k+2, while m/(m-1)^2<=2/m and 1/(m-1)<=2/m. The leaf bound is <=(8k+25)/2^k<1/4, starting with 97/512 and decreasing by induction. Each common incidence edge is a center in one block and a leaf in the other, so the fourth-order diagonal difference has magnitude >=1/2 on EVERY edge. In particular the desired Lambda^v+z^2 I=Lambda^w through degree four fails for this exact equispaced, equal-flow scalar-star realization, despite uniform bounds through G3. This is not an obstruction to arbitrary affine pencils, other transport geometries, or the catalogue exponent.

## Evidence and status
The supplementary checker independently performs exact rational coefficient recurrence through degree four using B_0j=1 and B_j0=q_j (diagonally similar to the symmetric star, so the diagonal coefficients are unchanged), compares the formulas, tests derivative-sign mutations, and checks finite two-forest coloring/gap and dyadic controls. The analytic compactness, Fourier multiplier and norm arguments, not finite tests, supply the stated scope. Run node check.js. Sources: our transport-forest note https://github.com/zpsparks2026/optimizationproblems/blob/89330d4cbe237fdbb72ce34552cea46eff5aa9aa/falsifai-research/c85a-exponent-two/transport-forest/NOTE.md ; incidence-cut https://github.com/zpsparks2026/optimizationproblems/blob/cb479c7eddb7fa9806139fe6f4879e6d492deb23/falsifai-research/c85a-exponent-two/incidence-cut/NOTE.md ; Röhrig PR803 pinned proof https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md . No third-party source redistributed. Existing exponent two remains asterisked and PR803 is open. Independent admission, claim-scoped native execution, full kernel and external review pending. No Governor release asserted.

## 4. Stronger global fourth-order barrier: arbitrary leaf labels, no uniform gap hypothesis

The restriction to equally spaced leaves is unnecessary for a global obstruction to this positive-product scalar-star class. Consider any regular center-arm two-partition incidence graph with m>=2 outgoing leaves and exactly one incoming center per block, with the same equal-flow targets alpha_j=sigma/(m-1), alpha_0=-sigma M_0, M_0=m/(m-1), sigma=+1 or -1 according to partition. Suppose all labels are real, distinct within each block, of common total diameter <=D (D>0), and each star product B_0j B_j0=alpha_j(a_j-a_0)>0. In particular this covers all self-adjoint scalar stars with these target values. We no longer assume equispacing, a uniform lower gap, or uniform bounds on G1 or higher coefficients. Let |t|<M_0, common across blocks.

For block v define S_v=sum_j alpha_j/(a_j-a_0). All summands are positive by the product hypothesis, so S_v>=M_0/D. The fourth-order formulas in section 3 do not require equal spacing or symmetric entries: they depend only on the products. Summing the leaf formula cancels every ordered reciprocal-gap pair (alpha_i alpha_j)/(a_j-a_i), and therefore
    center_v = (sigma M_0-t) S_v,
    sum_leaves_v = -(sigma M_0+t) S_v.
Each leaf j at v is the center of a child block w_j, with sign -sigma and center_wj=-(sigma M_0+t) S_wj. Consequently if every fourth-order incidence mismatch has absolute value <=e, then
    |S_v - sum_j S_wj| <= m e/|sigma M_0+t| <= m e/(M_0-|t|).
Put s=M_0/D and c=m e/(M_0-|t|). All S_v>=s. The displayed inequality implies S_v>=sum_j S_wj-c. Induct simultaneously on all vertices: if all S_v>=L then all S_v>=mL-c. Starting at L=s, if c<(m-1)s, the iterated lower bounds diverge, contradicting finite S_v on any fixed finite block. This argument remains valid on components with parent cycles; it does not require distinct descendants because each application concerns a local inequality. Hence the supremum fourth-order mismatch satisfies the dimension-independent lower bound
    e >= (M_0-|t|)/D.
In particular with D<=1 and |t|<=1/4, e>=3/4 for every m>=2. This rules out fourth-order matching in the full equal-flow positive-product scalar-star class with bounded real labels, even if one allows unbounded inverse gaps and large higher coefficients. It is stronger in scope than section 3, which establishes uniform first three norms and a per-edge residual for a particular equispaced realization. The global bound here is on the supremum, not every individual edge. No assertion that the lower bound is attained by a genuine labeling; the scalar comparison threshold is exact for the abstract constant-S inequalities at t=0. Arbitrary signed/noncommuting products, different flow targets and multiarm transport forests remain outside this obstruction.

Run node balance_check.js for nonuniform exact rational reciprocal-pair cancellation, derivative trace, sign controls and the scalar lower-bound growth recurrence. These are supplementary to the simultaneous all-vertex induction above.

## 5. Variable positive flows: same barrier without equal-flow assumption

Keep m>=2 outgoing leaves and one incoming center, but replace the equal leaf magnitudes by arbitrary positive l_e in each block, with L_v=sum_(outgoing e) l_e, leaf alpha_e=sigma_v l_e and center alpha_0=-sigma_v L_v. The quadratic matching equation across an edge v->w now implies L_w=1+l_e, so every L_v>=1 and sum_children L_w=L_v+m. Assume the same positive star-product and distinct bounded real-label hypotheses, total diameter D>0. Let tau=|t|<1, S_v=sum_e alpha_e/(a_e-a_v)>0 and F_v=L_v S_v>=L_v^2/D. The formulas of section 3 are valid for the variable alpha as well; the reciprocal-pair sum cancels without equal-flow. Thus if every fourth-order mismatch is bounded by e,
    |(L_v+sigma_v t) S_v - sum_children (L_w+sigma_v t) S_w| <= m e.
After interchanging the partition names if t<0, take a root with sigma_v t>=0. At depth k let F_k,S_k,L_k be the sums of F,S,L over the m^k descendant positions, counting multiplicity even in the presence of parent cycles. The local quadratic equality gives
    L_(k+1)=L_k+m^(k+1),    L_k/m^k=M_0+(L_root-M_0)/m^k, M_0=m/(m-1).
By Cauchy-Schwarz, F_k/m^k >= (L_k/m^k)^2/D, whose lower limit is M_0^2/D. Since S_v<=F_v, the fourth-order inequality on even levels implies F_(k+1)<=(1+tau)F_k+m^(k+1)e; on odd levels it implies (1-tau)F_(k+1)<=F_k+m^(k+1)e. Consequently for even k, f_k=F_k/m^k satisfies
    f_(k+2) <= R f_k + e(1+1/m)/(1-tau),
    R=(1+tau)/(m^2(1-tau)).
When tau<(m^2-1)/(m^2+1), R<1. Iterating and comparing the limiting upper and lower bounds proves
    e >= (M_0/D) [1-tau (m^2+1)/(m^2-1)].
In particular at t=0 the same M_0/D lower bound holds even with arbitrary positive leaf flows, and for |t|<=1/4 this bound is at least (1-|t|)/D for every m>=2 (expand the difference, or use 2 tau m/(m^2-1)<=1-tau). No boundedness of individual G coefficients, lower bound on spectral gaps, or upper bound on the L_v is needed. The hypothesis of nonnegative outward leaf magnitudes is essential here; arbitrary mixed-sign leaf targets are not excluded. This closes the potential escape of replacing the regular equal-flow solution by a nonuniform positive flow.

## 6. Signed products: necessary irreversibility and finite-alphabet controls

For t=0 and equal-flow stars allow signed products by permitting the center label to lie between the leaf labels. Put W_v=sum_j 1/(a_j-a_v) and c_m=m/(m-1)^2. The center coefficient is c_m W_v independently of the partition sign. Fourth matching at a leaf with label b=a_j and child block w would require
    W_w = (1/m) sum_(i!=j) 1/(b-a_i) - 1/(b-a_v).
Summing these requirements gives sum_children W_w=-W_v. Multiplying by child labels and summing gives
    sum_children a_w W_w = -a_v W_v - (m+1)/2,
because the pairwise divided difference of the identity is one. If the true fourth mismatch is delta_j=Lambda4_leaf-Lambda4_child, the weighted identity has an additional term -sum_j a_j delta_j/c_m.

Suppose there is a stationary distribution on the block states under the transition to a uniformly selected child, with integrable W and reciprocal gaps, and the joint distribution of the center label A and selected child label B is exchangeable. Then E[A W]=m E[A/(B-A)]=-m/2 by swapping A,B. Stationarity and the weighted identity would instead give E[A W]=-1/2 under exact matching, impossible for m>=2. Quantitatively shift labels so |a_v|<=D/2 (reversibility gives E W=0), and let |delta_j|<=e. The discrepancy in the weighted identity yields c_m(m^2-1)/2 <= m D e/2, hence
    e >= (m+1)/((m-1)D).
This is a t=0 stationary-reversible obstruction for signed stars, not a theorem about nonreversible state laws, nonzero t without a limiting argument, or arbitrary stars. A uniformly separated finite-alphabet stationary model would satisfy the integrability conditions.

For m=2, t=0, the exact child-key requirements become (b,1/(2(b-c))-1/(b-a)) and (c,1/(2(c-b))-1/(c-a)) for a state (a,{b,c}). On a fixed finite label alphabet, iteratively remove states for which either child key has no remaining state with that center label and W. This computes the greatest viable state set: any actual infinite realization survives every deletion, and a nonempty terminal set can be unfolded by selecting witnesses for both children. The exact Fraction checker tested uniform grids of 3,4,5,6,7,8,10,12,16,20,24,32,40,50 labels; all 115890 states across those overlapping tests were removed. The 50-label grid contains 58800 states. This is not a universal rational or real-label impossibility proof. Affine rescalings of these particular grids give identical viability results. The next constructive target is a genuinely nonreversible signed geometry or nonstar cycle returns, not more uniform-grid scans.

Run python3 variable_signed.py for the independent rational differential recurrence on variable-flow stars, depth-average bounds, signed weighted moments and exact finite-alphabet viability. Output in variable_signed_result.json. No numerical approximations or external source redistribution.
