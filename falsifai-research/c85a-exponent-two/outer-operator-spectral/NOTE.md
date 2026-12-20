# Repeated-geodesic spectral obstruction for arbitrary outer block similarities

Zach Sparks / falsIF.ai; GPT-6.2 derivation, 2026-12-19 Central / 2026-12-20 UTC. Conventional restricted theorem, same-agent exact supporting tests; no external verification, native execution, Governor release or new catalogue record. Credit Terence Tao's block template and André Röhrig's cycle matching. This strengthens our immediately preceding [scalar outer obstruction](https://github.com/zpsparks2026/optimizationproblems/tree/e23fcbbf1d8eaa13891a71328c08d31cdab6c733/falsifai-research/c85a-exponent-two/fixed-path-balanced-order). Inherited source: [interlaced labels](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), [fixed depth-gap balancing and tail](https://github.com/zpsparks2026/optimizationproblems/tree/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced), [exact block transfer](https://github.com/zpsparks2026/optimizationproblems/blob/81f6c104aa3f4e9736df121278b7743a1014671b/falsifai-research/c85a-exponent-two/harmonic-transfer/NOTE.md). No third-party code redistributed.

## Proposition

Fix K>=4, n>=K+1, N=8K+1, ell=ceil(log2 N), r=1/(100 sqrt(K ell)). Use the pinned interlaced two partitions and fixed forward weight 2 d_j/r at child depth j, where d_j is the chord gap from the center. Assume the matched diagonal series and exact transfer are obtained as in the pinned construction (no lower bound on any return coefficient). For *any bounded invertible block-diagonal outer similarity* S=diag(S_1,...,S_n), with arbitrary bounded invertible operators S_i on the countable-basis Hilbert space E (not necessarily diagonal, commuting, positive or well-conditioned), and any reciprocal scalar rescaling, the constructed pair obeys

    ||D|| ||X|| >= n (2/(N r^2)) ((2 floor(K/2))!)^(1/floor(K/2))
                 >= n K/(72 r^2) = (1250/9) n K^2 ell.

This removes any dependence on the similarity condition number, and extends the previous scalar outer lower bound in scope, not coefficient. It does not cover arbitrary inner balancing, non-block-diagonal outer similarities, different geometries, sizing with n=o(s), or arbitrary near-identity commutators.

## 1. Repeated unique directed geodesics

Let p=(arm-1)K+j-1, j=1,...,K. Vertices are (b,g,h) in {0,1} x Z/NZ x N_0. Each vertex has 2K children (1-b,g+offset(p),2K h+p). Division and remainder recover the unique parent. The v partition has centers of color 0 and w of color 1. Directed edges in their union are center->first child of either arm, consecutive sibling forward edges within that arm, and child->parent return (some weights can vanish, which can only delete edges). Starting at any c_0 with h>=1, all descendants have strictly increasing h along parent-child descent and form a rooted tree with unique parents. Sibling edges join roots of child subtrees only. Every entrance into or exit from a descendant subtree passes its root; the exception at h=0 is outside this subtree.

Write m=floor(K/2), d=2m. Choose c_{i+1} to be the depth-d child on the even-offset arm of c_i. The path from c_i to c_{i+1} is the d-edge forward chain, and its partition alternates with i. For any L>=1 the concatenation from c_0 to c_L is the unique directed path of length dL, and no shorter path exists. An explicit proof assigns an integer rank: outside the c_0 descendant tree rank=0. At c_i rank=id. At a vertex in the subtree of a non-selected child of c_i, rank=id+min(j,d) if that child is depth j on the even arm, and id if it is on the other arm; all descendants of c_L have rank=dL. Assign by the first divergence from the selected parent chain (the root of a non-selected child's subtree is included). Every directed edge increases rank by at most one: child edges within an off-chain subtree preserve rank, return edges at its root decrease or preserve, sibling-forward edges increase by at most one, and edges across c_0's boundary have rank zero there. A sibling edge leaving c_{i+1} into a depth-(d+1) subtree, if present, has increment zero, while an edge from c_{i+1} into its own selected arm increases by one. At every visited vertex on the displayed path other than c_L exactly one outgoing edge increases rank by one: the next forward edge of the path. Rank difference dL then forces every step of a length-dL walk to be this edge. The forward weights are nonzero, so the path exists. This argument is on the full countable graph, not a finite truncation.

## 2. The actual F2 coefficients on the unique path

The normalized recurrence at degree one is (G1)_{xy}=B_{xy}/(a_y-a_x) for x!=y, zero diagonal. Lambda1=0 because B has zero diagonal. At degree two the derivative annihilates G0, so (G2)_{xy}=(B G1)_{xy}/(a_y-a_x), x!=y; G2 has zero diagonal. Since K>=4, the diagonal correction P starts at degree K and does not enter F2. Thus exactly

    F2=Gv2-Gw2+Gw1^2-Gv1 Gw1.

Break the concatenated geodesic into consecutive pairs (y,z,x), which lie entirely in one partition because d is even. There is only one two-edge path from y to x: otherwise substituting it would give a second length-dL path. Let w_z,w_x be the two forward weights. If both edges lie in v, the corresponding coefficient equals w_z w_x/((a_y-a_z)(a_y-a_x)). If both lie in w, the two w terms combine to

    w_z w_x/(a_y-a_z) * (1/(a_z-a_x)-1/(a_y-a_x))
      = w_z w_x/((a_y-a_x)(a_z-a_x)).

Mixed terms cannot contribute to either entry. The signs differ in the recurrence but both displayed magnitudes are nonzero. Any support entry of F2 comes from an underlying directed walk of length two (a diagonal entry may be a two-edge loop); this follows from the recurrence and exact product, regardless of the arbitrary return values.

For pair j=1,...,m along an even arm, the arriving depths are 2j-1 and 2j. Their absolute offsets are 2j and 2j, both at least their depths. Chord inequalities 4h/N<=2 sin(pi h/N)<=8h/N for h<=N/2 imply d_(2j-1)>=4(2j-1)/N and d_(2j)>=4(2j)/N. The gap between y and x is the chord at distance two (including the first pair from center to depth two), at most 16/N. The other gap in either formula is <=2. Therefore each magnitude M_j is at least

    2(2j-1)(2j)/(N r^2).

Every full d-edge segment contributes product >= A=(2/(N r^2))^m d!, uniformly over its center and partition.

## 3. Spectral lower bounds eliminate similarity distortion

Put b=bcol_(n-1)=-F2. Consider the actual block matrices X0=J+C_bcol, D0=n(J_u+V)+U+n C_(bcol u), with U_(i,i+1)=i I. (The preceding scalar note informally wrote I instead of (n-1)I for this upper block; the off-diagonal coefficient proof was unaffected. Here retain the exact factor.) Let Q=n(n-1)u+n^2 u b u. The two back-to-back compression products are

    (X0)_(n,n-1)(X0)_(n-1,n)=b,
    (D0)_(n,n-1)(D0)_(n-1,n)=Q,

because the lower blocks are I and n u and the upper blocks are b and (n-1)I+n b u. Under any operator block-diagonal similarity these products become S_n b S_n^(-1) and S_n Q S_n^(-1). Their norms are bounded by ||X||^2 and ||D||^2 respectively, ignoring reciprocal scalar rescaling for the moment.

For every L the (c_L,c_0) entry of b^(mL) is the product of the unique geodesic's paired entries, with absolute value >= A^L. Indeed each factor has support on walks of length two, and the unique length-dL walk leaves precisely one sequence of intermediate endpoints. All row/column expansions here are finite for each power since every vertex has finite degree. Multiplication by u on both sides preserves entry magnitudes and support. For Q^(mL), a stationary diagonal factor n(n-1)u uses zero underlying edges; a sequence involving such a factor cannot reach rank dL with mL factors. Hence only the paired u b u entries contribute, and the absolute value is >= n^(2mL) A^L. It follows by the spectral-radius formula in B(E) that

    r_spec(b)>=A^(1/m),    r_spec(Q)>=n^2 A^(1/m).

Equivalently apply ||S T^k S^(-1)||>=||T^k||/(||S||||S^(-1)||) and take k-th roots as L->infinity. No uniform condition-number bound is needed, even if the similarity varies with n or K: each fixed construction has arbitrarily long paths. Similarity preserves spectral radius and spectral radius never exceeds norm. Consequently ||X||^2>=A^(1/m) and ||D||^2>=n^2 A^(1/m), giving the first inequality of the proposition. Reciprocal scalar rescaling cancels in the product. The same argument applies after tensor amplification: compress to an arbitrary fixed unit vector in the amplification factor for the power lower bounds, and S_i may act on the entire amplified Hilbert space.

Finally d! >= (d/e)^d follows from sum log j >= integral_1^d log x dx, and e<3. Since d>=3K/4 and N<=9K,

    A^(1/m) >= 2 d^2/(9 N r^2) >= K/(72 r^2).

This proves the restricted theorem.

## 4. Consequence and limits

The earlier upper majorant, conditional on the pinned tail and matrix-stage estimates, is O(n K^2 ell). The present result shows even arbitrary bounded invertible operator-valued outer **block-diagonal** similarities cannot reduce that order for these fixed inner weights. It is not merely a finite-path/large-condition-number obstruction. It does not assume a lower bound on a high-depth source and does not transfer to arbitrary commutators or establish the universal lower bound n comparable to s. Do not spend further iterations optimizing outer block similarities alone on the fixed path-balanced template. Test genuinely different inner scaling/geometry, or non-block-diagonal similarity with full norm/error estimates, or another transfer.

Run node check.js for the same-agent exact finite support/rank, prime-field recurrence and factorial/constant tests. The modular labels are distinct residues, not complex roots; these are structural controls, not a substitute for the chord/norm/spectral proof or independent review. No full native receipt or independent review yet; no additional catalogue claim (C85=1 is already claimed by Röhrig PR803, exact O(log) remains open).
