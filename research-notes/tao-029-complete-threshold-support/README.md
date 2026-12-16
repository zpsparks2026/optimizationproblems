# Exact threshold-category support for four-point kissing configurations

Zach Sparks, falsIF.ai; mathematical derivation and exact replay generated with GPT-6.2. 2026-12-15 (Central). Supplementary methods theorem, not an unrestricted kissing-number record. Native independent admission/execution and external review pending; no Governor release or full kernel certification claimed.

## Theorem

Let 1/2 <= a_1 < ... < a_k < 3/4, k >= 1, and classify each of the six unordered pairs of four distinct unit vectors by c(t) = #{j : t < -a_j}, where t is the pair's inner product and all t <= 1/2. A labelled six-category assignment (values 0,...,k) is realizable by four such vectors in R^5 (indeed R^4) if and only if the simple graph whose edges are the positive-category pairs is triangle-free.

Necessity: three pair products strictly below -1/2 imply the squared norm of the sum of those three unit vectors is 3+2 times their sum < 0. A triangle-free graph on four vertices is bipartite: any shortest odd cycle would be a triangle, since an odd cycle with distinct vertices has length at least three and there are only four vertices.

Sufficiency: choose a bipartition of the positive-category graph, allowing an empty side. Set every within-side off-diagonal entry to 1/2. Set every cross nonedge to -1/2, which has category zero. For every cross edge of category j choose an entry -u, with u in (a_j,a_{j+1}] if j<k and u in (a_k,3/4] if j=k. These intervals are nonempty and all cross magnitudes belong to [1/2,3/4]. Set the diagonal to 1. We prove the resulting real symmetric Gram matrix G is positive semidefinite, for *every* such selection of cross magnitudes.

For a 0+4 split G=(I+J)/2, with smallest eigenvalue 1/2.

For a 1+3 split the three-side block A=(I+J)/2 is positive definite and A^{-1}=2I-J/2. The Schur complement is 1-q(u), where q(u)=2 sum u_i^2-(sum u_i)^2/2. This convex quadratic has maximum over the cube [1/2,3/4]^3 at a vertex (successive endpoint replacement). If k' of its coordinates equal 3/4, 32q equals 12,19,24,27 for k'=0,1,2,3. Hence 1-q >= 5/32 > 0.

For a 2+2 split compare with G0 having each within-side off-diagonal 1/2 and every cross entry -5/8. In the difference/sum basis its eigenvalues are 1/2,1/2,1/4,11/4. The perturbation E has off-diagonal blocks D,D^T, each of the four entries of D bounded in absolute value by 1/8. Thus ||E||op=||D||op <= ||D||F <= 1/4. The Rayleigh quotient gives G >= 0. This proof also works at boundaries of the cross interval. All off-diagonal entries are <= 1/2; the Gram factorization gives four distinct unit vectors in R^4, then in R^5.

The restriction a_k < 3/4 is sharp for this characterization: at a_k >= 3/4, a four-cycle with all four edges in the deepest category is impossible. The two remaining pair products are at most 1/2; the squared norm of the sum of four vectors is strictly less than 4+2(1-4*3/4)=0.

## Counts and exact discrete pricing

There are 1,6,15,16,3 labelled triangle-free graphs on four vertices with respectively 0,1,2,3,4 edges. Each edge has k possible positive categories. Therefore the number of realizable labelled assignments is 1+6k+15k^2+16k^3+3k^4.

Up to vertex relabeling: 1 empty, k one-edge types, two two-edge shapes (matching and path) each with binom(k+1,2) color multisets, star with binom(k+2,3), three-edge path with (k^3+k^2)/2 by reversal, and cycle with (k^4+2k^3+3k^2+2k)/8 by the dihedral group. These exhaust the triangle-free graph shapes. For k=5 the totals are 4281 labelled and 266 unlabelled, with unlabelled counts by edge number 1,5,30,110,120.

For the existing thresholds 600,650,700,720,730 divided by 1000, the checker gives an explicit rational representative for every orbit: choose cross nonedges -600/1000, cross edge representatives -601,-651,-701,-721,-731 divided by 1000, and within-side entries 1/2. The slightly tighter interval [600,731]/1000 gives G >= (38/1000)I: for 2+2 the cross midpoint is 1331/2000, baseline min eigenvalue 1.5-2*(1331/2000)=.169, perturbation norm at most .131. For 1+3, baseline shifted by I/5 is positive definite since its nontrivial 2x2 determinant is (4/5)(9/5)-3*(1331/2000)^2>0, and the perturbation norm at most .131, leaving >.069. The empty-side case is immediate. The exact checker also tests each shifted Gram by all principal minors, independently of this norm argument.

Any permutation-invariant function of the six categories (in particular a rational linear combination of weighted edge/ordered-disjoint-edge count features) has its exact maximum/minimum over the entire physical four-point domain by evaluating these 266 representatives, *without assuming the original sampled optimizer grid covered the types*. For nonsymmetric functions use all 4281 labelled assignments. This does not price a mixed polynomial/threshold function within each category, enforce existence of a common 43-point configuration, or exclude 43 points. It is an exact local support result, not a new bound on tau_5. In a global dual certificate the continuous remainder still needs certified pricing and the transfer of every inequality must hold.

## Reproduction

Run `node verify.js` using standard JavaScript BigInt, no dependencies; compare OBSERVED.json. Exact source generates its own rational Gram witnesses. No inherited optimizer data redistributed. The original campaign's weighted lattice method is at https://github.com/zpsparks2026/optimizationproblems/blob/bb544feda54e793dede7d093295a4520a8ef4d67/research-notes/tao-029-lattice-rounded-cuts/README.md. For multipoint spherical-code background see Bachoc–Vallentin (2008), https://ir.cwi.nl/pub/12655/12655D.pdf, and de Laat–Leijenhorst–de Muinck Keizer, https://arxiv.org/abs/2404.18794. Tomar's October 27 2026 reported unrestricted 43 bound, https://www.mefyi.com/papers/kissing-numbers-five-seven/, is unchanged by this theorem. Related literature on multipoint interval counts: Musin, arXiv:2309.13854 v4. No exhaustive literature priority or novelty assertion.
