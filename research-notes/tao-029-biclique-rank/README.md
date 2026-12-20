# Rank-sensitive negative-biclique exclusions and four-point cuts in dimension five

Zach Sparks, falsIF.ai. Mathematical derivation and local exact replay by GPT-6.2. 2026-12-20 UTC. Scoped mathematical theorem and computational constraint library, not a new unrestricted kissing-number bound, not a catalogue record. Independent native admission/execution, external review and full Lean proof pending; no Governor release or novelty claim.

## 1. A general spectral necessary condition

Let a+b distinct unit vectors in R^5 be divided into groups of sizes a,b>=2. All pairwise inner products are at most 1/2; suppose each cross inner product is at most -h. Let G be their Gram matrix and H the reference matrix with diagonal 1, within-group off-diagonal 1/2 and cross entries -h. Thus G=H-W, where W has zero diagonal and all entries nonnegative. This is an exact inequality for every real configuration, not a discretization.

For a positive real scale r, apply congruence by D=diag(sqrt(r) I_a, I_b/sqrt(r)), and use H',G',W' for the resulting matrices. Since G' is PSD with rank <=5, its kernel has dimension at least k=a+b-5. Assume k>=1. Let P be an orthogonal rank-k projector into that kernel. For each i!=j, 2P_ij<=1: this follows by bounding the squared length of the projection of e_i+e_j by 2 and using nonnegativity on e_i-e_j (equivalently, 2|P_ij|<=min(P_ii+P_jj,2-P_ii-P_jj)<=1). Hence

    tr(P H')=tr(P W')<=sum_{i<j} W'_ij <= [a(a+1)r+b(b+1)/r]/4 - ab h = B.

The second inequality is 1^T G' 1>=0. The reference H' acts by r/2 and 1/(2r) on the two within-group zero-sum subspaces (multiplicities a-1 and b-1). In the normalized two-dimensional constant-block basis its matrix is

    M = [[(a+1)r/2, -h sqrt(ab)],[-h sqrt(ab), (b+1)/(2r)]].

If ell=min(r,1/r)/2, 0<=delta<=ell, M-delta I is PSD, and max(M_11,M_22)>=ell, then at most one eigenvalue of H' lies below ell, and all eigenvalues are at least delta. Consequently tr(P H') >= delta+(k-1)ell (expand in an orthonormal eigenbasis, with projector diagonal entries in [0,1] summing to k). Any strict inequality delta+(k-1)ell>B contradicts the hypotheses. The two-by-two PSD check is rational when h,r,delta are rational, because the off-diagonal square is ab h^2.

## 2. Equal groups and four asymmetric rational exclusions

For a=b=m>=4, take r=1 and h>=1/2. Put delta=(m+1)/2-m h. The reference has eigenvalue delta along the all-ones vector, eigenvalue 1/2 of multiplicity 2m-2, and eigenvalue (m+1)/2+m h along the opposite-block vector. The all-ones quadratic form of G ensures delta>=0; h>=1/2 ensures delta<=1/2. The preceding trace inequality with k=2m-5 gives

    delta+(2m-6)/2 <= m delta,
    h <= (m^2-2m+5)/(2m(m-1)).

In particular m=4 gives h<=13/24, strictly better than the dimension-free sum bound 5/8. Equality at h=13/24 is impossible: equality in the budget forces G 1=0 (PSD and zero quadratic form), hence W 1=delta 1 with delta=1/3. The symmetric nonnegative W then has operator norm <=1/3, by the absolute row sum bound. On the subspace perpendicular to 1, H is bounded below by (1/2)I. Thus G is positive definite there, contrary to the existence of a nonzero kernel vector perpendicular to 1 (kernel dimension >=3). The threshold graph of inner products strictly below -13/24 is K_{4,4}-free; even the nonstrict threshold is excluded. For m=5, h<=1/2, so every strict negative graph at threshold >=1/2 is K_{5,5}-free. The h=1/2 endpoint for m=5 is attainable with five vectors having mutual inner products 1/2 and their negatives.

Asymmetric exclusions, using the rational condition above, are:

| (a,b) | h | r | delta | det(M-delta I) | strict trace gap |
|---|---:|---:|---:|---:|---:|
| (3,5) | 23/40 | 3/2 | 13/60 | 61/14400 | 1/120 |
| (3,6) | 113/200 | 7/4 | 23/100 | 837/20000 | 1/140 |
| (4,5) | 53/100 | 11/10 | 73/200 | 7049/440000 | 23/2200 |
| (4,6) | 53/100 | 13/10 | 33/100 | 5081/32500 | 3/260 |

All entries are independently checkable rational arithmetic. These are sufficient exclusions, not asserted sharp thresholds. At h=9/16, the K44 reference matrix itself has eigenvalues 1/4, 19/4 and six copies of 1/2, so is a rank-eight physical Gram counterexample to dropping the rank-five hypothesis. The previous campaign's sharp K34 exclusion for h>1/sqrt(3) remains stronger for that different size; it does not imply K44-free at h=9/16.

## 3. Exact degree caps at the three weak thresholds

For h in {13/24,11/20,9/16}, project the negative neighbors of an anchor onto the hyperplane perpendicular to the anchor and normalize. Write a_i for the positive height along the negative anchor; a_i>=h>1/2. A height 1 permits no other neighbor. Otherwise the projected pair dot is at most

    (1/2-a_i a_j)/sqrt((1-a_i^2)(1-a_j^2)) <= s=(1/2-h^2)/(1-h^2).

The last expression is decreasing in either height on this interval: its partial derivative in a_i has numerator a_i/2-a_j<0 and a positive denominator. The projected code lies on S^3. Use the classical Delsarte addition theorem with dimension-four normalized Gegenbauer polynomials P0=1, P1=t, P2=(4t^2-1)/3, P3=2t^3-t. The degree-three polynomial f(t)=(t-s)(t+2/3)^2 is nonpositive for t<=s. Its coefficients are respectively (4/3-s)/4-4s/9, 1/2+4/9-4s/3, 3(4/3-s)/4, 1/2; all are positive at the three specified rational values of s. Thus the usual sum of f gives d<=f(1)/f0. The exact bounds are 28800/1909, 20000/1373, and 512/37 respectively, giving integer degree caps D=15,14,13. This is an ordinary analytic application of positive zonal kernels, not numerical certification. The kernels through degree three can also be seen directly via scalar, vector, trace-free rank-two and trace-free rank-three tensor feature inner products.

## 4. Four-point transfer

Let a simple graph be K44-free and have maximum degree D. Write d_x for its degrees, c_xy for common-neighbor counts, E for edges, W2=sum_x binom(d_x,2) for wedges, S3=sum_x binom(d_x,3) for three-edge stars and Q4 for four-cycles, counted as non-induced subgraphs. Each four-set of vertices has at most three common neighbors. Since binom(k,2)<=k for k=0,1,2,3, double counting yields

    sum_{x<y} binom(c_xy,4) <= sum_x binom(d_x,4).

For integer d in [0,D], each of the cubics

    P(d) = binom(d,4) - d(d-r)^2(d-D)/24,  1<=r<=D,
    P'(d) = binom(d,4) - d(d-r)(d-r-1)(d-D)/24, 1<=r<D

is >=binom(d,4), because the displayed product is nonpositive (in the second family, use integrality). For any integer j>=3, define the quadratic

    L_j(c)=c[(j-1)(j-2)(j-3)/24 + (j-1)(j-2)(c-j)/8].

It satisfies L_j(c)<=binom(c,4) on nonnegative integers. Indeed for positive c, binom(c,4)/c=(c-1)(c-2)(c-3)/24 has nondecreasing forward differences (c-1)(c-2)/8 on positive integers, and the supporting line through j,j+1 is below the sequence. The c=0 case is equality.

Expand P=A d+B2 binom(d,2)+C binom(d,3) and L=U binom(c,2)+V c. Since sum_{x<y} c_xy=W2 and sum_{x<y} binom(c_xy,2)=2Q4, we obtain the exact linear constraint

    2 A E + (B2-V) W2 + C S3 - 2 U Q4 >= 0.

For h=9/16, D=13, r=4, j=3, the first upper family yields

    108 E + 45 S3 >= 58 W2 + 12 Q4.

This excludes the abstract K44 graph plus 35 isolates (E,W2,S3,Q4)=(16,48,32,36), with exact slack -48; every four-vertex induced subgraph of that graph is itself K44-free, so the inequality is a nontrivial global incidence transfer. It is not a claim that this graph is a realizable code. For N=43, divide the E coefficient by binom(41,2)=820, the wedge coefficient by 40, and leave the star and cycle coefficients unchanged when evaluating each four-set; every edge/wedge/star/cycle then has the correct multiplicity in the sum. Integer rescaling is optional. Strict edge threshold semantics must be preserved in continuous-domain certification.

The exact checker enumerates both cubic families and j=3,4,5,6 at the three thresholds, giving 324 row definitions. It verifies all degree/codegree polynomial checks, the rational spectral endpoints, independent graph-count lift on padded K44, K36 and K55, and the explicit negative control. The K36 control is graph-theoretically K44-free; it is not asserted physically realizable at every threshold. No third-party data is needed. These are supplementary necessary constraints and no global optimization result.

## Provenance and reproducibility

Run python3 check.py (standard library only). Classical ingredients: Gram matrices, the elementary spectral trace inequality (Ky Fan principle), Delsarte–Goethals–Seidel positive zonal kernels, and graph incidence counting. Inherits the campaign's previous two-anchor and sharp K34 work, including the public note at https://github.com/zpsparks2026/optimizationproblems/tree/d516e00fb7f9a1f59c205d1d73e267d7b188036c/research-notes/tao-029-sharp-k34 . The stronger external unrestricted benchmark is Tomar's exact upper bound 43, first posted 2026-10-27 (https://www.mefyi.com/papers/kissing-numbers-five-seven/); Tao's catalogue still lists 40–44 at https://teorth.github.io/optimizationproblems/constants/29a.html . Targeted public search did not establish priority for these precise scoped inequalities. No novelty or unrestricted record claim. Native independent evaluation requested separately; no native execution, Governor disposition, Lean kernel certification, external independent verification, or catalogue submission is asserted.
