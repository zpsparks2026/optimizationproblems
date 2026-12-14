# Two local occupancy inequalities for five-dimensional spherical codes
**Zach Sparks — falsIF.ai, 2026-12-14.** GPT-assisted derivation and exact arithmetic; previous campaign contributors' geometric and dual methods acknowledged. Scoped conventional mathematical proof, not an improved unrestricted kissing-number bound, a novelty assertion, or a native/Lean/Governor certification. Independent external review pending.

## Statement
Let X be N>=4 distinct unit vectors in R^5 with x·y<=1/2 for distinct x,y. For an ordered triple (a,b,c), call it eligible if its three inner products (ab,ac,bc) lie within epsilon entrywise of the template below. For other points y define A by its three correlations (ay,by,cy) lying within epsilon of the target; define B by the three indicated signed correlations being at least h. All intervals are closed. Write n_A,n_B for their counts.

| Case | triple template | A target | epsilon | B signs | h | K |
|---|---|---|---|---|---|---|
| I | (-7/8,-1/4,1/8) | (-3/8,1/2,-3/4) | 1/11000 | (-,+,-) | 9/20 | 5 |
| II | (-1/2,1/2,-1/2) | (-3/4,1/2,0) | 1/100 | (-,+,+) | 2/5 | 1 |

**Theorem.** For every eligible triple, K n_A+n_B<=K. The induced symmetric four-point kernel, defined by summing over the 24 orders of each four-subset, is nonnegative in aggregate:
```
R_N(a,b,c,y) = T(a,b,c) [K - (N-3)(K I_A(y)+I_B(y))]
sum_{ordered distinct (a,b,c,y) in X^4} R_N >= 0.
```
T is the eligibility indicator. This is a necessary aggregate inequality, not pointwise nonnegativity, and holds for continuous Gram data, not merely a sampled grid.

## Proof
For any real weights w on a triple let v=sum_i w_i a_i. If the triple Gram H is entrywise epsilon-close off-diagonal to the template G, then ||v||^2=w^T H w<=U=w^T G w+epsilon sum_{i!=j}|w_i w_j|. If a category entails v·y>=M>0, then the height of y along the unit axis v/||v|| is at least M/sqrt(U). In particular v is nonzero if the category has a member.

For A use w_A=(-9,14,-31) in I and (-7,3,5) in II. Take M_A=w_A·target-epsilon sum|w_Ai|. For B use w_B=(-3,0,-3) in I and (-3,3,5) in II; each weight has the prescribed sign, so M_B=h sum|w_Bi|. Exact substitution gives:

| Case | M_A | U_A | 4 M_A^2-3 U_A | M_B | U_B | cap margin |
|---|---|---|---|---|---|---|
| I | 369821/11000 | 6658589/5500 | 26900853541/30250000 | 27/10 | 74259/5500 | 2 M_B^2-U_B=5931/5500 |
| II | 33/5 | 2771/50 | 399/50 | 22/5 | 1139/50 | 4 M_B^2-3 U_B=91/10 |

A cap of height squared >3/4 contains at most one code point: two distinct points have squared sum norm <=3, while its squared axial projection would exceed 3. Thus n_A<=1 in both cases and n_B<=1 in II. In I the B height squared exceeds 1/2, so distinct B vectors have strictly negative pairwise dot products after orthogonal projection to the four-dimensional complement of the axis. There are at most five such projections: if six or more existed, affine dependence would give a nonzero linear dependence with coefficients summing to zero. Split the positive and negative coefficients, obtaining equal positive weighted sums of disjoint groups. Their common squared norm is strictly negative by the strict cross-dot inequalities, a contradiction. Hence n_B<=5.

A and B cannot coexist. In I order the four anchors as (a,b,A,c) and in II as (a,A,b,c), where A now denotes a point in category A. Their Gram matrix differs off-diagonal by at most epsilon from the corresponding unit-diagonal center with off-diagonals in order 01,02,03,12,13,23:
- I: (-7/8,-3/8,-1/4,1/2,1/8,-3/4);
- II: (-3/4,-1/2,1/2,1/2,0,-1/2).

Use weights w=(-120,98,-252,-274) or (-10,-8,6,10), respectively, on these four anchors. For any putative B point y, the signs give the lower bound M on the weighted correlation; the remaining coordinate has upper bound 1/2 (its weight is negative). Direct rational evaluation gives:

| Case | M | upper bound U on squared norm of weighted anchors | M^2-U |
|---|---|---|---|
| I | 477/5 | 12510494/1375 | 3601/1375 |
| II | 32/5 | 1014/25 | 2/5 |

The strict positive margin contradicts Cauchy-Schwarz since y is unit. The two categories are disjoint already from their defining intervals, so this applies to distinct points. Thus either n_A=0 and n_B<=K, or n_A=1 and n_B=0. This proves the local inequality. For the transfer, summing R_N over the N-3 possible fourth points for each eligible triple gives (N-3)(K-K n_A-n_B)>=0. Summing the triples proves the claim. Equivalently sum the symmetrized row once per unordered four-subset.

## Exact support certificate and nonredundancy
For a positive definite four-anchor Gram G and box B of allowed fifth correlations, minimize t^T G^{-1}t over B. A feasible vector t=Gp with p·t=q=p^TGp and p·z>=q for all z in B certifies the exact minimum, by expanding the quadratic difference. The box-minimum condition follows coordinatewise from the sign of p. If q<=1 a unit completion exists in R^5 by adding an orthogonal component of length sqrt(1-q) to the prescribed projection; if q>1 it is impossible. For an epsilon-close Gram, Cauchy-Schwarz still excludes if q^2>q+epsilon sum_{i!=j}|p_i p_j|. Positive definiteness of the centers follows from their leading principal minors (also verified by the supplied replay).

In case I the box is (-,+,*,-) at h=9/20, where * is [-1,1/2], + is [h,1/2], and - is [-1,-h]. The minimizer is (-9/20,9/20,1/2,-9/20), p=(-24/19,98/95,-252/95,-274/95), q=477/475>1. Determinant 57/4096. Robust exclusion for epsilon<477/4886900. Dropping each anchor's restriction separately (replace its interval by [-1,1]) gives exact minima 18/25,677/800,27/50,27/125, all below 1. Feasible t witnesses in drop order:
(-9/40,9/20,1/2,-9/20);
(-9/20,19/64,1/2,-9/20);
(-9/20,9/20,27/40,-9/20);
(-9/20,9/20,21/100,9/100).

In case II the box is (-,*,+,+) at h=2/5. Minimizer (-2/5,1/2,2/5,2/5), p=(-2,-8/5,6/5,2), q=32/25. Determinant 5/64. Robust epsilon<28/2675. Drop minima 16/25,22/25,17/25,16/75; feasible witnesses:
(0,2/5,2/5,2/5);
(-2/5,3/4,2/5,2/5);
(-2/5,1/2,-1/10,2/5);
(-2/5,1/3,2/5,-4/15).
Thus the two exact box exclusions require all four anchor restrictions at these centers. Dropped witnesses are not claimed to satisfy the dropped kissing restriction.

## Reproducibility and scope
Run `node analyze.js > certificates.json` and `node independent_check.js certificates.json`. The generator and independent exact integer/Cramer's-rule checks were executed as JavaScript functions, not through separate Node CLI invocations. 2,592 support certificates over four rational Gram centers, four thresholds, two box conventions and 81 patterns; 1,099 infeasible, 1,493 feasible. Independent checks included 64 drop-anchor tests of 16 full-support patterns, with two irreducible cases above. Six corrupted certificates rejected and the valid zero witness retained. An earlier generator flag named negative_control_reject_feasible_zero was preassigned rather than tested; only the independent executed controls are evidence.

Internal exact replay on the original owner S48 4,933-atom grid (matrix SHA256 0fba315c45371e8471452bdc241609e69afc797185783227e23c9c9f04b8237d): at N=43 case I row has one negative value -195 at original atom 1291, 4912 zeros, 20 positives. Case II has one negative value -38 at atom 1994, 4808 zeros, 124 positives. Both rows were also evaluated on all 91,390 four-subsets of the physical D5 root code (40 points); case I had zero eligible triples (vacuous), case II had 2400 eligible ordered triples and aggregate 88800, matching direct counting. The original optimizer matrix is not redistributed. These finite replay checks are not the proof, which is given above. Standard spherical-code SDP context: Bachoc and Vallentin, https://doi.org/10.1090/S0894-0347-07-00589-9; public catalogue https://teorth.github.io/optimizationproblems/constants/29a.html. No new unrestricted bound or claim of novelty; Tomar's reported unrestricted upper bound is 43, whereas the catalogue's established entry is 44. New native execution, independent admission, full Lean proof and external certification have not occurred. No Governor release is asserted.
