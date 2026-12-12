# Exact asymmetric two-anchor occupancy in five-dimensional kissing configurations
Zach Sparks / falsIF.ai — 2026-12-11 Central. GPT-6.2 derivation and local exact arithmetic. This is a supplementary local geometric theorem, not an unrestricted kissing-number improvement, a literature novelty claim, a full native/kernel proof, or independent external review.

## Theorem and exact strata
Let C be any unit-vector code in R^5 with distinct inner products <=1/2. Fix distinct anchors u,v with t=u·v, and independently chosen thresholds a,b in [2/5,1/2]. Write k for the number of other vectors x with u·x>=a and v·x>=b. If t=-1, k=0. Otherwise define
```
q = (a^2+b^2-2tab)/(1-t^2).
```
The **sharp** upper bound M(q), over all such codes with the fixed anchor pair, is exactly the following. Intervals include their right endpoint:
```
q > 1                  : 0
3/4 < q <= 1           : 1
2/3 < q <= 3/4         : 2
5/8 < q <= 2/3         : 3
1/2 < q <= 5/8         : 4
q7 < q <= 1/2          : 6
q8 < q <= q7           : 7
1/4 < q <= q8          : 8
q <= 1/4               : 9  (only q>=16/75 can occur)
```
Here q7 is the unique root of 64q^3-144q^2+96q-19=0 in (3669/10000,367/1000); q8=1/2-sqrt(2)/8 is the smaller root of 32q^2-32q+7=0. The maximum never equals five. The exact local maximum is realized by a code containing the two anchors and M(q) common neighbors, not necessarily extendible to a large kissing configuration.

## Proof
For -1<t<=1/2 write the projection of a point of anchor heights A,B onto the anchor span as
p(A,B)=((A+B)/sqrt(2(1+t)),(A-B)/sqrt(2(1-t))).
Let p0=p(a,b) and q=||p0||^2. On A>=a,B>=b, A,B<=1/2, p·partial_A p=(A-tB)/(1-t^2)>0 and p·partial_B p>0, since A,B>=2/5 and t<=1/2. Thus q is the minimum squared projection norm. If q>1 no vector is possible; if q=1 only p0 is possible (strict monotonicity forces A=a,B=b). The case t=-1 is immediate.

For -2/5<=t<=1/2, the following monotonicity proof is inherited and extended from the symmetric positive-cap note at https://github.com/zpsparks2026/optimizationproblems/blob/bed7f36ef5f256b68a3d0640dbbfb2565028e29d/research-notes/tao-029-positive-cap/README.md . All heights lie in [h,1/2] for h=2/5, d=1/2-h=1/10. For two projections p,p', both have squared norm <= 1/(2(1+t))+d^2/(2(1-t)) <=5/6+1/100<1. Their normalized perpendicular residuals have dot <=
g(p,p')=(1/2-p·p')/sqrt((1-||p||^2)(1-||p'||^2)).
Put E=1/2-p·p', D=1-||p||^2. The projection formula gives
E-D/2 <= (1/4-2h^2)/(1+t)+3d^2/(4(1-t)) <= -19/600.
For t>=0, (p'·partial_A p)/(p·partial_A p)>=(h-t/2)/(1/2-th)>=1/2, because 2h-1/2-t(1-h)>=0. For t<0 the ratio is >=2h>1/2. The same holds for B and, by exchange, both heights of p'. The sign of the partial derivative of g in A is the sign of
-(p'·partial_A p)D+E(p·partial_A p)<0.
Consequently g strictly decreases in each of the four heights on the full rectangle. Its largest value on the asymmetric rectangle is attained at p=p'=p0, giving
s=(1/2-q)/(1-q).
The residuals are distinct unit vectors in R^3 (the displayed upper bound is <1).

For -1<t<-2/5 the same projection formula gives p·p'>=2h^2/(1+t)-d^2/(2(1-t))>8/15-1/280>1/2. If k>=2 all residuals are nonzero and their normalized mutual dots are strictly negative. At most four such vectors exist in R^3: an affine dependence among five with coefficients summing to zero equates two nonempty positive combinations, whose inner product is strictly negative, contradicting the square of the shared sum. Moreover p0·p>=q for every admissible projection, since each derivative of p0·p in either height is positive. Hence every x has x·(p0/sqrt(q))>=sqrt(q). For k>=1, the norm of the sum of all k such x is at least k sqrt(q) and its square is at most k(k+1)/2 by the code constraint. Thus q<=(k+1)/(2k). Here q>=2h^2/(1+t)>1/2, so the exact necessary bounds for k=1,2,3,4 are q<=1,3/4,2/3,5/8 respectively. They coincide with the s thresholds of the tetrahedral/simplex codes below.

In either branch the lower construction is explicit in terms of a three-dimensional code: take any unit residual code z_i in the perpendicular R^3 with distinct dots <=s, and set x_i=p0+sqrt(1-q) z_i. Then x_i are unit, anchor heights exactly a,b, and mutual dots <=q+(1-q)s=1/2. Both anchors and all x_i form an admissible R^5 code. For q=1 use the single vector p0; for q>1 or t=-1 use no neighbors. Thus the local cap is sharp, using the exact known 3D spherical-code optima, with no extension claim.

The optimal maximum pair dot for k=2,3,4,5,6 points on S^2 is respectively -1,-1/2,-1/3,0,0 (simplex and orthoplex; Rankin 1955). The seven-, eight-, nine-point Tammes optima are respectively the root s7 of 3s^3-9s^2-3s+1=0 in (1/5,1/4), s8=(2sqrt(2)-1)/7, and 1/3 (Schütte–van der Waerden 1951). The 10-point optimum is >2/5 (Danzer 1986; the optimal cosine is the root of 7s^3-4s^2-2s+1=0 in (.4,.41), with opposite signs at the two endpoints). Here q>=(a+b)^2/(2(1+t))>=16/75, so s<=43/118<2/5 and ten are impossible. Rewriting the known residual thresholds in q gives the stated table. In particular
8(1-q)^3 (3s^3-9s^2-3s+1)=64q^3-144q^2+96q-19
and
4[(8(1-q)^2)-(9/2-8q)^2]=-7(32q^2-32q+7).
The first polynomial increases strictly on [1/4,1/2) (derivative 96(2q-1)(q-1)); the second quadratic decreases strictly on that interval. All comparisons in the table may therefore be made with integers and closed boundary signs, not rounded algebraic roots. This proves the exact continuum statement.

## Four-point transfer and replay
For N>=4, on an oriented anchor pair u,v, let B(x) be the asymmetric indicator, and let M=M(q). For the other two points z,w of any unordered four-subset define
```
F = 2M-(N-2)(B(z)+B(w))
G = (M-1)(B(z)+B(w))-2(N-3)B(z)B(w)
```
Summed over all unordered completions, these equal (N-2)(N-3)(M-k) and (N-3)k(M-k), respectively. Both are nonnegative for every actual code; sum over oriented anchor pairs against any nonnegative weight of t. This gives exact local-cap strata in the full continuous domain, not merely on a grid. The symmetric h=min(a,b) cap is weaker or equal; for t=1/4 it gives 8 at a=b=2/5 but the mixed (2/5,1/2) cap is 7. At t=1/2 these two caps are 9 and 8; the both-1/2 cap is 7. These are local sharp bounds.

Run node replay.js L48_WITNESS.json L49_WITNESS.json, fetching the two owner-generated inputs at public commit b61cf30f01c40bfea9e7b12152e204e400f0d23b, research-notes/tao-029-scoped-exclusion/frozen_inputs/. Expected Git blob identities 29157efce8a3e6a09c9b1ed1e669bbe784e1ab59 and a2aea7ede9825f2e1c5ccc1edd50b311f3550279. No input files copied here. The replay evaluates exact q and independently transformed s comparisons on 18,271 rational parameter triples, 51,370 monotonicity comparisons, ten boundary controls, 1,001 derivative-envelope grid checks and six threshold pairs over both historical pseudo-marginals (189 atoms). Strict improvement over the min-threshold symmetric exact cap occurs at 5,492 grid triples; the grid measures this comparison, not proof validity or continuous volume. The generated D5 root code passes 9,360 oriented anchor/threshold checks and 6,580,080 completion comparisons, with 18,720 exact transfer equalities. The pseudo-marginals were already excluded by other cuts; the asymmetric (2/5,1/2) cut adds negative bins relative to the symmetric (2/5,2/5) cut, including L49 t=1/2 second-moment rejection. Observed.json contains exact weighted numerators (divide by inherited weight denominator, no further orientation normalization). Independent.py implements the s-based comparison with Python Fraction, matching grid counts, and checks seven exact proof endpoint inequalities. All local tests are distinct from independent external verification. No new continuous SDP optimization or infeasibility is asserted.

References: Rankin, The closest packing of spherical caps in n dimensions, Glasgow Math. Assoc. 2 (1955), 139–144, doi:10.1017/S2040618500033219. Schütte and van der Waerden, Math. Ann. 123 (1951), 96–124, doi:10.1007/BF02054944. Danzer, Finite point-sets on S^2 with minimum distance as large as possible, Discrete Math. 60 (1986), 3–66, doi:10.1016/0012-365X(86)90002-6. Cohn exact table and archive https://dspace.mit.edu/handle/1721.1/153543 (https://spherical-codes.org/). No third-party coordinates redistributed. The earlier symmetric projection proof and earlier factorial-moment transfer are explicitly inherited; new contribution is the sharp asymmetric strata and exact instantiation. No literature novelty claim. Current Tao catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44, Tomar's preprint first posted 2026-10-27 reports <=43, https://www.mefyi.com/papers/kissing-numbers-five-seven/; not independently replayed here. No unrestricted improvement or catalogue submission. Actual native integration and full kernel proof remain pending independent admission and authorized operator execution. No new Governor disposition.
