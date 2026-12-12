# Sharp four-anchor completion-pair separation and four-point transfer
Zach Sparks / falsIF.ai, 2026-12-11 Central. GPT-6.2 derivation and exact local replay. Supplementary theorem only; no unrestricted kissing-number improvement, literature novelty assertion, independent external verification, full kernel proof or new native receipt.

Let C be a finite unit-vector code in R^5 with distinct dots <=1/2. Fix h in (1/4,1/2], and four distinct anchors x_1,...,x_4 whose six pairwise dots lie in [h,1/2]. For any two distinct common h-neighbors u,v (each has four anchor dots in [h,1/2]), the following sharp uniform bound holds:
 
u·v <= B(h) = 2 max{U(h),W(h)} - 1,
U(h)=1/(1+3h), W(h)=(8h^3+4h^2-6h+3)/(8h+1).

The switch is h0=(sqrt(73)-5)/12, about .29533: W dominates below h0 and U above. In particular h>=1/3 gives B(h)=(1-3h)/(1+3h)<=0, h=2/5 gives -1/11, and h=1/2 gives -1/5. This strengthens the preceding four-anchor theorem, which only required the two completions not to be h-adjacent. The endpoint h=1/4 is NOT included in the pair-separation theorem because same-side completions may exist there.

## Exact projection envelope
Let G be the 4x4 anchor Gram and a a common-neighbor height vector. Put d=1/2-h. For c in R^4, Q=sum c_i^2, S=sum c_i, T=sum |c_i|, the signed expansion with same-sign dots >=h and opposite-sign dots <=1/2 yields
c^T G c >= (1/2+d)Q-d T^2/2+(1/2-d/2)S^2 >= h Q+(1/2-d/2)S^2,
since T^2<=4Q. Thus G is positive definite, including at h=1/4. The squared length q of a neighbor projection is a^T G^(-1)a = max_c (2a^Tc-c^TGc), by completing the square.

Split the coefficients into p positive and m negative, with absolute sums P,M. Zero coefficients may be assigned to either sign class to make p+m=4 whenever both signs occur; using these enlarged sizes only weakens the Cauchy bound. For mixed signs,
2a^Tc <= P-2hM,
c^TGc >= A P^2+B M^2-PM,
A=h+(1-h)/p, B=h+(1-h)/m.
Here Cauchy bounds the sum of squares within each sign class; the cross term uses the upper dot 1/2. Since A B>1/4 for h>=1/4 and p,m in {1,2,3} summing to 4, unconstrained maximization over real P,M (an upper bound on the nonnegative quadrant) gives
W_p = (B/4-h/2+A h^2)/(AB-1/4).
If all coefficients are nonpositive, the objective is <=0. If all are nonnegative (including zeros), the objective is <= P-((1+3h)/4)P^2 <= U.

Explicitly
W_1=(12h^2-4h+1)/(8h+1),
W_2=(4h^3+4h^2-3h+1)/(2h(h+2)),
W_3=W.
The following exact differences prove W_1,W_2<=W:
W_1-W=-2(h-1)(2h-1)(2h+1)/(8h+1);
W_2-W=-(h-1)(2h-1)(2h+1)(4h^2+6h-1)/(2h(h+2)(8h+1)).
All denominators are positive, (h-1)(2h-1)>=0, and 4h^2+6h-1>0 on [1/4,1/2]. Finally
W-U=(2h-1)(2h+1)(6h^2+5h-2)/((3h+1)(8h+1)).
The quadratic is strictly increasing on this interval and vanishes at h0. Hence q<=max(U,W)=:L.

For sharpness of the envelope, U is attained when all anchor dots are h and all heights 1/2. W is attained when three anchors have mutual dots h, the remaining anchor has dots 1/2 to those three, and the heights are (1/2,1/2,1/2,h). Indeed in the maximizing mixed-sign class p=3,m=1, coefficients constant within the groups have sums P=6(1-h)/(8h+1)>0 and M=(3-4h-8h^2)/(8h+1)>0 when h<=h0<3/10. They attain equality in every bound. The Gram matrices are positive definite by the same signed argument. Both branch maxima are <1: 2W-1-h=(h-1)(4h-1)(4h+5)/(8h+1)<=0 and 2U-1-h=-(3h^2+4h-1)/(3h+1)<0 on the interval. For h>1/4 the first difference is strict also.

## Transfer to two completions and sharpness
Use the previously proved four-anchor signed-rank theorem (linked below): for h>1/4 any two distinct common neighbors have nonzero residuals on opposite sides of the one-dimensional orthogonal complement. For completeness, the proof is that a same-side pair gives a dependence of six vectors with the two completion coefficients opposite in sign; all other pairs are h-edges. The six-vector signed estimate is >=(2h-1/2)sum c_i^2+(1/2-d/2)(sum c_i)^2>0, contradicting dependence. Five-clique independence follows by padding with zero coefficients. Thus if q_u,q_v are the squared projection lengths,
u·v = p_u·p_v-sqrt((1-q_u)(1-q_v)) <= L-(1-L)=2L-1,
by Cauchy and q_u,q_v<=L<1.
Each maximizing Gram/height construction above realizes two completions with identical projections and opposite residuals of length sqrt(1-L) in R^5, with dot exactly 2L-1. All their anchor dots are allowed and their mutual dot is <h<=1/2. Thus the bound is sharp for every h in the stated open/closed interval. The construction is explicit by a Gram factorization; no downloaded coordinate data.

## Four-point consequence (actual mathematical transfer, not an implemented solver)
For ANY unordered pair u,v of C with u·v>B(h), its common h-neighbor graph has no K4: such a K4 would be four anchors contradicting the pair bound. If k is its common-neighbor count and e the number of h-edges within those neighbors, Turan's theorem gives e<=floor(k^2/3). Therefore
3e <= k+2 binom(k,2).
For any nonnegative weight w(u·v) supported on (B(h),1/2], summing gives a linear inequality on weighted triple and four-point distributions: sum_{u<v} w(u·v)[k+2 binom(k,2)-3e]>=0. The k term counts triples, the binomial and e terms count four-point subsets with a distinguished pair. This permits an exact four-point cut without a six-point optimization variable, even when the distinguished pair is NOT an h-edge. At h=1/2 the condition is u·v>-1/5; strict support is essential. No claim that this cut excludes every 43-point code. Standard Turan theorem reference: P. Turan, On an extremal problem in graph theory, Mat. Fiz. Lapok 48 (1941), 436–452.

## Reproduction and comparison
Run python3 replay.py (standard library only). It enumerates the 64 anchor Gram vertices and 16 height vertices for 31 rational h values, exact Gaussian elimination and exact comparisons. This corroborates the maximum and switch at sampled points; the analytic proof above handles all continuous values, not grid inference. The five negative controls reject the tempting U-only formula below the switch. observed.json records actual output.
Inherited four-anchor theorem: https://github.com/zpsparks2026/optimizationproblems/blob/fb9f421cfc4dd3a4f211c6d0b357d798cb410c71/research-notes/tao-029-four-anchor-rank/README.md .
Catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44; Tomar's preprint reports <=43 (first posted October 27 2026, November 12 version https://hexagonmath.org/2611.00376v1), not independently replayed here. No relevant Feng same-scope result found in limited search. No literature novelty claim, no unrestricted improvement, no catalogue submission. No new native receipt or Governor disposition; independent admission and existing resource allowance are outstanding.
