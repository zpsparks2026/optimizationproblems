# Five-dimensional kissing configurations: exact two-anchor common-neighbor profile
15 December 2026 (Central). Zach Sparks / falsIF.ai research program. GPT-6.2 coordinator derivation extending the same-day worker's local four-neighbor theorem at threshold 0.65. This is a scoped mathematical note, not a new kissing-number bound or a priority claim. Uses classical projection and simplex arguments; outside review, native admission/execution and Lean certification pending.

**Theorem.** For a spherical kissing code X in R^5 (unit vectors, pairwise inner product at most 1/2), two distinct anchors a,b in X, and t >= sqrt(3/8), let N(t) count other vectors x with both inner products < -t. The maximum of N(t), over all such codes and anchors, is exactly
- 4 for 3/8 <= t^2 < 15/32;
- 3 for 15/32 <= t^2 < 1/2;
- 2 for 1/2 <= t^2 < 9/16;
- 1 for 9/16 <= t^2 < 3/4;
- 0 for t^2 >= 3/4.

**Proof.** Write c=<a,b> <= 1/2. If c=-1 there are no common neighbors. Otherwise their span is two-dimensional. For distinct common neighbors x,y, define u=(-<a,x>,-<b,x>), v=(-<a,y>,-<b,y>), with entries in (t,1]. Their projected inner product is u^T B^{-1}v, where B=[[1,c],[c,1]]. If c<=0, all entries of B^{-1} are nonnegative, so the bilinear expression strictly exceeds its value at u=v=(t,t). If 0<c<=1/2, each coefficient of B^{-1}v is strictly positive, since v_i-c v_j>t-c>0; the same holds with u and v reversed. Thus decreasing coordinates to t strictly decreases the expression. In both cases the projected inner product exceeds 2t^2/(1+c) >= 4t^2/3 >= 1/2. The residuals in the three-dimensional orthogonal complement therefore have strictly negative mutual inner products. At most four such vectors can exist: any five vectors in R^3 have a nontrivial affine dependence, with coefficients summing to zero; the positive and negative parts give equal positive combinations of disjoint groups, whose inner product would be strictly negative, contradicting their common squared norm. This gives N<=4.

For m=N>=1, each common neighbor has projection along the unit vector (a+b)/||a+b|| strictly less than -2t/sqrt(2+2c). Thus ||sum x_i||^2 > m^2*2t^2/(1+c) >= 4m^2 t^2/3. The kissing inequalities also give ||sum x_i||^2 <= m + m(m-1)/2. Consequently t^2 < 3(m+1)/(8m), including m=1. Substituting m=1,2,3,4 yields the stated upper bounds with the correct strict endpoints.

For attainment of m in {2,3,4}, take anchors with c=1/2; choose a rational s>t with s^2 <= 3(m+1)/(8m). Let e=(a+b)/sqrt(3), q=4s^2/3, and x_i=-sqrt(q)e+sqrt(1-q)w_i, where the w_i form a regular unit simplex with m vertices in the three-dimensional perpendicular space. Then <a,x_i>=<b,x_i>=-s; the x_i have pairwise inner product (m q-1)/(m-1)<=1/2. For m=1 use one unit perpendicular vector and choose t<s<sqrt(3/4). The code consists of the two anchors and these m vectors; no extension to 43 points is asserted. The upper bounds and constructions coincide at all stated thresholds.

**Exact controls executed by the coordinator.** The following independently derived rational Gram examples were checked using JS BigInt: (m,s,q,off-diagonal among common neighbors) = (4,2/3,16/27,37/81), (3,7/10,49/75,12/25), (2,18/25,432/625,239/625), (1,4/5,64/75,not applicable). The rank is at most five, since the simplex spans at most three perpendicular dimensions. Reproduce with Python standard library:
```python
from fractions import Fraction as F
for m,s in [(4,F(2,3)),(3,F(7,10)),(2,F(18,25)),(1,F(4,5))]:
    q=4*s*s/3
    assert 0<q<1
    if m>1:
        assert (m*q-1)/(m-1)<=F(1,2)
    assert s*s<F(3*(m+1),8*m)
assert F(3,8)<F(13,20)**2<F(15,32)
```
The universal proof, not the sample controls, establishes the result. The earlier 0.65 cutoff can be replaced by sqrt(3/8) (~0.6123724357) for the four-neighbor constraint, with stronger integer limits at higher cutoffs.

Classical context: Rankin's simplex bound (R. A. Rankin, The closest packing of spherical caps in n dimensions, Proc. Glasgow Math. Assoc. 2 (1955), 139–144); the affine-dependence proof above is self-contained. See also Henry Cohn's spherical-code background, https://cohn.mit.edu/spherical-codes/. Novelty has not been established; no external data are redistributed. No native receipt, Governor release, full kernel certification or catalogue record claimed. The global objective tau_5<=42 is unchanged.
