# Robust positive two-anchor cap inequalities in dimension five
Zach Sparks / falsIF.ai research, 2026-12-11. Scoped conventional theorem and exact computational replay; not an unrestricted kissing-number improvement, not a novelty or native/kernel certification claim.

Let C be any finite subset of the unit sphere in R^5 with distinct inner products at most 1/2. For distinct anchors x,y with t=x·y, let k_h count other z with x·z,y·z >= h. Then
* k_(2/5) <= 9;
* k_(4331/10000) <= 8;
* k_(1231/2500) <= 7.
These bounds hold uniformly over all anchor pairs (including noncontacts), without the S07 variance assumption.

Proof. Fix 2/5 <= h <= 1/2 and d=1/2-h. For t=-1 no common neighbor exists. Otherwise t<1, and the projection of z onto the anchor plane has orthonormal coordinates p=((a+b)/sqrt(2(1+t)),(a-b)/sqrt(2(1-t))), where a=x·z,b=y·z belong to [h,1/2]. If 1+t<2h^2 no common neighbor exists. For two such projections p,q, p·q >= 2h^2/(1+t)-d^2/(2(1-t)). For t<-2/5 this exceeds 1/2, since 2h^2/(1+t)> (8/25)/(3/5) and d^2/(2(1-t)) < 1/280. Thus residual vectors in the three-dimensional orthogonal complement have strictly negative mutual products. If there are at least two, none has zero residual; normalize them. At most four strictly mutually obtuse unit vectors exist in R^3: five would have an affine dependence with coefficients summing to zero, and equating the positive and negative weighted sums gives a squared norm strictly negative. Thus k_h<=4 in this case.

For -2/5<=t<=1/2 all projections in the indicated rectangle have norm squared at most 1/(2(1+t))+d^2/(2(1-t))<=5/6+1/100<1. Normalize their residuals; their inner products are at most
g(p,q)=(1/2-p·q)/sqrt((1-||p||^2)(1-||q||^2)).
Write A=1/2-p·q and D=1-||p||^2. The rectangle estimates give
A-D/2 <= (1/4-2h^2)/(1+t)+3d^2/(4(1-t)) <= -19/600 < 0.
Also p·partial_a p>0 and q·partial_a p >= (p·partial_a p)/2: for t>=0 the ratio is bounded below by (h-t/2)/(1/2-th)>=1/2, because 2h-1/2-t(1-h)>=0. For t<0 the ratio is at least 2h. The same applies to b and to the other projection. Differentiation shows that the sign of the derivative of g with respect to a is the sign of -(q·partial_a p)D+A(p·partial_a p), which is negative. The identical argument applies to all four heights. Consequently
g(p,q)<=s_h(t)=(1+t-4h^2)/(2(1+t-2h^2)),
the value when all four heights equal h. This function is increasing in t, so it is bounded above by (3-8h^2)/(6-8h^2).
The classical exact small Tammes optima in R^3 for 8,9,10 points have maximum inner products respectively (2 sqrt(2)-1)/7, 1/3, and >2/5. The endpoint comparisons in replay.js are exact integer inequalities (for 8 points square 7s+1<sqrt(8), both sides positive). This proves the three bounds. The bound h=4923/10000 fails the sufficient eight-point endpoint comparison; we do not claim optimal thresholds.

Four-point transfer. Put B(z)=1 if z is a common h-neighbor of a fixed pair, 0 otherwise. For N=|C|>=4 and any nonnegative weight f(t), sum over all unordered four-subsets and their six unordered anchor pairs, with z,w the two other points. The following two sums are nonnegative:
  sum f(t) [2M-(N-2)(B(z)+B(w))],
  sum f(t) [(M-1)(B(z)+B(w))-2(N-3)B(z)B(w)].
Here M is any valid cap above, or a valid t-specific cap. For each anchor, the respective completion sums equal (N-2)(N-3)(M-k_h) and (N-3)k_h(M-k_h), by counting occurrences. Thus the inequalities are valid on the full continuous code domain, not just a grid. Discontinuous f,B require exact support partitions (or independently proved substitutes) in a continuum dual. This is a constraint, not a dual certificate ruling out 43.

Replay. Use f=indicator(t=1/2) on the previously frozen L48/L49 four-point pseudo-marginals, not actual codes, N=43. Their public source is the pinned owner-generated commit b61cf30f01c40bfea9e7b12152e204e400f0d23b, paths research-notes/tao-029-scoped-exclusion/frozen_inputs/L48_WITNESS.json and L49_WITNESS.json in zpsparks2026/optimizationproblems. Fetch exactly those two files and run node replay.js L48_WITNESS.json L49_WITNESS.json. Ordered and unordered enumeration agree exactly. The 40-point D5 root set is a positive control (780 pairs). observed.json records actual exact sums, each divided by weights_den for the expected six-anchor sum. The strong cap gives negative second-moment sums for both historical witnesses, which had already failed other necessary localizers; no first rejection claim. Positive contact cuts do not exclude all pseudo-marginals or all 43-point codes.

Attribution: Schütte and van der Waerden, Auf welcher Kugel haben 5, 6, 7, 8 oder 9 Punkte mit Mindestabstand Eins Platz?, Math. Ann. 123 (1951), 96–124, doi:10.1007/BF02054944; Danzer, Finite point-sets on S^2 with minimum distance as large as possible, Discrete Math. 60 (1986), 3–66; exact small-code table and references https://cohn.mit.edu/spherical-codes/ (data citation https://hdl.handle.net/1721.1/142661). Classical spherical projection and Tammes optima are inherited, not claimed novel. This package supplies a uniform height-box monotonicity proof and explicit factorial-moment transfer. No third-party coordinate data republished. Tao catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44; Tomar reports 43, not independently replayed here. No unrestricted bound or catalogue submission. Native validation pending independent admission and qualified operator execution; no Governor release.
