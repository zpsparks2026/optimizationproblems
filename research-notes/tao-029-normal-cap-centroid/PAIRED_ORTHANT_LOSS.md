# Opposite-hemisphere paired-orthant loss
Zach Sparks, falsIF.ai. Derivation and exact regression by GPT-6.2, 2026-12-15. Scoped supplementary theorem, not an unrestricted record or certified native result.

Assume C contains four exact ORTHOGONAL antipodal anchor pairs ±u_i. Write coordinates in the frame (u_1,...,u_4,e). Let S count strict high residuals, |h|>1/sqrt(2), and call the other residuals nonstrict. For each of the 16 closed anchor sign orthants sigma (ignoring normal sign), declare it conflicted if there is a strict high point x on the positive side and a strict high point x' on the negative side, each compatible with that anchor orthant, and each having anchor absolute sum L>=4/5. Zero anchor coordinates are compatible with either sign. Let K be the number of distinct conflicted anchor orthants.

Then
    |C| <= 40+S-K.
In particular a hypothetical 43-code with exactly three strict highs cannot have even one such overlap across the normal hemispheres. More generally K>=S-2 excludes N>=43. This adds a loss mechanism even when all strict high points have L<1, where the previous weighted loss did not apply.

## 1. One high point forces low height in its compatible bins
Fix one strict high x with a=|h_x|>1/sqrt(2), sorted absolute anchor coordinates r_1<=r_2<=r_3<=r_4=m, L=sum r_i>=4/5. In any closed compatible full sign bin, consider nonstrict y with b=|h_y|. For fixed b, the projected dot is minimized by an extreme point of the box slice of squared anchor coordinates (0<=p_i<=1/4, sum p_i=1-b^2), assigning larger coordinate magnitudes to smaller r_i. This follows from concavity of sum r_i sqrt(p_i) and the same exchange argument as the pinned fixed-height support theorem. The explicit lower envelope is
    F_x(b)=a*b+(L-m)/2+m*sqrt(1/4-b^2), 0<=b<=1/2;
    F_x(b)=a*b+(r_1+r_2)/2+r_3*sqrt(1/2-b^2), 1/2<=b<=1/sqrt(2).
Each expression is concave on its interval, with matching endpoint at 1/2.

Put b0=9/20. At b0, using a>7/10, L>=4/5, m<=1/2, sqrt(1/4-b0^2)=sqrt(19)/20>1/5, we have
    F_x(b0)>63/200+2/5-3/20=113/200>1/2.
At 1/2, F_x(1/2)=(a+L-m)/2> (7/10+4/5-1/2)/2=1/2.
At 1/sqrt(2), F_x is at least a/sqrt(2)>1/2.
Concavity on both intervals shows F_x(b)>1/2 for every b in [b0,1/sqrt(2)]. Hence every nonstrict y compatible with x in all five signs must have b<b0. This is a continuous result; equality at an endpoint is not silently accepted.

## 2. Two low points cannot share an anchor sign orthant, regardless of normal sign
For squared heights A,B<=q=(9/20)^2=81/400<1/4, the exact same-anchor-sign minimum projected dot is
    (2+sqrt(1-4A)+sqrt(1-4B))/4.
The same capped-simplex extremal argument gives this directly: the magnitudes of each projection at an extreme point are three entries 1/2 and one sqrt(1-4A)/2 (or B), with the fractional entries placed in different coordinates. The normal dot is at least -sqrt(A*B). Therefore
    x dot y >= 1/2+sqrt(1-4q)/2-q >1/2,
since 1-4q-4q^2=1039/40000>0. This contradicts separation for any distinct such low points, even if the normal signs are opposite or zero.

## 3. Fractional-bin accounting
Use the fractional nonstrict occupancy proof in the pinned STRICT_HEIGHT.md: equatorial residuals distribute mass 1/2 to their two compatible full sign bins, sparse boundary residuals distribute 1/4 to four compatible bins, and other nonstrict residuals assign unit mass to one compatible bin. Every residual contributes mass exactly one and every full bin has mass at most one. For each conflicted anchor orthant, Section 1 forces EVERY nonstrict residual compatible with either of its two normal-sign bins to have b<b0. Section 2 forbids two distinct such residuals across their union. Thus the two bins together receive at most one unit of mass, including the case of one equatorial point contributing to both. There is no dependence on how zero coordinates of other residuals were assigned. Distinct anchor orthants are disjoint pairs of bins even when a point is compatible with several bins; fractional masses are counted only once per bin. Summing bounds gives nonstrict count<=32-K. Add eight anchors and S strict highs to establish the theorem.

## 4. Exact sign-mismatch extension
The same theorem holds with a possibly larger K. For any high x and anchor orthant sigma, define E_sigma=sum r_i over coordinates where x has a nonzero sign opposite sigma. For every nonstrict y in sigma with the same normal sign as x,
    x dot y >= F_x(b)-E_sigma,
because flipping the mismatched anchor products subtracts at most 2*r_i*(1/2)=r_i. If all three endpoint values F_x(b0), F_x(1/2), F_x(1/sqrt(2)) strictly exceed 1/2+E_sigma, concavity proves the same b<b0 conclusion. Define a conflicted sigma whenever this endpoint test is satisfied by a high in each normal hemisphere (or the simpler sign-compatible L>=4/5 criterion applies). The identical paired-bin accounting proves |C|<=40+S-K. This is a checkable continuous inequality with no rounding assumption.

Example of overlap with L<1: two strict highs with anchor coordinates (1/2,3/10,0,0) and opposite normal heights ±sqrt(33/50) are mutually compatible (dot=-8/25) and compatible with all eight anchors. Each has L=4/5 and is compatible with four common anchor orthants. Thus this pair forces K>=4 for any containing code. It is a local witness to the applicability of the new loss, not a 43-point witness. The earlier weighted loss for L>1 is zero for this pair.

## Evidence and scope
Run node verify_paired.js. Exact integer regression checks the universal scalar margins, endpoint inequalities on denominator-20 high projection grids, pair-support arithmetic for the small-height region, zero-sign multiplicities, and the explicit local pair. The continuum proof is above; no numerical sample is used as a universal proof. results_paired.json records internal V8 execution only.

Inherited pinned exact fixed-height and fractional occupancy: https://github.com/zpsparks2026/optimizationproblems/tree/b0e9913ac6ef83fe1526682e4059ad7e6d3341d0/research-notes/tao-029-orthant-height-rigidity . The new paired-orthant loss is a scoped improvement relative to that specific count-only and L>=1 weighted inequality, not a novelty assertion against all literature. Tomar reports unrestricted tau5<=43 (October 27 2026); Nyam-Osor reports exclusion of six exact antipodal pairs (November 20 2026). No global existence of four orthogonal pairs, no full exclusion of S=3 or all larger S, no unrestricted improvement, no catalogue record, no independent review/native receipt or Governor release claimed. No third-party data reproduced.
