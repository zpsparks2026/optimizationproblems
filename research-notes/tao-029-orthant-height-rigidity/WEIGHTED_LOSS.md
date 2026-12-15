# Strict-height weighted orthant loss
Zach Sparks, falsIF.ai. GPT-6.2 derivation and internal exact regression, 2026-12-15. Supplement to STRICT_HEIGHT.md. Scoped conventional result; not an unrestricted record.

For each strict high residual x (h_x^2>1/2), write L_x=sum_{i=1}^4 |u_i·x| and z_x=number of its zero anchor coordinates. Let S count strict high residuals as in STRICT_HEIGHT.md. Then

    |C| <= 40 + S - sum_{strict x:L_x>1} 2^{z_x}
                      - (1/2) sum_{strict x:L_x=1} 2^{z_x}.

In particular N>=43 with exactly three strict high residuals forces L_x<1 for each of the three. This refines the count-only inequality and excludes an explicit continuous region of strict-high points even at the same cardinality.

Proof of exact local compatibility: choose a full closed sign orthant compatible with a strict high x and reflect it to nonnegative coordinates. Write x=(r_1,...,r_4,h), 0<=r_i<=1/2 and h>1/sqrt(2). A nonstrict point y in this orthant has squared coordinates p_i in [0,1/4] for i<=4, p_5 in [0,1/2], sum p_i=1. Its dot with x is sum r_i sqrt(p_i)+h sqrt(p_5), concave in p. The vertices of this box slice are exactly three types: p_5=0 with four anchor squares 1/4; p_5=1/4 with three anchor squares 1/4; p_5=1/2 with two anchor squares 1/4. Indeed at most one coordinate is not at its box endpoint; all other endpoints and the required sum are multiples of 1/4. At these vertices, the dot products are, respectively,
    L_x/2,
    (h+sum of the selected three r_i)/2 > L_x/2,
    h/sqrt(2)+(sum of the selected two r_i)/2 > 1/2.
The first strict inequality uses h>r_i for every anchor coordinate. Therefore L_x>1 forbids every nonstrict point sharing a compatible bin. If L_x=1, only the equatorial vertex can satisfy the kissing inequality: any other p has p_5>0, and in a convex decomposition into vertices there is positive weight on a vertex with p_5>0, so concavity gives a dot strictly above 1/2. Conversely if L_x<1 the equatorial vertex has dot <1/2, and by continuity nearby low points with all coordinates nonzero in that same open orthant remain compatible (take y_i=sqrt(1-b^2)/2 and y_5=b>0 small). This sharpness is local for one pair, not global extension.

Apply the fractional occupancy proof of STRICT_HEIGHT.md to the nonstrict points. A strict high x is compatible with exactly 2^{z_x} closed full bins since its normal coordinate is nonzero. Two strict high points cannot share any such bin, their common normal sign gives dot >=h_x h_y>1/2, with nonnegative anchor dot. Thus their bin sets are disjoint. For L_x>1 all its bins receive zero nonstrict mass. For L_x=1 each bin can receive at most the equatorial point's 1/2 mass. The other bins retain the previous upper bound one. Summing masses gives the displayed inequality. If S=3 and N>=43, each positive loss is impossible, yielding L_x<1 for every strict high point. No universal anchor existence or unrestricted 42 bound is implied.

Regression: exact integer parameter grid r_i=a_i/16, 0<=a_i<=8, h^2=(256-sum a_i^2)/256>1/2. For all 4 three-support vertices, check h>a_i by squared integer comparison. For all 6 two-support vertices, check h/sqrt(2)>1/2 by squared integer comparison. All comparisons are exact; grid is not used to prove the continuous theorem. Source verify_weighted.js and weighted_results.json adjacent. No external data, no novelty claim, no native execution or independent review yet.
