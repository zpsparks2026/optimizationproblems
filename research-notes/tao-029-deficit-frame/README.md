# Squared-deficit five-frame exclusion (scoped)
Zach Sparks — falsIF.ai, with GPT-6.2 mathematical derivation and exact integer regression checks. 2026-12-15. No independent external verification or native execution yet. No unrestricted record or priority claim.

## Theorem
Let C be a finite set of unit vectors in R^5 with x·y <= 1/2 for distinct points. Suppose ten distinct anchors of C can be removed so that the residual R satisfies |u_i·x| <= h_i for i=1,...,5, all x in R, where h_i>0 and u_i are real vectors. Define the linear map T by (Tx)_i=(u_i·x)/h_i. If T^T T >= L I for some L > 10-4 sqrt(3), then |C| <= 42. In particular, for five exact antipodal pairs ±u_i of unit vectors, the smallest eigenvalue of their five-line Gram matrix G must be <= (5-2 sqrt(3))/2 in any 43-point code. This is a necessary condition for the five-pair case, NOT an unrestricted bound.

## Complete argument
The trace or maximum coordinate bound is not needed. If R is nonempty, for x in R we have sum_i |(Tx)_i|^2 >= L and each coordinate magnitude is in [0,1], so L<=5. Assign the residual points to 32 sign cells, assigning a zero coordinate to the positive sign. For x,y in the same cell, write a_i=|(Tx)_i|, b_i=|(Ty)_i|. Then
||T(x-y)||^2 = sum_i (a_i-b_i)^2 <= sum_i (1-a_i)^2 + sum_i (1-b_i)^2
because the deficits 1-a_i,1-b_i are nonnegative.

Put d_i=1-a_i^2. Then 0<=d_i<=1, sum d_i<=D=5-L and (1-a_i)^2=g(d_i), where g(d)=(1-sqrt(1-d))^2. This function is increasing and convex on [0,1]: on [0,1) its first derivative is -1+1/sqrt(1-d) and its second derivative is 1/[2(1-d)^(3/2)], with continuous endpoint extension. The maximum of sum g(d_i) on the capped simplex with budget D occurs at a vertex, by convexity. Equivalently, two fractional coordinates can be shifted at fixed total to an endpoint without decreasing the sum; monotonicity allows using the full budget. Thus the maximum is floor(D)+g(D-floor(D)). This argument applies separately to b.

For 3<L<4 the bound is 1+(1-sqrt(L-3))^2, yielding
||x-y||^2 <= 2[1+(1-sqrt(L-3))^2]/L.
It is strictly below 1 exactly when L-2<4 sqrt(L-3); squaring the positive sides yields L^2-20L+52<0, true when L>10-4 sqrt(3) in this interval. For L>=4 we may use L'=4 and D'=1, yielding <=1/2. If R is empty the conclusion is automatic. Hence no two distinct residual points occupy the same sign cell (their squared distance must be >=1). There are at most 32 residual points and ten anchors.

For exact antipodal unit pairs the caps are h_i=1/2 and T^T T=4 sum_i u_i u_i^T, which has the same spectrum as 4G (square matrix of columns u_i, including singular cases). This proves the stated five-pair corollary. An exact rational sufficient criterion is lambda_min(G)>=77/100: L=77/25, D=48/25, sqrt(2/25)>7/25, so the per-point squared-deficit bound is strictly below 949/625 and squared distance below 1898/1925<1.

Further necessary energy condition for a 43-point code with five pairs: put a=1-lambda_min(G). Since trace G=5, the remaining four eigenvalue deviations from 1 sum to a; Cauchy-Schwarz gives tr((G-I)^2)>=5a^2/4. Therefore sum_{i<j} G_ij^2 >= 5(2sqrt(3)-3)^2/32 > 529/16000. This is a valid cut for the five-exact-pair branch; no extension to 0--4 pairs is asserted.

## Comparison and sharpness
The previous elementary five-frame argument (https://github.com/zpsparks2026/optimizationproblems/blob/5db5463dd11977dc8572ae59d9892c8f290cef66/research-notes/tao-029-scoped-exclusion/FIVE_FRAME_ORTHANT_ADDENDUM.md) uses sum w_i h_i^2 < 3 lambda/2 for weighted frame lower bound lambda. With equal normalized caps this requires L>10/3, whereas the new sufficient criterion is L>10-4sqrt(3). For example the realizable anchor Gram G=(4I+J)/5 has diagonal 1, off-diagonal 1/5, eigenvalues 4/5 four times and 9/5 once. Its ten antipodal anchors satisfy the kissing inequalities and the new condition. The previous elementary criterion cannot prove this example even with positive weights: averaging the weighted frame over the four-dimensional low eigenspace gives lambda<= (4/25)sum w_i, so 3lambda/2 <= (6/25)sum w_i < (1/4)sum w_i. This is comparison with the elementary criterion only, not with every prior spherical-shell or SDP theorem.

The abstract cube estimate for 3<=L<=4 is sharp using disjoint deficit supports: a=(0,sqrt(L-3),1,1,1), b=(1,1,0,sqrt(L-3),1). This is NOT a physical kissing configuration or counterexample at the spectral threshold. The proof does not imply every 43-point code contains a qualifying frame.

External comparator: Nyam-Osor, 20 Nov 2026, https://aixiv.online/abs/2611.02115 (Zenodo 10.5281/zenodo.24383942), reports exclusion of six exact pairs, expressly not five. Tomar, first posted 27 Oct 2026, https://www.mefyi.com/papers/kissing-numbers-five-seven/ reports unrestricted <=43; catalogue https://teorth.github.io/optimizationproblems/constants/29a.html still <=44 as read 15 Dec. No claim that this scoped result improves either unrestricted bound. No third-party data redistributed. A separate older spherical-shell method may also handle specific frames; no novelty claim without exhaustive comparison.

## Replay
Run node verify.js and compare JSON to OBSERVED.json. Integer checks include sorted denominator-20 coordinate magnitudes, a sharp abstract example, a below-threshold negative control, exact rational strictness and equicorrelation Gram principal minors. The grid is a regression check, not the universal proof; the continuous argument above supplies that proof. Native independent admission and execution remain outstanding.
