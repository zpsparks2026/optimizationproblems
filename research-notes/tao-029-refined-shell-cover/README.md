# Refined exact mesh cover for four-point Gram pricing in dimension five

Zach Sparks — falsIF.ai. 2026-12-14. GPT-6.2 assisted derivation and implementation. Standalone exact arithmetic is supplied here; native falsIF.ai independently admitted verification and external review remain pending. This is a scoped mathematical methods result, **not** an improvement of the unrestricted kissing number, not a catalogue submission, and not a claim of novelty. In particular, it proves neither that a 43-point code is impossible nor that the present dual search succeeds. It complements the earlier [graded occupancy inequalities](https://github.com/zpsparks2026/optimizationproblems/blob/ee69c06200926b8c08dd977865af58ddf22bf775/research-notes/tao-029-graded-cap/README.md). Tomar's [reported unrestricted upper bound of 43](https://www.mefyi.com/papers/kissing-numbers-five-seven/) is a different result.

## The precise domain and result

Let M be the Gram matrix of four unit vectors a,b,c,y in R^5, with all distinct-pair inner products at most 1/2. Let G be its three-anchor principal submatrix. Assume its off-diagonal entries (ab,ac,bc) differ by at most e=1/11000 from C=(-7/8,-1/4,1/8). Write x=(-ay,by,-cy). Define h=(5/12,427/1000,217/500,9/20,1/2). Shell j=0,1,2 is min(x) in [h_j,h_(j+1)); shell 3 is min(x)>=h_3. By the pairwise constraint x_2<=1/2.

The following rational upper bounds hold for x_1 and x_3, independently of the shell's strict upper boundary.

| j | U_1 | U_3 | Direction for U_1 | Direction for U_3 |
|---|---:|---:|---|---|
| 0 | 351/500 | 777/1000 | (22,-11,10) | (9,0,13) |
| 1 | 349/500 | 769/1000 | (26,-13,12) | (17,0,24) |
| 2 | 347/500 | 191/250 | (25,-12,12) | (15,0,21) |
| 3 | 687/1000 | 753/1000 | (29,-14,14) | (14,0,19) |

Split each of the first three shells into three possibly overlapping subregions, indexed by k=1,2,3, by requiring x_k<h_(j+1). The final shell has one subregion. For every integer m>=1 and every admissible M in a subregion, there is a strictly positive definite unit-diagonal M' in the same subregion, with anchor entries on the mesh centered at C with step e/m and tail entries on the mesh with step 1/(200m). It satisfies M' > I/(80m), all pairwise inner products <=1/2, and coordinate errors at most 3/(22000m) on the three anchor entries and E_i/m on the three tail entries, where the E_i below are explicit rationals. Uniformly, E_i<=1201/6000 (<0.201). This improves the direct common-reference uniform tail error 3/5 to 1201/6000.

## Proof: directional support inequalities

Set S=diag(-1,1,-1), so x is the vector of inner products of y with (-a,b,-c). For any w=(A,B,C') in R^3, Cauchy–Schwarz gives (w·x)^2 <= w^T S G S w. The right side is at most

V(w)= A^2+B^2+C'^2 + (7/4)AB -(1/2)AC' -(1/4)BC' + 2e(|AB|+|AC'|+|BC'|).

For each displayed direction, A,C'>=0 and B<=0. If x_1>=U_1, w·x>=A U_1+B/2+C'h_j. If x_3>=U_3, w·x>=A h_j+B/2+C'U_3. The eight lower bounds L are positive and L^2-V(w)>0; exact gaps in table order are 3889/562500, 3618211/11000000, 449239/687500, 82299/440000, 88251/2750000, 345519/2750000, 9245019/11000000, 6600939/11000000. Thus both caps are proved, in fact strictly.

## Proof: ten subregion-specific references

For subregion (j,k), start with upper vector u=(U_1,1/2,U_3). For j<3 set u_k=h_(j+1). Put r=(h_j+h_(j+1))/2. Let theta=9/10 if k=2 or j=3, and 1 otherwise. Define a reference signed tail z_i=r+theta*((h_j+u_i)/2-r), and reference anchor C. For j=3 there is no k and no replacement in u.

The four leading principal minors of the reference Gram minus I/50 have positive first three values 49/50, 7791/40000, 338009/2000000. The last minors, in lexicographic subregion order and final shell last, are listed in `observed.json` and are independently reproduced by `verify.js`. Each is strictly positive. Sylvester's criterion therefore proves reference Gram > I/50. The reference is strictly inside the anchor box; each signed tail exceeds h_j by more than 1/400, the second tail is below 1/2 by more than 1/400, and for j<3 the selected coordinate is below h_(j+1) by more than 1/400. These are exact comparisons in the verifier.

Contract M toward this reference by fraction 1/m. The intermediate Gram is > I/(50m); it has anchor-box margin e/m and tail margins >1/(400m) at all required lower, selected upper and pairwise contact constraints. Round anchor entries to their nearest centered mesh point, and signed tail entries to the nearest multiple of 1/(200m), preserving symmetry and diagonal. The perturbation in each row has absolute sum at most 3/(400m), hence its operator norm is at most 3/(400m). The rounded Gram is > (1/50-3/400)I/m = I/(80m), and all the required bounds and the strict subregion membership persist. It is physically realizable by four distinct vectors in R^4, hence R^5. The directional caps apply to this rounded physical Gram as well.

The anchor error is at most 3e/(2m). Since x_i is between h_j and u_i, its tail error is at most E_i/m, with E_i=max(z_i-h_j,u_i-z_i)+1/400. Direct rational evaluation yields the claimed maximum 1201/6000. This proves the cover even for singular or boundary original Gram matrices; no limiting generic-position assumption is needed.

For a polynomial p in the six off-diagonal variables, with coefficients c_alpha, the telescoping identity for powers on [-1,1] gives a continuous upper bound from a certified maximum over the corresponding physical mesh plus

(1/m) sum_alpha |c_alpha| * ((3/22000)*(sum anchor exponents) + sum_i E_i*(tail exponent i)).

The physical mesh maximum, or a separately certified upper bound for it, is essential. Sampling alone is not proof.

## Discrete type preservation and practical reduction

For the eight edge thresholds -4312/5000,-87/100,-9/10,-19/20,-97/100,-99/100,-199/200,-1, the single edge ab crosses precisely the first two, and no other edge crosses any of them. The whole shell has constant weak/strong edge graph and all seven nested mate-type categories. The anchor identification in the earlier graded occupancy construction is unique: a triple containing y has two edges of absolute value >=5/12, but the case-I anchor has just one; the three distinct anchor intervals fix its ordering. Hence the signed B-shell membership and corresponding graded threshold indicators are preserved. Other discontinuous rows require their own verified bounds; this result does not assert arbitrary categorical preservation or coverage of the remaining Gram domain.

At m=1, the full 27-anchor mesh contains 1,023,778 physical nodes, including three rank-three nodes, across the four shells (206885, 93625, 242754, 480514). The cap-restricted candidate rectangles reproduce those exact counts, using the Schur complement inequality with the exact rational inverse of the positive definite anchor. For the cumulative first shell, candidate tails per anchor drop from 232713 to 69768. These counts are four-point Gram matrices, not complete kissing configurations. The physical node count cannot itself establish a global bound.

## Reproduction

Run `node verify.js` (no dependencies). It evaluates the exact rational support gaps, spectral reference minors, threshold margins, sample physical input/rounding cases and all 27 anchor counts. Compare the emitted JSON to `observed.json`. The mathematical arguments above, rather than finite test coverage, establish the universal stated scope. The optional prior private optimizer and its third-party inputs are not redistributed here. No independent external or native verification is claimed.
