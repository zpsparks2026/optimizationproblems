# Full-credit hybrid: exact transfer and public-source replay bridge

December 14, 2026 — Zach Sparks, falsIF.ai; GPT-6.2 mathematical assembly and computational checking. Credit Kevin Li (Felpix-Studios/sphere-packing) for inherited typed/scalar certificates, Alexey Kravatskiy for inherited ridge geometry, and Cohn, de Laat and Salmon for the established three-point bounds. **Conditional research note; not a catalogue submission, certified density bound, or record.** The continuous witness verification and computational execution obligations identified below are not waived.

## 1. Exact scope

Scale the balls to radius one. The D4 lattice consists of integer vectors with even coordinate sum; its covolume is 2 and minimum squared norm is 2. Scaling by sqrt(2) makes minimum separation 2 and covolume 8, giving the lower density pi^2/16. The present target is an upper bound on *all* packings, not only lattice packings. Tao #36 uses limsup of the supremum over ball centers of the volume fraction in a growing ball.

For an arbitrary saturated 2-separated packing, write P for a Voronoi cell with its site at zero. Its crop at squared radius 3/2 has volume 9*pi^2/8-U, where U is the union of removed caps. Relevant sites have radial distance in [2,sqrt(6)]. If three distinct caps share x in the crop, the center and three neighboring sites all lie at distance at most |x| from x. The sum of their six squared mutual distances is at least 24 and, by the centroid identity, at most 16|x|^2<=24. Thus a triple intersection lies on the crop sphere, a null set; higher intersections also are null. For every subset of neighbors, U=sum S_i-sum Pi_ij, where S is cap volume and Pi pair-overlap volume. No finite packing example is being used as an upper bound.

## 2. Typed credit and scalar coupling

Use the exact typed Gram decomposition and one-body inequalities in the pinned base proof ([typed PSD](../../proof-typed-psd.md), [one-body](../../proof-onebody.md), [continuous typed signs](../../proof-typed-soundness.md)). Write A=sum D_i+sum H_ij+sum R_ijk>=0 for the Gram sum, and g_i=lambda_i(S_i-S(h_i)). With Wactual_i=S_i-g_i+D_i and Pactual_ij=H_ij+(g_i+g_j)/(M-1), let alpha_i=W_i-Wactual_i, sigma_ij=Pi_ij-beta_ij-Pactual_ij, and rho_ijk=kappa_ijk-R_ijk. Under the indicated continuous bounds all are nonnegative and

    (sum W_i - sum beta_ij + sum kappa_ijk) - U
      = A + sum alpha_i + sum sigma_ij + sum rho_ijk.

Each g_i appears M-1 times in the pair sum, so its cancellation is exact, including signed lambda. The thirty retained family relaxations subtract m/(2 binom(M,2)) from beta and add m/(4 binom(M,3)) to kappa, increasing the objective by exactly 3m/4. Their active radial types and count scopes are fixed by SOURCE_PINS.json, not assumed outside those scopes.

For the special compact profile M=25, a=22, w=3 use the original binding W, beta, kappa and the three pair and four triple uniform positive floors. Subtract all seven floors with their exact binomial multiplicities; residual sigma' and rho' are nonnegative. For every ordinary triple of near neighbors the joint continuous certificate gives rho' + (sigma'_12+sigma'_13+sigma'_23)/20 >= g, g=72014820551303/10^21. There are binom(22,3)=1540 triples. Each of the binom(22,2)=231 near pairs occurs in exactly 20 triples, hence its residual is charged exactly once. Deducting 1540g gives

    P_22 = 7118012558980367428781950315838599/2199023255552000000000000000000000.

The verified uniform and angular bounds, ordinary000 sign-tree witness and its [continuous soundness proof](CHORD_SOUNDNESS.md) are needed for this statement. No graph census, special extension, marked triple or negative relaxed binding credit is used. Deleting outer caps and then using subadditivity is legitimate because the bound for a compact subset is a bound on that subset's cap union itself.

For each scalar kernel with theta in (0,1], the augmented PSD argument and K_ij<=theta Pi_ij imply theta sum Pi_ij>=-sum g_i-t/2. This holds for any finite subset in that certificate's radial domain, with g_i now the scalar diagonal quantity. For a subset C of the full neighbors,

    U-(1-theta)U_C
     = theta sum_C S_i + sum_out S_i
       - theta sum_pairs_in_C Pi_ij - sum_other_pairs Pi_ij
     <= t/2 + theta sum_C S_i + sum_out S_i + sum_i g_i.

This uses Pi>=0; it neither assumes K>=0 nor counts a pair twice. It is the coupled bound for the blend certificate. Standalone theta=1 and the divided bound U<=sum S_i+(sum g_i+t/2)/theta follow as well. See [scalar PSD](../../proof-scalar-psd.md), [pair signs](../../proof-scalar-pair.md) and [tight diagonal bounds](../../proof-scalar-tight.md).

## 3. Exhaustive count classes

Partition distances into near [2,2.0161], wide (2.0161,2.2403], middle (2.2403,2.30], outer (2.30,sqrt(6)], with counts a,w,b,c. Put n=a+w+b and M=n+c. The following cases are disjoint as used in the final finite assembly (taking a minimum of multiple valid inequalities within a case is allowed).

* M<=23: cap sum <=3197/1000. M=24: the far scalar bound with at most 24 near coefficients.
* M>=29: the replacement in [large-family-cut](../large-family-cut/README.md) uses the arbitrary-cardinality inner scalar bound to exclude n>=55, then monotone far/coupled/divided-blend bounds to reduce c to max(0,29-n). Replacing a,w by a+w,0 increases the bound. The maximum of the resulting 1540 rational pairs is 2788504476178914377/858993459200000000, below the final L. The original OS29 pair sign is not required for this branch.
* For M=25..28 and n>=27, the only possibilities are (n,c)=(27,0),(27,1),(28,0). The inner scalar certificate applies to the whole inner set, and at most one additional outer cap is added.
* For n=26, c<=2. The compact near/wide subset is bounded by the tight low scalar diagonal expression P=t_low/2+a*m0+w*m1. Use the minimum of P+b*0.0217+c*Sbar, the coupled blend expression with middle coefficient -0.0043, and the far scalar expression with separate wide coefficient. If a>=7 and b<=1, the typed family with 26 sites and type-1 radius up to 2.30 bounds the entire inner subset, assigning all w+b to type 1; add outer caps. If b=0, the coupled blend may also use this typed inner upper bound. For b=1 the code uses deletion only for the typed alternative. Thus the tighter 2.2403 domain is not incorrectly assigned to a middle site.
* For n<=25 and a+w>=25, n=25 and b=0. Use the low scalar bound when a<=14, the corresponding compact typed family when a>=15 and a!=22, and P_22 above at a=22. For each c<=3 use deletion P+c*Sbar, and for c>=2 also the coupled blend. The multiplier of P is 1-theta>0, so replacing P by an upper bound preserves direction.
* The remaining strip has a+w<=24 and n<=25. Since the far coefficients are ordered f_near>=f_wide>=f_middle>=f_outer, the maximum at given M is bounded by filling 24 slots at f_near, the next at f_middle, and any others at f_outer. This is an upper estimate even when the relaxed count profile is not realizable.

The exact source-derived finite assembly evaluates all 15,485 count tuples in the nontrivial strip, reconciles 17 bounding classes, and obtains

    L = 278863530999534667/85899345920000000.

The largest class is 26 inner and no outer, with relaxed profile (a,w,b,c)=(6,20,0,0). These are arithmetic profile checks of universal inequalities, not enumerations of geometric realizations. This proves U<=L conditional on the retained continuous and PSD witnesses, elementary cap/diagonal bounds and the large-family replacement. It does not assume a bound on total neighbor count in the large case.

## 4. Exterior and upper-density transfer

The ordinary nearest-pivot flag decomposition and volume coning are in [ridge transition](../../proof-transition.md), [extended share](../../proof-extended-share.md) and [layered exterior](../../proof-layer.md). The [turning simplex](../turning-simplex/README.md) supplies the continuous turning-angle envelope, and the [fifth-degree exterior polynomial](../exterior-polynomial/README.md) supplies the rational lower floor for the *cell-volume-weighted* exterior fraction q at seven retained share thresholds plus the base. A nonnegative incremental layer sum gives q; the share estimates are not added as if disjoint. We require the exterior fraction lower bound in each cell, not in every individual flag. Boundary pivots and zero-volume flags are permitted by the geometric proof.

Thus crop(P)>=9*pi^2/8-L and crop(P)<=(1-q)Vol(P). With L>0 and 0<q<1, the density ratio for each site is at most

    B = (pi^2/2)(1-q)/(9*pi^2/8-L).

As a function of t=pi^2 this ratio has derivative -(1-q)L/[2(9t/8-L)^2]<0 on the positive-denominator domain. Substitute the rational lower bound on pi, 314159265358979323846/10^20, verified by alternating Machin sums. The resulting exact rational bound is approximately 0.6278199603077924 and strictly below 0.627819960308. The external Hashimoto decimal 0.6278220686657682 (December 13, DOI 10.5281/zenodo.25161938, reported by Leaps in Bounds) exceeds the conditional rational endpoint by about 0.000002108357975810405; the external primary proof was not independently inspected.

For completeness, any 2-separated center set can be extended by processing an enumeration of rational points and adjoining a point precisely when its distance to every current center is at least 2. Local finiteness follows from separation. If the final set left a point at distance greater than 2, a sufficiently close rational point would have been admissible when processed, a contradiction. Every Voronoi cell of the extended set lies in its site's closed radius-2 ball. Its cells are convex finite polytopes: center constraints at distance at most 5 suffice, since a point on any ray at distance between 2 and 2.5 is beaten by a site within distance 2 of that point, which lies within 4.5 of the central site; the same halfspace excludes all farther points along the ray. The cells have disjoint interiors and contain their respective unit balls.

For any p and R>0, count all centers whose unit balls meet B(p,R). Their centers lie in B(p,R+1), and all their Voronoi cells in B(p,R+3). If N is their number and v=pi^2/2 then Nv<=B sum Vol(P_i)<=B Vol(B(p,R+3)). The covered volume in B(p,R) is at most Nv. Divide by Vol(B(p,R)), take the supremum over p, and then limsup R to infinity; the uniform multiplicative factor (1+3/R)^4 tends to one. The original packing is contained in the extension. This transfers the same conditional upper B to the precise unrestricted catalogue density. No periodicity, lattice restriction or finite packing bound is involved.

## 5. Actual computational progress and remaining limits

The original upstream revision is c575eb63575aa1634cbf98afc3a47627136a9fce. In this iteration the six original files listed in reconstruct_geometry.cjs and the in-house chord verifier (blob 13667a138cb2acdd3224dcb53dcb00dfb3bf6723) were fetched and their Git blob SHA-1s independently recomputed over raw ASCII contents. The public projection code was applied and the original exact verifier function was actually run on the projected inputs. It closed all 23,063 nodes (9,351 passes, 167 exclusions, 586 multiplier passes, 269 refinements, 1,159 chord closures; depth 45; zero failure or unresolved). The exact JSON output was reproduced byte for byte at blob 34ed5afc9523403de1ccbcc01b18da3d11f948a3, which is the required input pin in reconstruct_direct.cjs. No upstream data are redistributed. This establishes the previously unexecuted projection-to-ordinary-output interface at function level.

Next, using the original source pins, all thirty typed objective rows were freshly derived (three groups of ten); four scalar files and the original binding certificate and uniform claims were fetched; the regenerated ordinary-result blob was used in the direct-bound function. With the previously executed and pinned large-family and exterior replacement results, the final exact assembly actually passed 32,315 checks over all 15,485 profiles and returned the same L and strict rational endpoint. This is a fresh source-to-finite-assembly execution, not merely an archive of previous row maxima. It is not an independently implemented sign solver or an actual clean-checkout subprocess collector run. The exact component executions of 192 retained typed signs, scalar signs, seven positive uniform floors and 33 positive angular bands remain the earlier scoped evidence, not freshly replayed here.

The original public host collector remains the intended reproducibility route, with 37 retained common reports and three replacement proofs. It still requires actual complete host outputs and reconciliation; neither this note nor the earlier component receipts establish that subprocess run. No independent full-theorem human review or native falsIF.ai full admission/execution, full Lean proof or Governor release has been obtained. The Tao contribution policy also requires human review and verification of AI-assisted information and references before submission. This is **conditional** until the complete witness/reproducibility and human-contributor obligations are resolved. No catalogue record, grant-record count or independent verification is claimed.
