# Fixed-scale Hankel obstruction by exterior analytic continuation

Zach Sparks (falsIF.ai), with GPT-6.2, 2026-12-15. Scoped analytical result, pending independent review and claim-specific native validation, not a universal commutator lower bound, new catalogue entry, kernel certificate, or Governor release. Inherits Tao's companion template (arXiv:1805.11131), André Röhrig's cycle matching (PR803), and the author's fixed-block-series (91ae66fa9ad1ad3551462ceaec6d293bd9e1041f), division-free two-sided-hankel (69c2da374bf027abfbada993bebd0c419556fedf), and analytic-tail-dual (7adda8d41162326b31f1a4bdde9eb16d4fea1f39) notes. Standard Laurent projection, weak compactness and algebraic-function facts are not novelty claims. No third-party data redistributed.

## 1. Claim and scope

Use exactly the unpadded, normalized three-vertex matched intertwiner F_n and the division-free companion D_n,X_n of those notes. The analytic-tail note supplies the coefficient bound sum_p 30^(-p)||F_(n,p)|| <= 3 in the original variable z, where tau=1/n. Write t=q_n z. For arbitrary finite correction coefficients H_(n,r), H_(n,0)=H_(n,1)=0, assume the scales q_n belong to a fixed compact subinterval of (30,infinity). No degree bound, leading inverse, separate Hankel matching, or a priori analytic H norm is assumed. Write eta_n=||[D_n,X_n]-I|| and P_n=||D_n||||X_n||.

Claim: if eta_n/n -> 0 along n -> infinity, then P_n/n -> infinity. In particular the fixed-scale q=200 division-free construction cannot establish the exact O(log(1/epsilon)) endpoint by corrections with P_n=O(n). This statement concerns this specific F_n and transfer, not arbitrary commutators, other matching geometries, or all possible routes to the endpoint. It gives no effective divergence rate.

## 2. Compactness gives an exact static combined equation

Suppose otherwise, and extract a subsequence with P_n/n bounded and q_n -> q > 30. The transfer has ||X_n||>=q_n from a nonlast shift column, and D_(n,n-r)=n H_(n,r) for 2<=r<=n-1: the other terms vanish in those last-row entries. Thus sup_(n,r)||H_(n,r)||<infinity. Pad H_(n,r)=0 for r>=n. The space E=ell^2(Z) is separable. Bounded operator balls are weak-operator sequentially compact here (diagonal extraction over countably many basis entries, extend by the common bound), so pass to a single subsequence giving H_(n,r) -> H_r weak-operator for every fixed r, with a common bound K. Set h(z)=sum_(r>=2) q^(-r)H_r z^(-r), norm-analytic for |z|>1/q, with no assumption of boundedness up to that circle.

The finite-n normalized coefficients converge entrywise at each fixed degree to the static (tau=0) coefficients by triangular uniqueness and the invertible source map I+(parent)/2. In each individual row or column their support lies in a fixed finite set: G^v is supported in its v-blocks, (G^w)^(-1) in its w-blocks, and F=G^v (G^w)^(-1). These support statements hold in the truncated ring, in the static analytic germ, and after analytic continuation entry by entry. Thus multiplication against a weak-operator convergent H_(n,r) passes to the limit for each fixed matrix entry and finite degree. The common coefficient bound controls the infinite tails absolutely: for fixed l the sum over r of ||F_(n,l+r)|| q_n^(-r) K is bounded by a convergent geometric series uniformly in n because inf q_n>30. The limit F is norm analytic for |z|<1/30, with the same radius bound (finite coefficient sums and lower semicontinuity suffice).

Let v,w be the fixed linear pencil coefficients (the degree-two source s_y=-2 sigma_y is independent of n), A the common cube-root diagonal. On the nonempty annulus 1/q<|z|<1/30 define C=-P_>(Fh), B=-P_>(hF), with P_> the strictly positive Laurent projection. The exact finite transfer has last-column residual -n q_n^2 t^(-2)E_eff(t). After t=q_n z, each fixed coefficient of degree k>=2 of E_eff(q_n z) has operator norm at most (eta_n/n) q_n^(k-2), hence tends to zero. Degrees zero and one vanish identically. Taking limits entrywise (the differential term has factor 1/n) gives

    [A,F]+z(vF-Fw)+z^2 F+z(CF-FB)=0.                 (1)

This is the actual combined residual, not the stronger separate Hankel requirement. Let L=P_<=0(Fh) and R=P_<=0(hF). On the annulus, ordered multiplication gives CF-FB=LF-FR by cancellation of the identical FhF term. The negative and constant Laurent parts L,R are norm analytic outside the inner circle |z|=1/q and bounded at infinity: choose any intermediate circle and use the Laurent coefficient Cauchy estimate, including the constant coefficient. Therefore

    z^2 F = -[A,F]-z(vF-Fw)-z(LF-FR).                (2)

Only the entries of F in finitely many relevant rows and columns are needed to continue any entry of (2) to infinity; no global norm continuation of F or operator inverse beyond the small disk is assumed.

## 3. Algebraicity and a regular descendant subtree

Write a,b,c for the three distinct cube roots, with center label a, leaves b,c, and source s. The static characteristic polynomial is x^3-1-(3a/2)s(x+a). If lambda is the eigenvalue germ with lambda(0)=a, then

    T=(3a/2)s=(lambda^3-1)/(lambda+a)
      =lambda^2-a lambda+a^2-2/(lambda+a).

The remaining two roots are precisely the roots of x^2+lambda x+(lambda^2-T). For the child y (a leaf of its parent block, and a center in the opposite partition) the static matching equation is lambda_y=lambda_parent,leaf - sigma_y z^2, with sigma_y=+1 for color zero and -1 for color one, and sigma_y=-sigma_parent.

All local eigenvalue and source germs are algebraic. To justify this rather than assume global continuation, take any finite set of centers and close under ancestors. The map h -> floor(h/2) reaches h=0; the h=0 ancestor map cycles within six vertices. Thus this closure is finite. Introduce three eigenvalue variables and a source variable per included center, impose the three characteristic equations and one matching equation per center. At z=0,s=0 each characteristic root is simple. Implicit differentiation of the characteristic equation gives center derivative 1 and each leaf derivative -1/2 with respect to s. After eliminating eigenvalue variations the source Jacobian for the matching equations is I+parent/2, up to invertible diagonal signs; it is invertible on this finite closure by the sup-norm Neumann bound. The full polynomial Jacobian is therefore nonsingular at the specified point. The algebraic implicit-function theorem yields algebraic analytic germs (equivalently the unique nonsingular one-dimensional local component projects nonconstantly to the z-line, hence its function field is algebraic over C(z)). The normalized eigenvector entries are rational expressions in these germs and z; their inverse entries are rational as well since G(0)=I. This establishes algebraicity of the finitely many F entries used below. One can choose a common path from the annulus to a sector at infinity avoiding the finite branch and pole set of these finitely many algebraic germs. On this branch each scalar function has a convergent Puiseux expansion at infinity. L,R are single-valued and holomorphic on the exterior region; the identity theorem continues (2) entrywise along that same path. We do not infer any uniformity in the vertex index from algebraicity.

Call a center regular on that branch if lambda(z)/z^2 -> -sigma m for a positive integer m. The following elementary facts ensure a finite region of regular centers.

* If lambda diverges at infinity, the quadratic above has one root -lambda+O(1), and one root tending to -a. Indeed its normalized leading quadratic has roots -1 and 0, and its constant term is a lambda+O(1); the product then forces the small root to tend to -a. Choosing the small leaf as child gives regular m=1.
* If lambda is bounded and its limit is not -a, then T is bounded and both leaves are bounded; either child is regular with m=1.
* If lambda tends to -a, then T diverges because the numerator tends to -2. The two leaves diverge with opposite leading terms since their sum is bounded. At least one of their child centers diverges after subtraction of sigma_child z^2 (both cannot cancel the same nonzero quadratic leading term). Choose that child, and then its small leaf as in the first case. Hence from any center a regular descendant can be reached within two edges.
* From a regular center, the large and small leaves yield regular children with m+1 and 1 respectively, because sigma flips. Thus all descendants of a regular center are regular, for the chosen common branch wherever those descendants are included.

For a concrete finite choice, begin at any h>0 and include its descendants through depth seven and their ancestor closure. Continue all those finitely many blocks simultaneously. The preceding selection gives a regular center at depth <=2. Select a color-zero center i below it with regular parent (one or two more edges). Let ell be the large leaf of i (a color-one center); take either of ell's leaves as j. The v-blocks and w-blocks needed in the row i and column j calculations below have centers in this finite region, including the regular parent of i and both children of ell. This avoids a global infinite-system continuation or a compactness claim at infinity.

## 4. Growth contradiction for the actual combined equation

For a regular block set lambda/z^2 -> u=-sigma m !=0, and put S=diag(z,1,1) with center first. Its matrix P has off-diagonal forward entries z (center to leaf), return entries (a-b)s/(2z), (a-c)s/(2z). Consequently

    z^(-2) S^(-1) P S -> Q = [[0,k_b,k_c],[1,0,0],[1,0,0]],
    k_b=(a-b)u^2/(3a), k_c=(a-c)u^2/(3a), k_b+k_c=u^2.

The distinct eigenvalues of Q are u,-u,0. Let G be the normalized eigenvector matrix with each column normalized at its own labeled coordinate (diagonal equal to one). The center eigenvector is [1,z/(lambda-b),z/(lambda-c)]^T. A leaf eigenvector for label b with eigenvalue mu is [(mu-b)/z,1,(mu-b)/(mu-c)]^T, and similarly for c. Thus S^(-1) G S tends to an invertible matrix: its center column is [1,1/u,1/u]^T, its large leaf column [-u,1,1]^T, and its small leaf column has zero center entry and normalized leaf entries determined by -a and the distinct labels (denominators -a-b=c and -a-c=b are nonzero). These are nonzero eigenvectors for distinct eigenvalues, so invertibility holds. Both G and G^(-1) are O(|z|) entrywise. The limiting center row of (S^(-1) G S)^(-1) is

    (1/2, k_b/(2u), k_c/(2u)),

as can be checked by left eigenvector orthogonality and normalization. In particular both center-to-leaf entries of G^(-1) have nonzero linear leading coefficients. The center-to-large-leaf entry of G also has nonzero linear leading coefficient -u, and its center-to-small-leaf entry is O(1/z).

Now F=G^v(G^w)^(-1). In its (i,j) entry above the only intermediate vertex that contributes a quadratic leading term is ell: it is the large leaf of v-center i and the w-center of the block containing j. In fact the v-block of i and the w-block of j intersect exactly at ell (the leaves of ell are at the next level, h>0). Therefore

    F_ij/z^2 -> -u_i k_j/(2u_ell) != 0,              (3)

with k_j from ell's block. Every F entry in row i and column j is O(|z|^2), since all the contributing blocks are regular. The same bound holds for the finitely many F_kj with v_ik nonzero and F_ik with w_kj nonzero: v uses i's v-block and w uses j's w-block, and the relevant blocks are in the same finite region. In (2) the (i,j) entry of [A,F] is O(|z|^2), the linear-pencil terms times z are O(|z|^3), and LF-FR times z is O(|z|^3). For the latter, row i and column j of F have finite support and L,R are bounded at infinity. But (3) makes the left side z^2 F_ij have a nonzero order-four leading coefficient. Divide by z^4 and take the limit in the sector: contradiction. This proves the scoped claim, by the compactness reduction, subject to the inherited exact finite transfer and uniform coefficient bound. No separate cancellation of C and B or invertibility of a leading coefficient is invoked.

## 5. Reproduction, adversarial controls and remaining obligations

Run node check.js. It verifies, over F_1009 with a primitive cube root, 4320 leading eigenvector entries, 480 normalized inverse rows, 960 nonzero leading entries, 2000 signed child transitions, 5632 ordered Laurent identity entries, and 124749 C030 weighted row inequalities. The wrong inverse row and wrong Laurent sign controls fail in all 480 and 128 respective cases. These finite checks are auxiliary; the Laurent analytic continuation, compactness, and Puiseux argument are conventional mathematical reasoning, not established by a finite field. The claim requires external audit of that argument and native claim-specific admission/replay; no such independent or kernel verification is claimed.

C030 was reread: the nonlinear system existence, weighted contraction, exact row equations and actual norm transfer remain internally consistent. The historical exponent-two bound is already catalogue-listed 2* (PR681 merged 2026-12-11); no duplicate catalogue submission. PR803 is open as checked 2026-12-15 and claims exponent one while leaving the exact logarithmic endpoint open. Targeted Feng same-scope PR search returned no results (not exhaustive). No new amendment A-eligible universal bound or NSF record. The new obstruction excludes the remaining bounded-scale linear-cost correction route in this particular division-free ansatz. It does not quantify the divergence, rule out scales outside its stated compact interval, nor establish a universal lower bound. Reorient to a genuinely different geometry or companion transfer rather than searching larger Hankel degrees at fixed q. Preserve C048 and strict C039/C047 native certification priorities; no new native receipt, Governor release, expenditure or schedule change.
