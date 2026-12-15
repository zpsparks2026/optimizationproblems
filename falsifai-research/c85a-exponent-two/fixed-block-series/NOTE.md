# Fixed three-vertex blocks match every truncated diagonal jet — but the ordinary companion transfer fails

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, 15 December 2026. Scoped research note under publication-first amendment C; not a new universal commutator bound, independent verification, kernel certificate or catalogue record. Credits: Terence Tao's block template and André Röhrig's [cycle matching](https://github.com/teorth/optimizationproblems/pull/803); our [rooted-walk majorant](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md), [two-arm transfer](https://github.com/zpsparks2026/optimizationproblems/blob/fe16d2a4a727b3292d453e6cc7d2254fdcd3870e/falsifai-research/c85a-exponent-two/circular-two-arm/NOTE.md), and [edge-gap range note](https://github.com/zpsparks2026/optimizationproblems/blob/686867ab9b7407e598d2b6b354727483eb1ca372/falsifai-research/c85a-exponent-two/edge-gap-range/NOTE.md). Standard formal-series and Banach arguments not asserted novel. No third-party source redistributed.

## 1. Exact matching on fixed-size blocks with degree-dependent sources

For each n>=4 work modulo z^(n+1), with tau=1/n and differential operator Dcal=tau z^3 d/dz (a derivation of this quotient). Take Z={0,1} x (Z/3Z) x N_0 and labels a_(b,g,h)=omega^g with omega=exp(2 pi i/3). A center (b,g,h) has two leaves (1-b,g+1,2h) and (1-b,g+2,2h+1). These are distinct and every opposite-color vertex is a unique leaf, by division by two and subtraction of the offset. Each color therefore supplies a partition into disjoint regular three-vertex blocks. Let A be the common diagonal on E=ell^2(Z). Let P^v=A+V(z), P^w=A+W(z) be the respective block matrices: each forward center-to-leaf edge is z, each return edge from leaf x to center c is (a_c-a_x)t_c(z)/(2z), where t_c(z) starts at degree two. All other entries vanish off diagonal. Division by z here just shifts coefficients and produces a positive-degree polynomial; no inverse of z is taken in the quotient. For the following matching choose t through degree n (the return polynomial through degree n-1).

For a coefficient family use norm ||f||_r=sum_m r^m sup_y |f_(y,m)|, or the analogous sum of full block-operator suprema, with r=1/100 and q=4r^2. Write S(z)=sum_m sup_c |t_(c,m)| z^m. For a root y, solve the normalized column with g_y=1, gaps a_y-a_x and perturbation w_y+Dcal, and define Phi_y as the return into y. The diagonal root correction is w_y=Phi_y. As in the pinned rooted-walk derivation, inverse factors are finite triangular Neumann series, and Dcal is majorized coefficientwise by z^2 because tau m<=1 for every retained degree. Set E(z)=sum_m sup_y|w_(y,m)| z^m + z^2 and H0=2 (each reciprocal gap sum <=2/sqrt(3)<2).

All simple cycles have length two. At a center the first-return walks are its two simple cycles; at a leaf they consist of its simple cycle with an arbitrary ordered string of avoiding simple cycles inserted at the center. The leading cycle coefficient at its center is t_c/2 and at its leaf is -t_c/2; this uses cancellation of z with the return's shifted coefficient, so remains valid for the entire source series. An inserted avoiding cycle has absolute coefficient bounded by H0 S/2, by the two-node partial fraction identity. Each distinct-node inverse product is majorized by (1-H0 E)^(-1); repeated occurrences are grouped into separate cycle factors. Summing over the ordered insertions gives the coefficientwise majorant

    Phi <= S/(1-H0(E+S)).

The unperturbed single-cycle part R is t_c at a center and -t_parent/2 at a leaf. As in the pinned rooted-walk proof, derivatives of the positive majorant bound differences of the finite actual word expansions: telescope each changed factor, or differentiate along the segment and apply the coefficient norm. This holds for the new series-valued edge entries by convolution, not just scalar edge weights. On ||t||_r<=q, ||w||_r<=2q, d=1-H0(13q/4)>=99/100. Hence Phi maps the w-ball into itself, Lip_w <=H0 q/d^2<1/100, Lip_t<=1/d^2<103/100, and the fixed point w(t) has Lip<2. For the nonlinear remainder w-R the Lipschitz bound is d^(-2)-1+2H0 q/d^2<1/16. The difference of the two linear residue families is

    (Lt)_y = sigma_y (t_y+t_parent/2),  sigma=+1 on color zero and -1 on color one.

Thus ||L||<=3/2 and ||L^(-1)||<=2 by Neumann series on bounded families. The remaining signed difference Q has Q(0)=0 and Lip<=1/8. The map t -> -L^(-1)(z^2 I+Q(t)) has Lip<=1/4 and maps the q-ball into itself (value at zero <=2r^2=q/2). Completeness and Banach give exact matching Lambda^v+z^2 I=Lambda^w through *all* n coefficients, with fixed r and q independent of n. This is an actual simultaneous nonlinear solution, not a finite sample or cancellation of individual cycles alone. It permits degree-dependent edge sources, a different hypothesis from the constant-edge construction.

## 2. Uniform formal intertwiner in actual block operator norm

For either partition use normalized G=I+U, diag U=0. A three-by-three scalar block has all off-diagonal gaps of magnitude sqrt(3); its entrywise inverse commutator map J off the diagonal has operator norm <=1: its Frobenius norm is <=||Y||_F/sqrt(3)<=||Y||, and operator norm <=Frobenius. This extends uniformly over the direct sum, and coefficientwise to the series norm. The perturbation B(z)=V(z) or W(z) has norm <=sqrt(2) r+sqrt(3/2) q/r<1/10, by the two forward edges and return row. With Lambda_+=diag(B(I+U)) the equation for U is

    U=J(B(I+U)-Dcal U-U Lambda_+).

On ||U||_r<=1/2 its right side has norm <=(1/10)(3/2)^2+r^2/2<1/2, Lipschitz constant <=3/10+r^2<1. Here ||Dcal U||_r<=r^2||U||_r, diagonal projection contracts, and all norms are actual operator norms. The fixed point is the unique normalized formal solution by coefficient induction. The diagonal equals the solution in Section 1. Consequently F=G^v (G^w)^(-1) has norm <=3 on the fixed radius and satisfies exactly

    (P^v+z^2 I)F-Dcal F=F P^w.

This gives ||F_m||<=3r^(-m), independent of matching order. It does NOT yet imply the original commutator bound: the P operators are z-dependent, whereas the pinned companion transfer requires P^v=A+zv, P^w=A+zw for constant bounded operators v,w.

## 3. Exact degree-four defect and failure of the naive transfer

Write s=t_(c,2). The degree-two residue at a center is s, at a leaf -s/2. Since the parent has the opposite color, matching uniquely forces s_y=-2 sigma_y (check Ls=-1 and use invertibility). The degree-three sources vanish by triangularity: two-edge cycles with constant leading edges have even degrees and the derivative raises degree by two.

Before adding degree-four source, for a root center with label a its fourth diagonal coefficient is

    w4_center=-(s^2+tau s)/(2a).

Indeed each simple cycle has coefficient s/2, the relative degree-two ordered correction is -(s+tau)/(a-a_x), and the two reciprocal gaps sum to 1/a. At a leaf root y with parent c and other leaf x, write g=a_y-a_c, h=a_y-a_x. Its fourth coefficient is

    w4_leaf=(-s^2+s tau)/(2g)+s^2/(4h).

For clarity, the simple cycle contribution is -(-s/2)(-s/2+tau)/g. The inserted other-leaf cycle has coefficient -s^2(h-g)/(4gh), using the three successive internal denominators g,h,g. Their sum gives the displayed formula. There are no other closed first-return walks of degree four. Equivalently these identities follow directly from the normalized coefficient recursion; the checker compares both derivations including the derivative.

Because 1/g+1/h=1/a_y for the complete polygon, the degree-four discrepancy (v minus w) is (-3+tau)/h at a color-zero center of v and (3+tau)/h at a color-one center of w; h here is the other leaf gap in the partition where y is a leaf. In particular the constant-source solution cannot match degree four. Its discrepancy has sup norm >=(3-tau)/sqrt(3). A degree-four source adds exactly L t_4 and changes no lower degree, so any matching correction satisfies

    ||t_4||_infty >= (2/3)(3-tau)/sqrt(3).

The coefficient of z^3 in the two actual P operators is precisely the corresponding return row (a_c-a_x)t_(c,4)/2. The return directions in the two partitions are disjoint (opposite colors of their centers), so a single matrix entry proves

    ||[z^3](P^v-P^w)|| >= (3-tau)/3 >= 11/12.

There is no z^2 edge coefficient. Thus putting v=[z]P^v, w=[z]P^w and *discarding* the higher P coefficients leaves the ordinary linear-pencil equation with degree-three defect exactly -[z^3](P^v-P^w), since F_0=I. In the ordinary Tao/Röhrig companion matrix template from the pinned transfer, the degree-three equation corresponds to row n-1 of the last-column residual. Before outer similarity that row has norm at least 11 n/12; with the usual S_ii=Q^(i-n), Q>1, it has norm at least 11 n/(12Q). Therefore using the uniformly bounded formal F in the unmodified constant-pencil companion transfer with fixed Q cannot even make the residual tend to zero. This is a rigorous negative control on a tempting false O(log(1/epsilon)) proof. It does not rule out a new transfer incorporating the full polynomial pencil, a different matching geometry, or a different commutator representation.

## 4. Reproduction, record status and exact next obligation

Run node check.js. Exact finite-field arithmetic (F_1009) verifies the normalized diagonal coefficient recursion with actual derivative against the explicit center/leaf fourth-order formulas, preservation of lower jets by t4, two-color discrepancies, and negative controls omitting the derivative. The scalar check tests the rational 11/12 bound; finite-field checks do not prove complex norm inequalities, which are derived above. The evidence is GPT-generated and not independently reviewed, native-executed or kernel-certified.

The [C030 public proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) was reread: TL=I-E, complete weighted norm, source invariant ball, nonlinear Lipschitz 1040/4096, residual and norm-product transfer for arbitrary infinite-dimensional H are internally consistent. C030 is already listed at 2*; no duplicate submission. [PR803](https://github.com/teorth/optimizationproblems/pull/803) dated December 14 remains open, claiming exponent one, with independent 24-module replay reported and stronger exact logarithmic endpoint explicitly open. Targeted same-scope Feng PR search zero (not exhaustive). Our prior provisional quantitative bound O(s(log s)^2/log log s), s=log_2(1/epsilon), is unchanged. No new catalogue entry or NSF record. Next: derive a valid bounded-operator transfer for the full analytic pencil P(z), with every nonlast-column error and norm checked, or prove a suitable obstruction to that extension. Independently admit and execute C048 and C039 strict comparator plans separately; no new native receipt or Governor release is claimed here.
