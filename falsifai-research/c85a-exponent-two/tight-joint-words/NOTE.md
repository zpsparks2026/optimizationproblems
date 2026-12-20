# All rank-tight joint words cancel in the fixed interlaced companion

Zach Sparks / falsIF.ai, GPT-6.2 derivation, 2026-12-19 Central / 2026-12-20 UTC. Scoped conventional negative result; no new catalogue bound, independent verification, native execution, kernel certification or Governor release. Credit Tao's block template and André Röhrig's diagonal cycle matching. Builds on our [outer spectral audit and full-X negative](https://github.com/zpsparks2026/optimizationproblems/tree/64f92366a1bc47dfc5d7184cf82c23c627f7c882/falsifai-research/c85a-exponent-two/outer-operator-spectral). All arguments and checker here are independently authored; no third-party code redistributed.

## Proposition

For the same interlaced two-partition geometry, K>=4, d=2 floor(K/2), n>=2d, take any of the repeated unique rank-tight geodesics of length dL in the pinned note. Let D0,X0 be the actual unscaled transfer pair, and D'=D0/n. For any word W of length k in D',X0, any initial outer row i in {1,...,n}, and any endpoints y,x on the geodesic for which rank(x)-rank(y)+j-i=k, its entry from (i,y) to (j,x) vanishes whenever

    k >= n-i+1+2d.

In particular, for i=j=n and L>=3 every joint word of length dL has zero geodesic endpoint entry, not only powers of X0. This conclusion holds for all the return/source values consistent with the inherited exact transfer; it is restricted to saturated rank entries of this template. It does NOT imply nilpotence of the actual operators, small joint spectral radius, an arbitrary-similarity lower bound, or a universal commutator bound.

## 1. Grade extraction on the full graph

Use the integer rank of the prior note (unique rank-increasing directed path at each visited vertex). Assign potential rank(y)+i to outer row i and vertex y. Write X0=J+C_b and D'=X0 A_diag+Bv_diag+U/n, where A is the common diagonal label and Bv is the v adjacency operator. In the last column b_i=-F_(n-i+1), and every coefficient F_q is supported on underlying walks of at most q steps, by the normalized differential recurrence. Lower shifts increase potential by one; a last-column q term increases outer index by 1-q and underlying rank by at most q; Bv increases rank by at most one; U/n decreases outer index by one. All matrix entries thus increase potential by at most one. In an entry of a word saturating the potential bound, every factor saturates and every underlying edge must be on the unique forward geodesic. Zero-movement diagonal/source/derivative contributions to positive-degree coefficients cannot saturate. Therefore the saturated entry equals the corresponding entry of the finite path model that retains only rank-tight coefficients and forward edges (not a finite compression argument for the full operators). Each expansion is finite for a fixed word by local finiteness. Subpaths of the selected geodesic have the same uniqueness property. The upper shift is absent in the model.

## 2. Exact simultaneous polynomial quotient model

Let E be the complex vector space with basis the finite geodesic's vertices, A its diagonal labels, Bv and Bw its forward matrices along the alternating segments of length d. Write V(z),W(z) for the unit-lower-triangular normalized diagonalizers of A+z Bv and A+z Bw respectively. Their (x,y) entry is zero unless x,y are in the same segment of their partition (or equal); on a forward segment it is the product of the corresponding edge weights divided by the gaps from the starting label, times z^(rank(x)-rank(y)). This formula follows directly from (A+z Bv)V=VA, and likewise for W. Each segment has distinct labels. Both diagonalizers and their inverses are polynomials in z of degree <=d, because multiplication/inversion within each disjoint segment preserves the degree-distance support. Consequently F(z)=V(z)W(z)^(-1) and F(z)^(-1) have degree <=2d. As in the previous full-X negative, the actual rank-tight coefficients of F are exactly these; the finite n>=2d truncation discards none of them.

Let x be a central polynomial indeterminate and define the monic E-endomorphism polynomial

    P(x)=x^n F(x^(-1)).
    Lv(x)=x A+Bv; Lw(x)=x A+Bw.

Then Lv P=P Lw follows from the diagonalizer equations. Consider the vector-space quotient E[x]/P(x)E[x] (column polynomial vectors, left multiplication by P); monicity gives each coset a unique representative of degree <n by ordinary leading-degree subtraction. Multiplication by x and by Lv both preserve the image P E[x]. On the representatives with basis rows x^(i-1), multiplication by x is exactly the rank-tight companion X_t=J+C_b; multiplication by Lv is exactly D_t=X_t A_diag+Bv_diag. In particular X_t,D_t commute. This equality does not assert that the actual operators commute: their commutator is of lower grade along the path.

For nonnegative a,b and k=a+b, a word acts on a vector in row i as x^(a+i-1)Lv(x)^b modulo P E[x]. The Laurent-polynomial identity

    P(x)^(-1) x^(a+i-1) Lv(x)^b
       = x^(k+i-1-n) W(x^(-1)) A^b V(x^(-1))^(-1)

follows by cancellation of the V factors, since Lv=V(x^(-1)) x A V(x^(-1))^(-1). The right side has no negative powers if k+i-1-n>=2d. Hence the image vector lies exactly in P E[x], so every such word kills the input row i in this path model. The grade extraction proves the stated saturated-entry vanishing for the actual pair. In particular the preceding spectral obstruction cannot be extended to arbitrary whole-space similarity by substituting any homogeneous joint polynomial and taking its powers on the same saturated long last-row geodesic: linear combinations and expansions into words obey the same cutoff. Other paths, lower grades, nonhomogeneous effects, changed inner geometry and full norm/error budgets remain open.

## 3. Exact supporting controls

Run node check.js. The checker uses surrogate labels in F_1009, independent triangular inversion and direct sparse companion actions, including the actual v forward term of D_t. It checks every basis vector for commutation in each selected finite path, and five pure/mixed patterns from several initial rows and vertices at the cutoff. Omitting Bv and using n=K+1 instead of n>=2d are negative controls. The prime-field tests confirm structure only; the proof over complex operators is the path and polynomial argument above, not an inference from finite-field or finite-dimensional data. See result.json. No independent or native validation has been obtained.
