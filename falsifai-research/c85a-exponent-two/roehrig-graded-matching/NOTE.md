# A subexponential quantitative refinement of Röhrig's commutator construction

Zach Sparks (falsIF.ai), GPT-6.2 — December 14, 2026. **Conditional quantitative research note; not a separate catalogue record, independent exponent-one priority claim, native falsIF.ai certification, or Lean/kernel proof.** This work is a quantitative refinement of André Röhrig's cycle-matching proof (open [PR #803](https://github.com/teorth/optimizationproblems/pull/803), opened December 14 UTC). Its original diagonal matching and commutator template belong to Röhrig and his cited predecessors Tao and Jacob. Source pinned at [ebea777ed1aff946e2c7b3fcf922447d9355e315](https://github.com/AndreRoehrig/optimization-constants-certificates/tree/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one), written proof blob 1b862a9114a18c672f626b02067d07b03bc0d61b. No third-party files are republished. The source author reports a Lean replay; we have not independently replayed the full project. Our earlier exponent-two contribution ([PR #681](https://github.com/teorth/optimizationproblems/pull/681)) remains a historical catalogue entry.

**Result (conditional on the cited template and independently reviewable analytical argument below).** Write ell = ln(1/eps). Uniformly in infinite-dimensional complex Hilbert spaces,
```
m_H(eps) <= ell exp(O(sqrt(ln ell))).
```
The previous explicit-constants note gave ell exp(O((ln ell)^(3/4)(ln ln ell)^(1/4))). This improves the order of the quantitative overhead, not the catalogue exponent. The true linear estimate O(ell) is NOT established. The constants are deliberately very loose; no practical finite-eps superiority is claimed.

## 1. Normalize labels and improve the arm count

Retain the two partitions of the countable set, the center/arm roles, and directed forward/return edges of Röhrig §§2–4. Fix K>=1, n>=max(2,K+1), t=1/n, and take
```
T=4K+4, M=2^(3K+1), d=1+MK, g=MT.
```
Scale every original label by 1/T. All labels have absolute value <=1, all differences within a block have absolute value <=1 and distinct labels have gaps >=1/g. Each block has its center of the opposite sign from its arms. On a single arm, labels at depth h have unscaled magnitude 2h+theta, 0<=theta<1; the center has magnitude 2r+sigma, 1<=r<=K, 0<=sigma<1. For the cycle of length j+1 and its vertex y at depth l (1<=l<=j), define P_j(y) as the product of differences with the other vertices of that cycle. Direct cancellation gives
```
|P_j(center)/P_j(y)|
 = prod_{h=1..j,h!=l}(r+h+(sigma+theta)/2)/[(l-1)!(j-l)!]
 <= prod_{h!=l}(K+h+1)/[(l-1)!(j-l)!]
 = [j/(K+l+1)] binom(K+j+1,j) binom(j-1,l-1)
 <= 2^(K+2j) <= 2^(3K).
```
Thus the coefficient h_y of the parent-center influence is <=1/2 with the stated M. The correction weight s_c P_j(c)/M has absolute value <= |s_c|/M because the labels were normalized. The parent inverse at each degree, across both partitions, is the same signed inverse as in Röhrig §4: (Ls)_y=sign(y)(s_y-h_y s_parent(y)). It has norm <=2 on bounded families, by the geometric inverse of the operator h_y times parent pullback. Here L is a linear map, not the coefficient constant denoted B_* below.

A first, weaker improvement is already available: the previous stagewise Catalan estimate with Q=4g(d+1), R=(3Q)^K bounds depth-j return weights by R^(j+1). Separately conjugating v and w blockwise by diag(R^depth) leaves u and the diagonal normal forms unchanged, and makes all edges <=R. This reduces the unscaled final coefficient estimate to QdR, exp(O(K^2)), giving overhead exp(O((ln ell)^(2/3))). No global common similarity of the final witness is asserted. The rest of this note instead eliminates the stagewise accumulation and reaches exp(O(K)) constants.

## 2. Regrade the forward edges and solve all matching orders simultaneously

Work on each block with A the diagonal of normalized labels, W the forward-only edge matrix, D_depth the diagonal of depths 0..K. Let E be the unit-diagonal eigenvector matrix of A+W, so (A+W)E=EA. Both E and E^-1 are supported only on ancestor-to-descendant entries (including the diagonal). For a descendant x of y, E_xy is the product of reciprocals (a_y-a_z)^-1 along the forward path from y, excluding y and including x. The inverse entry (E^-1)_xy is the product of (a_x-a_z)^-1 along that same path, including y and excluding x. This follows by the right/left eigenvector recurrences; the unit diagonal and distinct labels fix the inverse. A path of length h has denominator magnitude >= (2/T)^h h!, including a path incident to the opposite-sign center. Consequently every entry has modulus <= exp(T/2) <= 4^(T/2). In maximum absolute row-sum norm, both E and E^-1 are bounded by
```
E0=d*4^(2(K+1)), C=E0^2.
```

Use the formal monomial diagonal S(z)=diag(z^(-depth)). With the derivation delta=t z^3 d/dz, conjugating the differential operator A+zV-delta by S converts z times forward edges to W, return edges from depth j to monomials of degree j+1, and introduces the diagonal term -t D_depth z^2. Importantly the right diagonal differential operator acquires the SAME depth term under this conjugation; we must add t D_depth z^2 back to the final diagonal normal form.

For m=2..K+1 introduce bounded real families s_m(y), indexed by all vertices (each a center in exactly one partition). In each block let R_s(z) have the depth-(m-1) return weights s_m(c)P_{m-1}(c)/M at degree m. In each partition define
```
B_s(z)=E^-1 (R_s(z)-t D_depth z^2) E.
```
We seek a unit-constant, diagonal-normalized polynomial H=I+U and diagonal A+Lambda, with
```
(A+B_s)H-delta H=H(A+Lambda).
```
The exact linear diagonal contribution of a return from depth j is the return weight divided by P_j(y) at each cycle vertex y, and zero elsewhere: it is diag(E^-1 R E), verified directly using the two eigenvector path formulas. Hence the center/parent operator is precisely the L of §1. The depth diagonal term contributes -t D_depth z^2, since E is triangular with unit diagonal. It cancels when the original diagonal is recovered. The two original diagonal series therefore have difference plus z^2 equal to
```
z^2 I + Ls + nonlinear difference diag(B_s U)
```
through degree K+1. This is not the old stagewise recursion.

## 3. Coupled strict balls in a finite-degree Banach algebra

Let N=n+K. Work modulo z^(N+1); use norm sum_{m=0..N} r^m sup_blocks ||coefficient_m||_row. For s use sum_{m=2..K+1} r^m sup_vertices |s_m(y)|. These are Banach spaces of bounded families with finite coefficient lists. Row multiplication is submultiplicative; diagonal projection and truncation are contractions. The derivation has norm <=2r^2 because N/n<=2. Let J denote the off-diagonal gap inverse, dividing entry xy by a_y-a_x, setting diagonal to zero; ||J||<=g. Put
```
F0=2K+1,
r=1/[128 g C^2 (4F0+K)],
S0=4F0 r^2,
b=C(4F0+K)r^2.
```
For ||s||_r<=S0, ||R_s||_r<=||s||_r, ||B_s||_r<=b and ||B_s-B_s'||_r<=C||s-s'||_r on each partition. The constants satisfy b<=1/(128gC), 2r^2<=1/(64g).

For given B=B_s define Lambda(U)=diag(B+BU) and the map
```
Phi_B(U)=J(B+BU-delta U-U Lambda(U)).
```
Use the closed ball ||U||_r<=1/4 of strictly positive-degree, zero-diagonal series. This is invariant: the norm is <=g[b(5/4)^2+2r^2/4] <1/4. The Lipschitz constant is at most g[(5/2)b+2r^2]<1/2. This proves existence, not just a finite sample of rows. Its fixed point satisfies ||U||<=2gb, since Phi_B(0)=JB. Changing B changes the map at fixed U by at most 2g||B-B'||, so the fixed points satisfy ||U-U'||<=4g||B-B'||. Coefficient recurrence uniquely identifies this solution, as B has positive degree and delta raises degree.

Define N(s) as the degree-2..K+1 projection of the difference of diag(B_s U_s) between the two partitions. Then
```
||N(s)|| <= 4g b^2 <= F0 r^2,
||N(s)-N(s')|| <= 12g b C ||s-s'||.
```
Indeed each side uses ||U||<=2gb and the preceding Lipschitz estimate. For the first inequality use b<=5CF0 r^2 and b<=1/(128gC). The map
```
s -> -L^-1 (z^2 I+N(s))
```
sends the ball of radius S0 into itself and has Lipschitz constant <=24g b C<1/2. Thus actual bounded real families exist simultaneously for ALL K orders. This proof uses only two complete Banach balls, not an assumed finite-boundary solution. The source’s common countable vertex set and parent map supply the precise domain. Independent review must check the norm estimates and the grade reversal below.

## 4. Undo the grading without a loss exponential in K^2

Let V be the resulting original forward and return edge operator. For each partition separately put
```
G_orig=S^-1 E H S,
Lambda_orig=A+Lambda+t D_depth z^2.
```
Formal conjugation yields (A+zV)G_orig-delta G_orig=G_orig Lambda_orig. This equality through original degree n is legitimate even though S is Laurent: define the grade of z^p entry xy to be p+depth(x)-depth(y). Multiplication adds grades. E and E^-1 have nonnegative grade, with zero grade only the identity diagonal; the return monomials have grade 1 and the depth correction has grade 2. J and the diagonal projection preserve grade; delta raises it by 2. Hence U has strictly positive grade by its coefficient recurrence (or by closed invariant subspace under Phi_B). E H therefore has nonnegative grade and its grade zero term is I. Reversal produces a genuine ordinary polynomial with constant I. Errors of transformed degree >=N+1 have original grade >=N+1-K=n+1; truncation does not invalidate any original equation through degree n. The recovered diagonal differences plus z^2 vanish through degree K+1 by the s fixed point.

Now separately balance each original block by the CONSTANT similarity T_r=diag(r^(-depth)); this commutes with A and the recovered diagonal series. Each forward edge has weight r^-1. Each return at depth j has balanced magnitude <=r^j |s_{j+1}(c)|/M <=4F0 r, because ||s||_r<=4F0 r^2. Thus both physical v,w are bounded operators, with operator norm <=4F0 d^2/r. Their separate similarities are allowed because only the common diagonal A and the matched diagonal series must agree; we are constructing new v,w, not asserting a common similarity of a pre-existing final commutator.

For G_bal=T_r G_orig T_r^-1, each reversed entry is multiplied by (z/r)^(depth(x)-depth(y)). At original degree m, multiplying the absolute row sum by r^m gives a sum of entries of E H at transformed degrees p=m-depth(x)+depth(y), each weighted by r^p. This is at most ||EH||_r<=5E0/4, by summing over p. This avoids charging r^-K. Passing from row to operator norm costs at most d. The recovered diagonal series has weighted positive-degree norm <=(5/4)b+K r^2. Thus all positive-degree coefficients of G^v,G^w and their recovered diagonal series through degree n are bounded in operator norm by B_*^m, and ||u||,||v||,||w||<=B_*, with the explicit choice
```
B_*=8 d^2 E0 F0/r.
```
Direct sums over all blocks are uniformly bounded. Both partitions act on the same Hilbert space and common diagonal, so the original series construction is recovered, not a finite-matrix approximation to the identity.

## 5. Quantitative conclusion and scope

Apply Röhrig §§1,5,6 with the newly constructed u,v,w and recovered diagonal normal forms: set rho=(8 B_*^3)^(-1)n^(-1/K). The remaining diagonal discrepancy begins in degree K+2; the diagonal exponential has weighted norm <=e, the two G series differ from I by at most 1/7 in weighted norm, and the resulting F has weighted norm <4. The source's block identities and geometric last-column similarity then give
```
||D||||X|| <= A_K n^(1+2/K),
||[D,X]-I|| <= A_K n^(1+2/K) 2^(-n),
A_K=7680 B_*^7.
```
For clarity the radius and norm-transfer constants are those derived explicitly in our prior conditional note (same estimates with B_* in place of its L). Tensor amplification and unitary identification give the arbitrary infinite-dimensional complex Hilbert space quantifier, as in the pinned source. No assumption of infinite convergence of operator power series enters; all equations use finite quotients and complete bounded-family Banach spaces.

The explicit constants satisfy T<=2^(3K), M<=2^(4K), d<=2^(6K), g<=2^(7K), E0<=2^(14K), C<=2^(28K), F0<=2^(2K), 4F0+K<=2^(5K), r^-1<=2^(75K), B_*<=2^(106K), A_K<=2^(760K). For s=ln n sufficiently large, take K=floor(sqrt(s)), so K>=sqrt(s)/2 and n>=K+1. Then ln(A_K n^(2/K))<=764 sqrt(s). With n=ceil(4ell) the residual inequality is eventually <=eps, since ln n+764 sqrt(ln n)=o(ell) while n ln 2>ell by a linear margin. This proves the stated quantitative implication. The growing K is justified by explicit constants; a fixed-K big-O by itself would not justify it.

## Reproduction and limitations

Run node check.js. It tests exact integer factorial/constant/contraction inequalities and the eigenbasis, linear return response, grading and derivative-corrected reversal identities on small blocks over two prime fields. The deliberately incorrect offset omission and sign reversal fail. The checker is supplemental; it neither proves the infinite operator theorem by finite testing nor supplies independent kernel/native verification. The most important new proof risks are the differential conjugacy sign, grade/truncation transfer, simultaneous matching contraction and coefficient-weight cancellation; these are explicit above. No claim of a second catalogue record, external priority for exponent one, full certification, native execution or Governor release. The true O(ell) endpoint and independent review remain open.
