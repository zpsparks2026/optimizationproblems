# A degree-12 weighted-transfer lower bound for the bidisc Bohr radius

Zach Sparks (falsIF.ai), 13 December 2026. AI-assisted derivation and computational verification under the author's publication-first research directive. Unrefereed, asterisk requested.

**Theorem.** For the standard bidisc Bohr radius \(K_2\),
\[
K_2\ge r=3028250263087687/10^{16}=0.3028250263087687.
\]
This exceeds the catalogue-listed starred bound \(r_0=2101/6938\) of G. Du by exactly \(162651186203/34690000000000000000>0\). This is a scalar transfer on Du's existing degree-12 certificate, not a newly optimized SDP.

## Sources, reconstruction and verification status

The finite matrix construction is due to G. Du, [source at f471853a0a46d3bf26b132b6d80ce0d8521d6351](https://github.com/math-optimization-problems/c59a-bidisc-bohr/tree/f471853a0a46d3bf26b132b6d80ce0d8521d6351/lower-bound-lean), recorded in [catalogue PR 778](https://github.com/teorth/optimizationproblems/pull/778). The earlier degree-10 approach is due to Kirschenman, building on Abi-Farah's Agler–Herglotz matrix-cube approach; our [previous weighted transfer](https://github.com/zpsparks2026/optimizationproblems/tree/069aa2e28f6364489be6c663f10060eb5a5cf512/falsifai-research/c59a-bidisc-lower) is extended here. The tail uses the classical Newman coefficient estimate, proved below. The operator argument uses the published two-contraction dilation theorem of T. Andô, *On a pair of commutative contractions*, Acta Sci. Math. (Szeged) 24 (1963), 88–90.

No Du certificate data or source files are redistributed here. Obtain a lawful local checkout of the exact source commit above, respecting its license. Run:

    node verify_matrix.mjs /path/to/c59a-bidisc-bohr/lower-bound-lean/BidiscBohr
    python3 verify_scalar.py

The matrix script checks Git blob identities of all 24 input files, parses only the relevant integer literals and explicitly handled swap expressions, and reconstructs the finite certificate using integer arithmetic. Actual verification in this research session was performed in equivalent BigInt components across connector calls: all 22 shards, 88 cube blocks, 8,008 packed AB row identities (728,728 scalar entries), row and column sums, 88 H swap identities, the main residual and all 91 aggregate identities passed; the cross-shard totals were compared exactly. Sum of factor column counts: 6852. Minimum residual diagonal-dominance margin after rounding reserve: 25195569474 integer units. No-carry bound for global left-hand digits: 19889948787757144866992 < 75557863725914323419136. Main residual mutations (asymmetry, zero diagonal, nonzero negative diagonal) and one-unit aggregate mutations were rejected. Python Fraction scalar verification was actually run and gave positive slack > 4.503261908e-16. The next grid point fails this sufficient test, not necessarily the mathematical inequality itself.

The bundled consolidated Node script reproduces the arithmetic checks but has not itself been executed as one standalone process in this session (checkout/network constraints). No claim-specific native falsIF.ai receipt, Governor release, complete Lean kernel certification of this new theorem, or outside independent review is claimed. This is a conventional exact-computational proof submitted for independent review.

## 1. Finite universal truncation certificate

Index the 91 monomials of total degree at most 12 in two variables, ordered by increasing degree and then decreasing first exponent, beginning with the constant and two degree-one monomials. Let \(J_0,J_1\) be multiplication by the first and second variables with higher degrees discarded, acting on the monomial coordinate basis. They commute, are nilpotent, and are exchanged by the coordinate-swap permutation.

Put \(D=2^{62}\), \(O=2^{29}\), and \(B=4294959058/2^{32}\). Decode the pinned matrices as follows: \(A_k=(A^u_k-O)/2^{31}\), \(F_k=(B^u_k-O)/2^{31}\), \(L=(L^u-O)/2^{31}\) entrywise; \(\widehat Z=(Z^u_0-D)/D\), \(\widehat H_k=(H^u_k-D)/D\). There are 88 blocks indexed by \(k=0,\ldots,87\), corresponding to monomial index \(k+3\). Set \(d^P_k,d^Q_k\) to the integer error-bound vectors divided by \(D\).

The exact checker establishes the following identities and bounds. First, \(\widehat Z\) is symmetric and swap-invariant. Its entry (0,0) is exactly \(-B/2\); its first-row entries at indices 1 and 2 approximate \(r_0/2\) within \(1/D\); its other first-row entries vanish. Each \(\widehat H_k\) has zero first row and zero first column except at \(k+3\), where it approximates \(r_0^{n_k}/2\) within \(1/D\), with \(n_k\) the degree of that monomial. The entire H family is equivariant under swapping variables.

Second, for each block the checked integer cross-product identity gives
\[
J_0^T\widehat H_k J_0-\widehat H_k-A_k F_k^T=(E_k^+-E_k^-)/D.
\]
Here the source's nonnegative integer error arrays are \(E_k^\pm\). The check verifies row and column sums of \(E_k^++E_k^-\), augmented by one unit at row \(k+3\) and column 0 respectively. Replace the single approximate nonzero first-column entry of \(\widehat H_k\) by its exact value \(r_0^{n_k}/2\), obtaining \(H_k\). The shift term of this correction vanishes because \(J_0\) has no image component at the constant monomial. Consequently for \(E_k=J_0^T H_k J_0-H_k-A_k F_k^T\), the checked vectors bound its absolute row and column sums respectively.

Third, the globally assembled exact identity is
\[
J_0^T\widehat ZJ_0-\widehat Z-
LL^T-\sum_k[A_kA_k^T+F_kF_k^T+\operatorname{diag}(d^P_k+d^Q_k)]
=(P-Q)/D.
\]
The checker establishes symmetry of the right side and strict positive diagonal dominance, even after reserving two integer units in the first three rows. Correct the approximate first-degree row and column entries of \(\widehat Z\) to \(r_0/2\) exactly, giving \(Z_0\). The shift of this correction vanishes and the change to each affected row's absolute off-diagonal sum is less than \(2/D\). Thus the residual \(R\) after the correction remains symmetric strictly positively diagonally dominant and is positive definite. The packed integer equalities imply entrywise identities because the checker bounds each nonnegative base-\(2^{76}\) digit on each side strictly below the base, excluding carries.

For arbitrary unit complex numbers \(w_i\), with \(w_0=w_1=w_2=1\), define the Hermitian matrix
\[
Z(w)=Z_0+\sum_k(\overline{w}_{k+3} H_k+w_{k+3}H_k^T).
\]
Its first row consists of \(-B/2\) followed by \(w_i r_0^{n_i}/2\). For \(J_0^*Z(w)J_0-Z(w)\), the global identity and cross-product identities yield \(R+LL^T\) plus, for each block, the positive semidefinite Gram term
\((A_k+w_{k+3}F_k)(A_k+w_{k+3}F_k)^*\)
and
\[
\operatorname{diag}(d^P_k+d^Q_k)+\overline{w}_{k+3} E_k+w_{k+3}E_k^T.
\]
The last term is positive semidefinite: in its quadratic form the absolute value of the cross term is bounded using \(2|x_i x_j|\le |x_i|^2+|x_j|^2\), and the absolute row/column sums are covered by the diagonal. Hence the shift difference is positive definite. Variable-swap equivariance gives the same conclusion for \(J_1\), with phases permuted.

## 2. Transfer to all bounded holomorphic functions

Write \(P_0=-Z(w)\). Nilpotence of \(J_0\) and telescoping the strictly positive shift difference \(P_0-J_0^*P_0J_0\) show \(P_0>0\). Both \(T_i=P_0^{1/2}J_iP_0^{-1/2}\) are commuting contractions. Andô's dilation theorem yields a joint commuting unitary dilation: for an analytic polynomial its value at the contractions is the compression of its value at the dilating unitaries. In particular, for holomorphic \(h\) with nonnegative real part on the bidisc, \(h(\rho T_0,\rho T_1)\) is accretive for \(0<\rho<1\), by uniform convergence of the Taylor series of \(h(\rho z)\) on the closed bidisc and the dilation identity.

Given a holomorphic Schur function \(f\), rotate its values so \(a=f(0)\in[0,1]\); if \(a=1\) it is constant. Otherwise \(h=(1-f)/(1-a)\) has positive real part and \(h(0)=1\). Rotate the two inputs independently so the coefficients of its two degree-one monomials are nonnegative real (zero coefficients cause no restriction). Choose the phases \(w_i\) to make \(w_i h_i=|h_i|\) for all remaining monomials. With \(e_0\) the constant monomial vector, accretivity applied to \(P_0^{1/2}e_0\) gives
\[
0\le \Re\, e_0^*P_0 h(\rho J_0,\rho J_1)e_0
=\frac B2-\frac12\sum_{1\le |\alpha|\le12}|h_\alpha|r_0^{|\alpha|}\rho^{|\alpha|}.
\]
Only finitely many terms survive because the shifts discard higher degrees. Taking \(\rho\to1\) proves the universal degree-12 budget \( \sum_{n=1}^{12}a_n r_0^n\le B\), with \(a_n=\sum_{|\alpha|=n}|h_\alpha|\).

## 3. Weighted transfer and exact tail

For \(n\ge1\), the homogeneous slice polynomial \(p_n(z_1,z_2)\) of \(h\) has absolute value at most 2 on the two-torus by the one-variable positive-real-part coefficient inequality applied to \(h(\zeta z_1,\zeta z_2)\). In the polynomial \(p_n(z,1)\), rotate \(z\) so its constant and degree-\(n\) coefficients have matching phases. Sampling at the \(n\)-th roots of unity merges precisely these two coefficients. Discrete Parseval gives the sum of squares of the resulting \(n\) coefficients at most 4. Their absolute sum is unchanged by the merger and rotations. Cauchy–Schwarz therefore proves \(a_n\le2\sqrt n\), including \(n=1\).

Let \(t=r/r_0>1\). Then
\[
\sum_{n=1}^{12}a_n r^n
=t\sum_{n=1}^{12}a_n r_0^n+\sum_{n=2}^{12}(t^n-t)a_n r_0^n
\le tB+2\sum_{n=2}^{12}(t^n-t)\sqrt n\,r_0^n.
\]
For \(13\le n\le60\) add \(2\sqrt n\,r^n\), and for the remaining tail use \(\sqrt n\le n\), giving \(2r^{61}(61-60r)/(1-r)^2\). The scalar script replaces each square root by a certified rational upper enclosure and establishes the strict upper bound \(U(r)<1\). Thus \(\sum_{n\ge1}a_n r^n<1\), and the full Schur majorant is \(a+(1-a)\sum_{n\ge1}a_n r^n\le1\). This proves the theorem for every Schur function, with no additional extremal or SDP-optimality assumption.

## Scope

The source-dependent finite certificate is explicitly replayed rather than assumed from Du's reported final lower bound. Our contribution is the exact weighted transfer, the separately implemented finite-certificate arithmetic replay and its conventional mathematical justification. The upstream construction and all prior ideas are credited above. This work has not been admitted or certified by the native platform Governor; no claim of such status, novelty beyond this numerical refinement, or independent third-party certification is made.
