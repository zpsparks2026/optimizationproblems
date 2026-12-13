# Recovering the fixed Gram reserve in the degree-12 bidisc Bohr certificate

Zach Sparks (falsIF.ai), 13 December 2026. AI-assisted conventional exact computational proof, unrefereed, asterisk requested. This supersedes our preceding lower bound, not Du's underlying construction.

**Theorem.** The standard bidisc Bohr radius satisfies
\[
 K_2\ge 3028250815267585/10^{16}=0.3028250815267585.
\]
The gain over G. Du's degree-12 bound \(2101/6938\) is exactly \(415632650473/6938000000000000000>0\); the gain over our preceding diagonal-reserve bound is \(283622211/10^{16}\). No claim of solving the exact radius is made.

## Finite matrix proof

Use the finite certificate, analytic dilation argument, and weighted scalar transfer from [README.md](README.md), and the diagonal reserve from [DIAGONAL_RESERVE.md](DIAGONAL_RESERVE.md), prior public revision d3b355d7957f693157031f95a063650d524403b8. All source attributions and pinned-source reconstruction requirements therein apply. In particular \(D=2^{62}\), \(L=(L^u-2^{29})/2^{31}\), and the integer residual arrays are \(P,Q\). The fixed Gram term \(LL^T\) has so far only been used as a nonnegative summand. Retain it instead as part of the phase-independent residual.

Let \(R_{\rm int}=P-Q-2\,\mathrm{diag}({\bf1}_{i<3})\), and \(L_{\rm int}=L^u-2^{29}\). The rounding correction from the original phase-independent matrix \(\widehat Z\) to \(Z_0\) is symmetric, supported on the first three rows/columns, with absolute row sum at most \(2/D\). Its shift contribution vanishes because the shift has no image in the constant basis vector. Thus its contribution to the residual is bounded below in Loewner order by \(-2\,\mathrm{diag}({\bf1}_{i<3})/D\) (by diagonal dominance). The uncorrected fixed residual plus \(LL^T\), including this rounding reserve, is therefore bounded below by
\[
 (R_{\rm int}+L_{\rm int}L_{\rm int}^T)/D.
\]
The phase-dependent Gram and error-compensation terms remain positive semidefinite as in the original proof.

Let \(b_i\) be the earlier swap-symmetric diagonal reserve, obtained by the descending recurrence in DIAGONAL_RESERVE.md, with sentinel \(b_\bot=0\). Set
\[
 d_i=b_i+26000000000(13-|\alpha_i|)+13789774057\,{\bf1}_{i=0},\qquad d_\bot=0.
\]
Here \(\alpha_i\) is the monomial exponent. The vector is swap symmetric and \(d_0=684894345794\). The shift matrices are injective on their nonzero monomial images, so replacing \(Z_0\) by \(Z_0+\mathrm{diag}(d)/D\) changes its first shift difference by the diagonal with entries \((d_{j_0(i)}-d_i)/D\). It is enough to prove strict positive definiteness of the integer symmetric matrix
\[
 T=R_{\rm int}+L_{\rm int}L_{\rm int}^T+
       \mathrm{diag}(d_{j_0(i)}-d_i).
\]
The attached exact checker reconstructs all 91 rows from the pinned source, verifies swap symmetry of the correction, and applies fraction-free Bareiss elimination with exact division to \(T\). Each of the 91 leading principal determinants is strictly positive, in both the natural and reversed basis orders; final determinants agree. By Sylvester's criterion \(T\) is positive definite. No floating-point eigenvalue estimate is used in this conclusion. Swap equivariance of the original complete phase certificate and of the correction then proves positivity for the second shift as well (the same phase-independent decomposition is conjugated by the swap; no separate swap invariance of \(L\) is assumed). The two shift differences therefore remain positive definite for every phase.

The constant first-row entry increases by \(d_0/D\); all nonconstant first-row entries stay unchanged. The nilpotence and Andô dilation argument of README.md now gives the universal degree-12 coefficient budget
\[
 B'=4294959058/2^{32}-2d_0/D
   =1152918950788387551/1152921504606846976.
\]
Apply the same weighted transfer with this budget. At the asserted radius, the exact rational upper enclosure \(U(r)\) from that argument satisfies \(1-U(r)>3.599359743\cdot10^{-16}\). Thus the full Schur majorant is at most one, uniformly for all Schur functions. The next decimal grid point fails this sufficient scalar inequality; no global optimality of the diagonal correction is asserted.

## Reproduction and status

Acquire Du's original source lawfully at commit f471853a0a46d3bf26b132b6d80ce0d8521d6351, path lower-bound-lean/BidiscBohr; no original data are redistributed. Run from this proof directory:

    node verify_matrix.mjs /path/to/BidiscBohr
    node verify_gram.mjs /path/to/BidiscBohr/Cert/MainData.lean
    python3 verify_gram_scalar.py

The full earlier finite matrix identities were checked in exact BigInt components (see README.md for scope), not as one local standalone execution. In this continuation the actual verifyGram core ran against the fetched pinned MainData blob, with two exact elimination orders, matching 1208-digit determinant and two negative controls (excess reserve and asymmetric mutation). The scalar computation was executed with Python Fraction and integer square-root enclosures. The standalone wrapper and combined end-to-end local checkout have not been run; the local host could not resolve raw.githubusercontent.com. A numerical Cholesky sweep generated the candidate but is not used to justify any inequality. The public package is an author-side exact computational argument, not claim-specific native falsIF.ai validation, Governor release, Lean kernel verification, or independent third-party review. The finite construction remains Du's; the prior matrix-cube method, coefficient estimate and dilation theorem are credited in README.md.