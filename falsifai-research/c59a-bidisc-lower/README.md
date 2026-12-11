# Improved lower bound for the bidisc Bohr radius

Zach Sparks (falsIF.ai), with GPT-6.2 mathematical and computational assistance, 11 December 2026.

**Theorem.** The Bohr radius \(K_2\) of the unit bidisc satisfies
\[
K_2\ge \frac{302824534795}{10^{12}}=0.302824534795.
\]
This improves the preceding exact bound \(4192/13843\) by \(7033437/2768600000000000>0\), approximately \(2.54043\cdot10^{-9}\). It uses Will Kirschenman's published degree-ten truncation certificate, not a new SDP or new extremal family. The gain comes from transferring its strict spare budget to a slightly larger radius.

## Complete mathematical transfer

For a Schur function \(f\), rotate its value at zero to \(a\in[0,1]\); if \(a=1\) it is constant. Otherwise \(H=(1-f)/(1-a)\) has positive real part, \(H(0)=1\). Write \(H_n\) for its homogeneous degree-\(n\) component and \(A_n=\|H_n\|_1\) for the sum of absolute coefficients. The Schur coefficient sum is
\[
a+(1-a)\sum_{n\ge1} A_n r^n.
\]
It suffices to prove the sum is at most one for every normalized positive-real \(H\).

### Replayed degree-ten certificate

Let \(r_0=4192/13843\) and \(B=140734806867031/140737488355328\). Kirschenman's rational certificate proves \(\sum_{n=1}^{10} A_n r_0^n\le B\). For completeness, its mathematical transfer is as follows. By the bidisc Agler decomposition, applied to \((H-1)/(H+1)\) and rescaled, there are positive analytic/anti-analytic kernels \(\Gamma_i\) such that
\[
H(z)+\overline{H(w)}=\sum_{i=1}^2(1-z_i\bar w_i)\Gamma_i(z,w).
\]
Their truncated coefficient matrices \(G_i\succeq0\) on monomials \(I=\{(u,v):u+v\le10\}\) are positive by integration against finite Fourier polynomials on a smaller torus. If \(J_i\) is truncated multiplication by \(z_i\), coefficient comparison gives \(E=\sum_i(G_i-J_iG_iJ_i^*)\), whose constant entry is 2, first column away from zero consists of the coefficients of \(H\), and remaining interior entries vanish.

Define \(D_i(Z)=J_i^*ZJ_i-Z\). With \(Z\) Hermitian, constant entry \(-B/2\), and first column away from zero \(\lambda_\alpha/2\), trace duality gives
\[
\sum_{\alpha\ne0}\operatorname{Re}(\overline{\lambda_\alpha}H_\alpha)-B
=-\sum_i\operatorname{tr}(D_i(Z)G_i)\le0
\]
whenever the two \(D_i(Z)\) are positive semidefinite. Rotate the two variables independently to make both linear coefficients nonnegative. The certificate gives a base \(Z_0\) with the stipulated constant and linear border and matrices \(Z_m\) with first column \(e_m/2\) and first row zero for every degree-\(\ge2\) monomial \(m\). All other entries are in the pinned source.

For \(c_m=r_0^{|m|}\), the certificate's real symmetric block matrices
\[
\begin{pmatrix}P_{mi}&c_mD_i(Z_m)\\c_mD_i(Z_m)^*&Q_{mi}\end{pmatrix}
\quad\text{and}\quad
D_i(Z_0)-\sum_m(P_{mi}+Q_{mi})
\]
are positive definite. Compression of each block to \((x,u_m x)\), for \(|u_m|=1\), and addition of the main matrix proves \(D_i(Z)\succeq0\) for \(Z=Z_0+\sum_m c_m(u_mZ_m+\bar u_m Z_m^*)\). Choose each \(u_m\) to have the phase of the corresponding coefficient. This yields exactly the claimed truncation inequality; no optimization solver assumption is needed.

We independently retrieved the full original 12,513,182-byte expanded JSON and recomputed its SHA-256. Our separately implemented directed integer LDL replay checked every input integer, matrix shape, relevant border, symmetry and swap relation. It then certified every pivot in 63 matrices of dimension 132 and one matrix of dimension 66. Exact monomial-swap congruence maps these matrices bijectively to the other 63 cubes and second main matrix, so all 126 cubes and 2 mains are covered. The replay is enclosed on the integer grid \(2^{-256}\): for each update with centers \(a,b,p\), errors \(f,g,e\) and integer quotient \(q=\operatorname{trunc}(ab/p)\), the error is bounded by
\[
\left\lceil\frac{|ab-qp|+|a|g+|b|f+fg+|q|e}{p-e}\right\rceil.
\]
Every pivot satisfies \(p-e>0\). All chunks and four rejected mutation controls are supplied. This is an independent implementation within the author research team, not outside-party review.

### Weighted radius extension

For each torus point \(\zeta\), the positive-real slice \(H(t\zeta)\) has each nonconstant coefficient of modulus at most 2 (Fourier coefficient of its positive real part). Hence \(\|H_n\|_\infty\le2\). If \(H_n(x,1)=\sum_{j=0}^n a_j x^j\), choose a unit complex \(v\) making \(a_0\) and \(a_n v^n\) have the same phase. Discrete Parseval on \(v\) times the \(n\)-th roots of unity gives \((|a_0|+|a_n|)^2+\sum_{j=1}^{n-1}|a_j|^2\le4\). Cauchy–Schwarz on these \(n\) magnitudes yields \(A_n\le2\sqrt n\), also when an endpoint vanishes.

For \(r\ge r_0\), \(t=r/r_0\), the exact weighted decomposition and this coefficient bound give
\[
\sum_{n=1}^{10}A_n r^n
\le tB+2\sum_{n=2}^{10}(t^n-t)\sqrt n\,r_0^n.
\]
The remaining tail is bounded by
\[
2\sum_{n=11}^{51}\sqrt n\,r^n+
\frac{2r^{52}(53-52r)}{(1-r)^2},
\]
using \(\sqrt n\le n+1\) for the infinite remainder. Our independent rational computation rounds each square root upwards on scale \(10^{60}\). At the proposed exact radius, the sum of the upper bounds is strictly below one: its certified slack is between \(108174220694815392/10^{30}\) and \(108174220694815393/10^{30}\). These two endpoints enclose the slack of the rational upper-bound computation, not the unknown true extremal slack. The higher radius \(302824534796/10^{12}\) fails this budget test, as does increasing \(B\) by \(10^{-10}\); neither control disproves the Bohr property at another radius. This proves the theorem for every Schur function.

## Reproduction

The original certificate is not redistributed; obtain it directly from [Kirschenman's pinned source](https://github.com/willk30/optimization-certificates/tree/c1ead4cfdde623a57d3a60f8b8abe56337095927/c59-bohr-lower), specifically:
https://raw.githubusercontent.com/willk30/optimization-certificates/c1ead4cfdde623a57d3a60f8b8abe56337095927/c59-bohr-lower/results/k10_4192-13843from9.json

SHA-256: 14c7022055fd112a59956d3bcee7db0478631e3667b594b3d3105ffbcc2b27c4. Git blob: 6146bf93d886915f436cd1d47746cba722d50b74. Save it as certificate.json. Then run (Node.js, standard library only):

    node independent_ldl.cjs certificate.json
    node independent_scalar.cjs
    node negative_controls.cjs independent_ldl.cjs certificate.json

The matrix verifier's expected hash is hardcoded. The controls-only wrapper modifies the verifier in memory solely to test corrupted structures after the original hash check; it is not the proof verifier. Recorded results are in the JSON files. No upstream source matrices or verifier code are copied here.

## Attribution and status

The degree-ten matrices and truncation bound are Kirschenman's, extending Bassem Abi-Farah's approach. The weighted extension is the contribution here. The Agler decomposition is a classical theorem; see Greg Knese, *Kernel decompositions for Schur functions on the polydisk*, Complex Anal. Oper. Theory 5 (2011), 1093–1111, DOI 10.1007/s11785-010-0048-7, and Kirschenman's original proof for the matrix-cube and Newman-tail method. Current comparator: https://github.com/teorth/optimizationproblems/blob/1686a73630ff757b39226edf74e0660ac308399f/constants/59a.md .

This is an author-side reproducible exact computational proof, not a conditional numeric candidate. No claim-specific native falsIF.ai run, Governor scientific release, full Lean kernel certification or independent external replay has been obtained; those are separate outstanding obligations. Retain the catalogue asterisk. No claim of the exact Bohr radius or of a new extremal family.
