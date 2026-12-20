# Bidisc Bohr radius: an exact scalar refinement of Tiruviluamala's degree-20 certificate

20 December 2026. Zach Sparks (falsIF.ai); mathematical audit and computational replay assisted by GPT-6.2. **Author-side ordinary computational proof; human contributor review, native falsIF.ai claim-specific receipt, formal kernel certificate and independent third-party confirmation are pending.** No Governor release is asserted.

The claim is a refinement of the existing construction of Nakul Tiruviluamala, not a new SDP, new certificate matrix, or new analytic method. With his pinned degree-20 matrix witness and Kirschenman's scalar transfer, we obtain
```
K_2 >= 302825279371436 / 10^15 = 0.302825279371436.
```
This exceeds the explicitly recorded 18 December endpoint 302825279371/10^12 by 436/10^15. No claim of mathematical priority over another unpublished refinement or of a solution of the Bohr-radius problem is made. This is a small additional scalar consequence of the same certificate.

## Source and attribution

All credit for the degree-20 matrix witness belongs to Nakul Tiruviluamala, [Tir2026-59a-v2](https://github.com/theslyprofessor/opt-certs-2026-12/tree/059163751e408b5b9ebebb0ce750ddda023480d0/C_59a_lb_v2), 18 December 2026. The witness uses the Agler–Herglotz matrix-cube method of Bassem Abi-Farah, Will Kirschenman's degree-10 certificate and rescaling technique, and refinements of G. Du, Reid Ryo Kawane, Devin Wright and Gupta. See the [catalogue references and definitions](https://github.com/teorth/optimizationproblems/blob/e6b350fc6c071aba2dac7634c6885232d4726c52/constants/59a.md).

The original compressed witness is **not redistributed** here. Retrieve it from the original pinned source only if permitted:
```
https://github.com/theslyprofessor/opt-certs-2026-12/blob/059163751e408b5b9ebebb0ce750ddda023480d0/C_59a_lb_v2/cert_c59a_lb_v2.json.gz
Git blob: 685387d2da9be6a61f5ad2e75555a4d4274b4161
SHA-256: 375c112bce79bffb876776064887a8997c7ba43f615ac5ba297b8d9775796c2f
```
No source LICENSE file was found at the pinned root; this repository supplies original audit code and mathematical derivation only, not the upstream data or verifier.

## Analytic and finite-computational proof

Let f be Schur on the unit bidisc; rotate so a=f(0) is real nonnegative. The constant case a=1 is immediate. For a<1, H=(1-f)/(1-a) is holomorphic, has positive real part and H(0)=1. Rotate each coordinate to make the two degree-one coefficients nonnegative, without changing any absolute coefficient value. Let A_n be the sum of moduli of the homogeneous coefficients of degree n. The Bohr sum is a+(1-a) times the sum of A_n s^n for n>=1. More precisely it equals a+(1-a)*sum_{n>=1} A_n s^n. It suffices that the latter sum is at most 1.

For normalized positive-real H, its homogeneous polynomial H_n has modulus <=2 on the unit torus by the one-variable Caratheodory coefficient theorem applied to H(tz) for torus directions z. For n>=1, write H_n(z,1) as a polynomial of degree at most n; rotate the phase of z so its first and last coefficients align (if either vanishes, any phase suffices). Sample at n-th roots of unity after this phase rotation. The endpoint coefficients combine, without loss of their summed moduli. Discrete Parseval bounds the squared moduli of the resulting n coefficients by 4. Cauchy–Schwarz yields A_n <= 2 sqrt(n). This is the Newman homogeneous coefficient estimate used in the cited work.

Let I be the monomials of total degree <=20, N=231, and J_i the truncated shift increasing coordinate i. Apply Agler's bidisc decomposition to the Schur function (H-1)/(H+1) (Agler/Ando theorem). Multiplication of the two positive kernels by (H(z)+1)(overline{H(w)}+1)/2 gives positive kernels for H(z)+overline{H(w)}. Their finite coefficient matrices G_i on I are positive semidefinite. Hence the coefficient matrix E of H(z)+overline{H(w)} on I satisfies E=sum_i(G_i-J_i G_i J_i^*). E has top-left entry 2 and otherwise only its first row and column may be nonzero. For a Hermitian dual matrix Z, set D_i(Z)=J_i^* Z J_i-Z. If both D_i(Z) are PSD, trace(Z E)=-sum_i trace(D_i(Z) G_i)<=0. With Z_{00}=-B/2 and Z_{m0}=lambda_m/2, this gives Re sum_{m!=0} lambda_m overline{H_m} <= B.

The frozen witness has r0=6056505587/20000000000 and B=4503599626089511/2^52. Its base matrix Z0 has those prescribed border entries (lambda at degree one =r0), and for each monomial m of degree >=2 it has a matrix Z_m whose first column equals e_m/2 and whose first row is zero. For phases u_m of modulus one use
Z(u)=Z0+sum_m r0^deg(m) (u_m Z_m+conjugate(u_m) Z_m^*).
The support of D_1(Z_m) is certified on the stored R_m x C_m. Each stored symmetric block with diagonal P_m,Q_m and off-diagonal D_1(Z_m)|_(R_m x C_m) is positive definite. Restricting the quadratic form to vectors supported on these coordinate sets, with one vector multiplied by u_m, proves
u_m D_1(Z_m)+conjugate(u_m)D_1(Z_m)^* >= -(embed(P_m)+embed(Q_m)).
The weights w_d=ceil(2^80 r0^d)/2^80 majorize r0^d, and P_m,Q_m are positive. The main LMI D_1(Z0)-sum_m w_deg(m)(embed(P_m)+embed(Q_m)) is positive definite. Exact swap symmetry transfers the inequalities to D_2. Thus both D_i(Z(u)) are PSD for all phases. Choose each u_m to align the corresponding coefficient H_m. Weak duality proves sum_{n=1}^{20} A_n r0^n <= B for every H in the stated class.

All these finite matrix conditions were checked from the pinned source, not merely inferred from the upstream displayed number. The included replay directly reconstructs both the shift differences and every implicit support cell; the positive-definiteness witness for each symmetric integer matrix A is the strict diagonal dominance of
R=2^(2t) Lambda A Lambda - 2^sh L L^T,
with Lambda=diag(2^k_i) positive and L integer lower triangular. Symmetric strict diagonal dominance with positive diagonal gives R positive definite (Gershgorin); the second term is PSD, hence A is positive definite. The common scale factors used in the reconstruction are positive integers. All 228 cube blocks and the main matrix passed.

For s>=r0, the identity s^n=(s/r0)r0^n+(s^n-s r0^(n-1)) gives the scalar bound
```
U(s) = (s/r0) B
     + sum_{n=2..20} 2 sqrt(n) (s^n-s*r0^(n-1))
     + sum_{n=21..60} 2 sqrt(n) s^n
     + s^61 (62-61*s)/(1-s)^2 .
```
All differences are nonnegative; the last expression is the sum of (n+1)s^n for n>=61, majorizing the remaining Newman tail by 2sqrt(n)<=n+1. Replace each sqrt(n) by (isqrt(n*10^90)+1)/10^45. The supplied Fraction script computes this rational upper bound and proves U(302825279371436/10^15)<1 by exact sign. Its slack is approximately 3.51608692950215e-15. At the next 10^-15 grid point the conservative budget exceeds 1 (a negative control on this proof, not a disproof of the Bohr property). It follows from the Bohr-sum reduction that K_2 is at least the stated radius.

## Reproduction

Use Python 3 and Node.js (standard libraries only), from this directory:
```sh
node replay-59a-matrices.cjs /lawful/path/to/cert_c59a_lb_v2.json.gz
python3 scalar-rescale.py
```
The exact checker functions ran against the original compressed bytes recovered by the GitHub connector; SHA-256 and gzip CRC matched. The Node wrapper uses equivalent standard-library decompression and hashing for reproduction. See matrix-replay.json for the recorded actual execution. The Fraction scalar check was run locally on 20 December 2026. Matrix replay: 228 cube blocks, one main LMI, 8,092 residual rows and 12,166,308 full support cells; all three planted errors (omitted cube, broken swap, corrupted Gram witness) rejected. The original source bytes are not in this repository.

The calculations are author-side GPT-assisted exact evidence; no independent human review, Lean certification, or native falsIF.ai execution of this new scalar endpoint is claimed. The catalogue marker must remain until a qualifying second-party check is accepted by its maintainers. The new explicit number must not be credited as a new degree-20 matrix construction.
