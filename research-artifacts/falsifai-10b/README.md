# Conditional research note: a source-linked complex Grothendieck lower-bound candidate

**Zach Sparks — falsIF.ai — 2026-12-10.** AI-assisted mathematical and computational work with GPT-6.2. This is a research note and review packet, **not a new catalogue record, accepted theorem, independently verified numerical result, or Lean/native falsIF.ai certification**. The proposed strict bound is

\[
K_G^{\mathbb C}>4378/3125=1.400960.
\]

The new rational component replay passes. The complete composed upstream-price/Wick replay has not yet been executed by us, and independent reproduction of the inherited physical price certificates is incomplete. The conditional implication below states precisely what that dependency would establish. Do not cite this note as an unconditional improvement.

## Attribution and reproducibility

We extend the scalar Gaussian phase/price approach of the authors of [arXiv:2609.25462](https://arxiv.org/abs/2609.25462) and Ali Uyar's [Round 3 report](https://aliuyar.dev/math/haagerup-complex-grothendieck-disproof/) ([DOI 10.5281/zenodo.24869134](https://doi.org/10.5281/zenodo.24869134)). Uyar reports a lower bound of 1.400950 by exact external arithmetic; the separate Lean result for the upper bound is not a verification of that lower bound. The [Tao catalogue #10b](https://teorth.github.io/optimizationproblems/constants/10b.html) listed a starred 1.4 lower bound at the time of this note. Our proposed lower endpoint exceeds Uyar's reported decimal by exactly 1/100000. This comparison is not a novelty or priority claim. The original price profiles, matrices, recipes, inherited polynomials, cumulant identities and the scalar-to-matrix approach are credited to the original authors, not claimed as ours.

Obtain the original source at [Uyar's pinned verifier](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/verify_r3.py), commit f1705f2ac851a82d3098014261ec5cca8ad899a8, Git blob 7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc, SHA256 c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2. Compare its [report](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/R3_REPORT.md), §5, and [license](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/LICENSE). Earlier source [HJN repository](https://github.com/sheilman77/grothendieck_cx/tree/7139f4cb8d0f30c2eb4c1267c46732a9d5229c3f) is referenced, not redistributed. No explicit license for the inherited HJN repository was identified; this packet includes no copied upstream raw price tables, recipes, original polynomial tuples or upstream verifier. Fetch those from the authors' own repositories. The package contains our own exact checker implementations, added polynomial coefficients, derived covering witness and result metadata only.

Requirements: Python 3.10+ with SymPy, Node.js with BigInt, a C++17 compiler, writable directory containing the pinned source. Inspect code before execution; no network access is needed during verification. Run:

    node verify_new.mjs /path/to/verify_r3.py
    python3 moment_transfer.py
    python3 verify_all.py /path/to/verify_r3.py

The first command checks the new rational covering and selected polynomial majorants against the exact upstream bytes, but does not evaluate the inherited Gaussian prices. The second checks the refined moment constants and algebraic identities. The third invokes both, then runs the original pinned Wick and price verifiers; assertions must be enabled. Only a successful third command establishes a full composed numerical replay; it does not itself certify all analytic steps in a proof kernel. The upstream report describes its own successful complete replay; we do not claim to have reproduced that run. The composed Python/C++ command is supplied but not yet end-to-end tested here.

## Mathematical implication and scope

Let P and Q denote the orthogonal projections onto the complex Gaussian Hermite bidegrees (1,0) and (2,1), respectively, in arbitrary finite complex dimension. Use standard proper complex Gaussians with unit second moment. Put e=3707/5000 and T=P-eQ. We seek a uniform upper bound on the scalar quantity v=sup Re E(conj(f)Tg) over all dimensions and measurable unit-modulus f,g. This is a lower-bound route for the *complex* Grothendieck constant (not the real constant or a fixed-rank constant). Rotation of a scalar phase makes the absolute objective real and nonnegative.

Two alternating pointwise phase maximizations do not decrease a positive objective and give charge-one phases, since nonzero polynomials in the range of T have Gaussian-null zero sets. Zero-objective cases are harmless. Write h=(f+g)/2 and k=(f-g)/2, so |h|²+|k|²=1. Choose a unitary Gaussian coordinate z with Ph=t z, including an arbitrary coordinate if t=0. Write w for the other coordinates and H=z(|z|²-2)/sqrt(2), a normalized Q element. Put b=-Re E(conj(H)h), c1(w)=E_z k, r=||Q_w c1||₂. Here t≤E|z|=sqrt(pi)/2. Self-adjointness gives
\[
S_e=t^2-e\|Qh\|^2+e\|Qk\|^2-\|Pk\|^2 .
\]
For r>0 use Y=|Q_w c1|/r and x²=E Y⁴-2; for r=0 use x=0 and set all r-dependent moments to zero in the inequalities. These variables are shared across all profiles.

### Refined dimension-uniform moment constants

For any normalized complex Wick cubic q of bidegree (2,1), Y=|q|, the source's connected Wick expansion and tensor contraction estimates imply E Y²=1, 0≤x²≤60, and
\[
E Y^6\le 6+9x^2+c x^3,\quad c=49.42288923 .
\]
For clarity, the inherited estimate uses X=sqrt(2) Re q=I_3(f), 6||f||²=1, flattening F, G=F^TF, S=sym₄(FF^T), s=||G||², h₄=||S||², D=FG, U=SF, B₀=||F^T vec(G)||² and A₀=sum f_abc f_dec G_ad G_be. The connected Wick identities checked by the pinned cubic_check are κ₄=1296s+1944h₄ and
\[
\kappa_6/46656=(135/2)\operatorname{tr}S^3-20\|D\|^2+(45/2)B_0+(165/2)\langle D,U\rangle+45\|U\|^2+45 A_0.
\]
Here h₄≤s, ||F||op²≤sqrt(s), ||D||²,B₀≤s^(3/2), tr S³≤h₄^(3/2), ||U||²≤h₄ sqrt(s), A₀≤||D||² (diagonalize G and apply 2ab≤a²+b²). Cauchy–Schwarz bounds the mixed term. For y=sqrt(h₄/s) in [0,1], the ratio κ₆/κ₄^(3/2) is at most
\[
\frac{95/2+(165/2)y+45y^2+(135/2)y^3}{(1+3y^2/2)^{3/2}}.
\]
Circular symmetry gives κ₄=3x²/2 and κ₆=5(EY⁶-6-9x²)/2. Since s≤(tr G)²=1/36, x²≤60. Our exact polynomial check certifies that c²(1+3y²/2)³-(27/50)(95/2+(165/2)y+45y²+(135/2)y³)² is positive on [0,1]. The moment check includes Bernstein subdivision and a Sturm root count; the next smaller decimal c is rejected at an explicit rational y. These computations use the inherited Wick identities, not a new independent proof of every Gaussian contraction.

Set m=2+x², n=6+9x²+c x³, D₀=m-1, V=n-m², d=sqrt(V/D₀), a=sqrt((n-m)/D₀+2d). The nonnegative polynomial (Y²-aY+d)²((Y+a)²+d) has only one odd term, -2a³dY. Taking expectations with E Y²=1, E Y⁴=m, E Y⁶≤n yields E Y≤(1+d)/a. This follows by expanding the polynomial and substituting the definitions; the exact identity is in moment_transfer.py.

Let rho=0.97745823 and L=(rho²m-1)D₀-(1-rho²)V. The same exact checker verifies V>0, L>0, and L²-4(1-rho²)²VD₀>0 throughout [0,31/4], which contains [0,sqrt(60)]. These inequalities imply (1+d)/a<rho by squaring with the stated positive sign conditions. Hence E Y≤rho. By Hilbert-space duality ||Qu||₂≤rho for |u|≤1, and r≤rho. The corresponding red test for rho reduced by 10^-8 is an obstruction for this moment-only inequality, not a counterexample to a true Gaussian cubic.

### Conditional profile price lemma

We use the exact price-node claim from the pinned upstream source: for each of its 28 retained profiles, with original penalty e_i=e or e₀=37/50, slopes ell,beta and delta>0, the corresponding one-coordinate supremum Psi_i(s) is no larger than the supplied rational node cap plus epsilon=10^-7. The entire claim comprises 1,116 physical integrations and 3,173 profile-node Schur checks. This is the outstanding source-linked numerical dependency.

To state the analytic meaning: A=|z|²-1, B=z²/sqrt(2), c_V=E_z(conj(V)k), xi=(c1,c_A,conj(c_B)), zeta=(c_z,c_H). The source matrices E,R satisfy
\[
E\succeq 0,\ E\succeq\mathrm{diag}(-1,e_i,e_i),\ E\succeq\mathrm{diag}(e_i-\delta,0,0),\quad
R\succeq0,\ R\succeq\mathrm{diag}(-1,e_i),\ R\succeq\mathrm{diag}(e_i,0).
\]
Orthogonality of the Hermite bidegrees gives e_i||Qk||²-||Pk||²≤E_w Ecal+delta r², where Ecal=xi*E xi+zeta*R zeta+e_i|c_conj(z)|². Indeed the z-coordinate factors of Q are 1,A,B,z,H,conj(z), with residual degrees (2,1),(1,0),(0,1),(1,1),(0,0),(2,0), respectively; P uses factors 1,z with residual degrees (1,0),(0,0). The conjugation of the B coefficient places it in the correct residual charge. These gates are also checked in the supplied new majorant verifier.

Put L_i(z)=ell z+beta z(|z|²-2). Define Psi_i(s)=2beta²/e_i plus the supremum of Ecal+2Re E_z(conj(L_i)h+s k) over one-coordinate measurable phase pairs. It is convex and 2-Lipschitz as a supremum of affine functions of real s with slopes at most 2. Rotational covariance makes the complex s version depend only on its modulus: under z-rotation with simultaneous rotation of h,k, the first block xi transforms by a common phase, the second block is fixed, and |c_conj(z)|² and the L_i pairing are invariant. Since delta r² can be written as 2Re E_w(conj(delta Q_wc1)c1)-delta r², completing the square in b yields
\[
S_{e_i}\le t^2-2\ell t+C-e_i(b-\sqrt2\beta/e_i)^2,\qquad
C=E\Psi_i(\delta rY)-\delta r^2.
\]
For r=0 the argument is simply zero.

The source's numerical prices bound this supremum by completing a different quadratic. In the real basis (1,A,B,i,iA,-iB,z,H,iz,iH,conj(z),i conj(z)), let M=diag(E,E,R,R,e_i I₂). The Ecal quadratic equals sup_v(2v·K-vᵀ M^-1 v). Maximizing over the two unit phases gives |s+Bcal v+L_i|+|s+Bcal v-L_i|. For positive price w, |u|≤(w+|u|²/w)/2. Applying this separately to the two terms reduces the desired bound to a positive-semidefinite augmented Schur matrix. The pinned price verifier computes rational enclosures of Gaussian polar-cell integrals (including radial tails), removes row-sum interval error from the diagonal and checks positive definiteness by integer elimination. Extra profiles reuse only physical integration recipes and undergo their own rescaling and Schur checks. This note does not supply new raw integration evidence in place of the upstream checker.

Convex chords and the slope-two affine tail therefore majorize Psi_i with epsilon. Each selected even polynomial p(s)=a₀+a₂s²+a₄s⁴+a₆s⁶, a₆≥0, is proved above the chords of the *un-inflated* node caps and the affine tail. Thus
\[
C\le a_0+\epsilon+(a_2\delta^2-\delta)r^2
+a_4\delta^4(2+x^2)r^4+a_6\delta^6(6+9x^2+cx^3)r^6 .
\]
The quartic moment is exact, irrespective of its coefficient sign; the sixth coefficient is nonnegative. No omission or double charging of epsilon is permitted.

### Stronger transfer and covering certificate

Let Delta=e-e₀. Orthogonality gives ||h||²≥t²+b² and ||Qh||²≥b², so
\[
S_e-S_{e_0}=\Delta(\|Qk\|^2-\|Qh\|^2)\le\Delta(1-t^2-2b^2).
\]
Consequently each old profile has upper quadratic (1-Delta)t²-2ell t+C+Delta-(e₀+2Delta)b²+2sqrt(2)beta b-2beta²/e₀. Each new profile has the same form with t² coefficient 1, no Delta constant, and b² coefficient -e. The elementary profile is t²+e rho²-e b².

For a convex mixture of two profile inequalities, write A_i for the positive coefficient in front of -b² and E_i for the original penalty in the constant -2beta_i²/E_i. Maximizing over b adds
\[
2(\textstyle\sum w_i\beta_i)^2/(\sum w_i A_i)-2\sum w_i\beta_i^2/E_i
\]
to the mixed t-dependent bound. This preserves the sharper old-profile square and avoids reducing all new profiles to the old penalty.

The supplied rational certificate tiles the domain of (r,x) by 135 rectangles, with r upper endpoint rounded outward from rho and x upper endpoint 31/4. In each rectangle, select polynomial majorants and rational caps. For fixed r, the moment polynomial has x-dependence Bx²+Cx³ with C≥0, whose maximum on a nonnegative interval is at an endpoint. For each x endpoint, the expression is cubic in r²; check both endpoints and the algebraic interior local maximum if present. The rectangle checker also checks a sweep for no gaps or overlaps. For each rectangle, a sequence of rational weighted profiles covers 0≤t≤.886227 (sqrt(pi)/2 is below this by pi<355/113). The mixed upper quadratic is convex in t, so its endpoints bound the entire segment. Each endpoint is strictly below 3125/4378. The smallest exact certified slack across this finite covering is
\[
d_*=\frac{445731151101451}{21890000000000000000000000}>0.
\]
Thus **if the inherited price-node and Wick premises hold**, the actual supremum satisfies v≤3125/4378-d_* uniformly in the Gaussian dimension.

### Transfer to the actual finite-matrix constant

Compress T to a finite measurable partition using its indicator functions. The resulting finite matrix has scalar phase objective at most v. The complex Grothendieck inequality bounds any simple unit-vector objective by K_G^C times that scalar objective. Conditional expectations approximate arbitrary bounded vector-valued functions in L² on sufficiently fine finite partitions; values in the unit ball may be padded on the two sides in mutually orthogonal auxiliary directions, preserving cross inner products while becoming unit vectors. Since ||T||op≤1, take the L² limit. In dimension n use the unit-vector function Z/||Z|| and compare with Z/sqrt(n), which T fixes. Their squared L² distance is at most 1/n because E(||Z||²/n-1)²=1/n and (sqrt(u)-1)²≤(u-1)². The vector objective therefore tends to 1 as n→∞. Hence 1≤K_G^C v and the conditional upper bound on v implies K_G^C>4378/3125. This is an existence/approximation proof, not a materialized finite matrix.

## Executed evidence and limitations

The source-byte-bound replay of the new exact components checked 135 rectangles, 2,684 strict chain endpoints, 4,960 cubic endpoint evaluations, 116 interior stationary cases, 420 selected majorants (including ten added polynomials used by the cover), 46,584 chord inequalities, 420 tails and 168 matrix gates. It rejected a source-byte mutation, missing rectangle, altered endpoint and reduced active cap; two further checker controls rejected a corrupt node cap and profile matrix. Four moment-polynomial positivity checks were rerun with exact Bernstein and Sturm methods. A minimal derived witness removes 2,606 unused cap entries without affecting the result. See results.json for scope. These are not new physical Gaussian integration certificates.

Our independent numerical archive still has 223 integrations and 454 price uses outstanding for the retained witness. The original author's report describes successful source replay, but it does not establish a new independent pass here. We have not executed the complete composed verifier and do not represent the analytical and numerical dependency chain as an independently established theorem. No matched full Lean proof, native falsIF.ai receipt or Governor release is claimed. The research note must remain conditional until these unresolved mathematical/computational dependencies are assessed and the appropriate end-to-end replay is completed. This publication is not a catalogue submission or record claim.
