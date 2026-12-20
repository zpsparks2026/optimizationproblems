# Source-bound global regularity and sign-rounding transfer for the Du kernel

Zach Sparks, falsIF.ai; GPT-6.2 mathematical derivation and exact local arithmetic, December 20, 2026 UTC. **Scoped conventional analytical proof, Category C for the proposed Grothendieck bounds. Not a record submission or native certificate.** The two frozen targets remain 1.77966647401 and 1.7796664744. We prove the structural kernel and angular differentiability premises, not the physical head or numerical derivative cap.

## 1. Pinned data and a strict uniform disk gap

The original profile is G. Du's five-variable rounding kernel at commit ed68015ea7e61bdfcbac35adeb7af9b971d92245, physical Git blob 047483ec8440c8ce7e9f420874a43bdddf065df3:

https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/blob/ed68015ea7e61bdfcbac35adeb7af9b971d92245/upper-bound-exact/certificate/c10a_v2_physical.json

Write P(z)=sum p_j z^j, Q(z)=-z. The exact rational profile check gives sum |p_j|=1, all 81 stored degrees odd (80 nonzero), and, on denominator S=10^12, p_1=A/S, p_3=-B/S, p_11=C/S, with A=905641383092, B=94297926793, C=444480. In particular these three signs cannot all align on the unit circle.

For any real theta put u=exp(2 i theta), x=|u+1|, y=|u^5-1|. The identity for signed unit phasors v_j=sign(p_j)exp(i j theta) is

    1-|P(exp(i theta))|^2 = sum_{j<k} |p_j p_k| |v_j-v_k|^2.

Keep only pairs (1,3) and (1,11). Their distances are x and y. Factorization of u^5-(-1)^5 gives |u^5+1|<=5|u+1|, hence 2<=5x+y. Weighted Cauchy-Schwarz yields

    1-|P(exp(i theta))|^2 >= (AB x^2+AC y^2)/S^2
       >= 4ABC/[S^2(B+25C)] = Delta.

This is a global deterministic inequality, not a grid test. The exact checker establishes Delta > 1-(9999992/10000000)^2, so by the maximum modulus principle,

    sup_{|z|<=1} |P(z)| < rho := 9999992/10000000 = 0.9999992 < 1.

Delta > 1609968210328/10^18. All calculations are rational integer comparisons. An unsupported stronger rho=0.9999991 is rejected by this particular proof, not asserted false. The phase-defect argument does not need panel contractions or any fresh Fourier pair replay. This is a regularity gap, not a sufficiently tight uniform numerical derivative cap.

## 2. Hermite expansion and structural rounding

Use the source's B(x)=ell x+sum beta_j sin(j omega x), U(s)=s+sum a_j sin(2j s), w(X)=U(sum_{i=1}^4 B(X_i)), and f(Y,X)=sgn(Y-w(X)). Each derivative of positive order of w is bounded on R^4 by the ordinary chain rule and the finite harmonic profiles. The function f is odd almost everywhere under the standard five-dimensional Gaussian law and has squared L2 norm one. Its normalized product Hermite coefficients a_{n,m} therefore satisfy sum a_{n,m}^2=1, with a_{n,m}=0 if n+|m| is even.

Set H(z_a,z_b)=sum a_{n,m}^2 z_a^n z_b^{|m|}, and D(z)=(pi/2)H(P(z),-z). Since the sum of the squared coefficients is one and ||P||_1=||Q||_1=1, composition converges absolutely in coefficient l1 (each mode contributes a polynomial with coefficient l1 norm at most one), and uniformly on the closed unit disk. D has real odd Taylor coefficients d_k with sum |d_k| <= pi/2.

For a finite collection of unit vectors u_i and v_j, lift the left vector as the direct sum of sqrt(|p_j|) times its j-th tensor power, and the right vector using the same weights multiplied by sign(p_j). Both lifts are unit vectors, and the cross inner product is exactly P(<u_i,v_j>). Apply one common standard Gaussian in the finite span of these lifts for the Y-coordinate. For each of four independent X-coordinate blocks apply an independent standard Gaussian to the original vectors, negating the right vectors. The resulting X cross-correlations are -<u_i,v_j>. Independence of the five Gaussian blocks holds by construction. The left and right signs produced by f have joint correlation H(P(t),-t)=(2/pi)D(t), by the product Hermite/Mehler identity (valid also at t=+/-1 by degeneracy or continuity). Thus D is a valid scaled sign-correlation kernel for every finite system of unit vectors. No numerical evaluation of the head is needed for this structural theorem. In a one-shot mixture with the previously published odd Gaussian stopping profile, validity is preserved by a shared independent Bernoulli choice.

## 3. Global all-order angular differentiability

We supply an ordinary proof of the existence of the angular fourth derivative and the exact Parseval transfer, without assuming a radial-limit statement or presupposing the numerical panel bounds.

Let h_n=He_n/sqrt(n!) be the normalized probabilists' Hermite basis, phi the standard Gaussian density, and c_n(t)=E[sgn(Y-t)h_n(Y)]. Set g_n(X)=c_n(w(X)). Its product Hermite coefficient at m is a_{n,m}. For j>=1,

    c_n^(j)(t)=(-1)^j 2 phi(t) He_{n+j-1}(t)/sqrt(n!).

This follows by differentiating the Gaussian integral for c_n, then using (phi He_l)'=-phi He_{l+1}. For each fixed n and j, c_n^(j) is bounded; c_n itself is bounded by Cauchy-Schwarz. For fixed integers p,j>=0 and 0<r<1 we claim

    sup_t sum_{n>=0} (n+1)^p r^n |c_n^(j)(t)|^2 < infinity.   (1)

For j=0, Parseval in Y gives sum c_n(t)^2=1, and the scalar factor (n+1)^p r^n is bounded. For j>=1 choose any r<s<1, set m=n+j-1, and use that the ratio

    (n+1)^p (m!/n!) r^n / s^m

is bounded uniformly in n (a fixed polynomial times a decaying geometric sequence). By diagonal Mehler,

    phi(t)^2 sum_{m>=0} s^m He_m(t)^2/m!
      = exp(-t^2/(1+s))/(2 pi sqrt(1-s^2))
      <= 1/(2 pi sqrt(1-s^2)).

Combining the derivative identity and this bound proves (1). No approximation of Mehler or assumption of a finite derivative tail is used.

For each fixed multi-index alpha, all positive-order derivatives of w are bounded. Repeated chain/product rules express partial_X^alpha g_n for |alpha|>0 as a finite sum of c_n^(j)(w(X)), 1<=j<=|alpha|, with uniformly bounded coefficients independent of n. Applying finite-sum Cauchy-Schwarz and (1), then integrating against the probability measure gamma_4, proves

    sum_{n>=0} (n+1)^p r^n ||partial_X^alpha g_n||_2^2 < infinity.   (2)

For alpha=0 the same follows directly from (1). The Gaussian integration by parts identity is legitimate because for fixed n all the derivatives used are bounded and the Hermite polynomials times the Gaussian density vanish at infinity. Iterating it and using Hermite completeness gives

    ||partial_X^alpha g_n||_2^2
       = sum_{m>=alpha} [prod_i m_i!/(m_i-alpha_i)!] a_{n,m}^2.

For q>=0, sum this identity over |alpha|=q with multinomial weights q!/alpha!. The falling-factorial multinomial identity yields

    sum_{|alpha|=q} (q!/alpha!) ||partial_X^alpha g_n||_2^2
       = sum_m |m|^(underline q) a_{n,m}^2.

Consequently for every p,q>=0 and every 0<r<1, (2) implies

    sum_{n>=p, |m|>=q} n^(underline p) r^(n-p)
                  |m|^(underline q) a_{n,m}^2 < infinity.   (3)

Terms of the differentiated series with smaller degrees are zero, not evaluated as negative powers. The factor n^(underline p) r^(n-p) is bounded by r^(-p)(n+1)^p r^n. Since all terms on the right are nonnegative, no conditional rearrangement occurs.

Equation (3) is an absolute uniform majorant for every mixed derivative series of H on |z_a|<=r, |z_b|<=1. Use r=rho from Section 1. For finite rectangular or total-degree Hermite sums H_M, the angular derivatives of H_M(P(exp(i theta)),-exp(i theta)) are finite chain-rule sums of mixed derivative series times bounded jets of the two fixed polynomials. For every finite derivative order, all those sums converge uniformly on theta in [0,2 pi] by (3). Uniform convergence of the functions and derivatives, iterated order by order, proves that D(exp(i theta)) is periodic C-infinity. This argument does not require H to be holomorphic beyond |z_b|=1 and does not infer differentiability from a finite sample. In particular the fourth derivative exists continuously and is in L2. The source's panel channels may be used to bound its modulus, but their numerical validity is a separate task.

## 4. Exact Parseval and final transfer

Because the boundary series is absolutely convergent, its Fourier coefficients are d_k for odd positive k and zero otherwise. Four integrations by parts of the periodic C-infinity function show that the Fourier coefficients of its fourth angular derivative are k^4 d_k. Parseval now gives the identity

    sum_{k odd>=1} k^8 d_k^2
        = (1/(2 pi)) integral_0^(2 pi) |(d/dtheta)^4 D(exp(i theta))|^2 dtheta.

Real coefficients and odd parity give invariance of the squared modulus under theta -> -theta and theta -> theta+pi. Thus the integral can be restricted to the first quadrant with normalization 2/pi. If each of 2048 uniform first-quadrant panels has a proved bound u_m on the modulus, then

    sum k^8 d_k^2 <= (1/2048) sum u_m^2.

For any odd cutoff N, Cauchy-Schwarz gives sum_{odd k>N}|d_k| <= C sqrt(sum_{odd k>N} k^-8) whenever the panel RMS is proved <=C. This proves the analytical implication from a globally valid panel family; it does **not** prove that the archived panel numbers satisfy the required inequalities. The 102 moment enclosures and 890 local Loewner checks are retained, not rerun; actual 2048-panel contraction, cap proof and physical head remain open.

The existing direct mixed-head inequality and tensor-power Grothendieck transfer apply using this structural theorem: for R=(1-p)D+pL and W(R)=r_1-sum_{odd k>=3}|r_k|>0, validity of the sign-correlation kernel and absolute convergence imply K_G^R <= pi/(2W(R)). The numerical record candidates remain conditional until both physical head and numerical panel cap are established. No new digit or claim of novelty for the Gaussian, Hermite, tensor, or Parseval machinery.

## 5. Reproducibility and scope

Source-link the original physical JSON rather than redistributing its arrays. Run:

    node phase_gap.mjs c10a_v2_physical.json

The CLI verifies the original Git blob SHA-1 before parsing. The numerical core was executed in V8 against the exact connector-fetched pinned blob, and six controls rejected: sign reversal, l1 inflation, wrong Q, even degree, changed collective term, and an unsupported stronger gap. See EXACT_RESULT.json. The standalone OS wrapper was not executed in this run; the core does not use approximate real arithmetic. Blob identity was obtained via GitHub, not a separate local hash recomputation. The proof above is a conventional analytical argument, not a Lean theorem, native receipt, Governor release, independently reviewed numerical certificate or catalogue submission. Attribution: Du's profile and proof (https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/blob/ed68015ea7e61bdfcbac35adeb7af9b971d92245/PROOF.md), Ren/Peng and BMMN/Krivine as cited there; Wright's high-cutoff head, Gu and Tiruviluamala's rounding constructions as cited in the parent note. Our scoped contribution is the exact three-phase defect bound and explicit all-order boundary regularity justification for the pinned kernel. No source array or third-party code redistributed.

Parent conditional note: https://github.com/zpsparks2026/optimizationproblems/tree/58391d3ada8daa827a0da825748307175f578bea/research-artifacts/falsifai-10a/oneshot-full-head-20261219 .
Catalogue: https://teorth.github.io/optimizationproblems/constants/10a.html ; Tiruviluamala's starred 1.7796664745 remains the listed comparator (December 18, PR #1217). Neither frozen target is Category A, and no NSF record increment is claimed.
