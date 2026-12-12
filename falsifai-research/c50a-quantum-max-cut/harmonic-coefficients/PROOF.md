# Spherical-harmonic cross-check of the Quantum Max-Cut rounding certificate

Zach Sparks / falsIF.ai — 11 December 2026. GPT-6.2 author-side derivation and computation. This is an independent mathematical representation of the twelve Gaussian correlation coefficients used in the posted 0.62569 proposal, not independent human review, a new approximation ratio, or a full native/kernel verification.

## 1. Scope and notation

The original conventional proof and assumptions are at https://github.com/zpsparks2026/optimizationproblems/tree/22de7823788b3888acc16d55c0f2b505b29dbc1c/falsifai-research/c50a-quantum-max-cut . The three-cell scalar certificate requiring precisely these twelve coefficients is at https://github.com/zpsparks2026/optimizationproblems/tree/e44884543186df41489ef8dad97a0a07e0fc9271/falsifai-research/c50a-quantum-max-cut/direct-polynomial . It uses the oblate Gaussian/tangent-frame construction of Lluis Eriksson (https://airr.science/papers/ARR-2026-3WBG0NNYEG9FT9TJ/versions/v2/). No source code from that work is used here.

Write a standard three-dimensional Gaussian as g=r omega, with omega uniform on the sphere and r independent. Let t=r^2/2, so t has density t^(1/2) exp(-t)/Gamma(3/2). For an angular-only vector function f, the coefficient c_f,n of correlation E[f(g) dot f(g')] at s^n is its squared L2 projection norm on total Hermite degree n by the generating-function identity in the original proof. This note computes that norm without enumerating Cartesian Hermite multi-indices.

## 2. Independent radial and spherical decomposition

Use real spherical harmonics Y_l,m orthonormal for probability surface measure, and generalized Laguerre polynomials L_k^(l+1/2). The polynomial functions

    r^l Y_l,m(omega) L_k^(l+1/2)(t),    l+2k=n

give an orthogonal basis of Hermite degree n. Indeed r^l Y_l,m is a homogeneous harmonic polynomial. Angular orthogonality kills other angular degrees; for the same angular degree the radial measure after multiplying by r^(2l) is proportional to t^(l+1/2)exp(-t), so Laguerre orthogonality kills lower radial degrees. The polynomials have degree at most n, are orthogonal to all polynomials of degree below n (using the standard harmonic decomposition of homogeneous polynomials), and their count sum_{l=n,n-2,...}(2l+1)=(n+1)(n+2)/2 equals the dimension of the nth Hermite chaos in three variables. Their squared radial norms are 2^l Gamma(k+l+3/2)/(k! Gamma(3/2)). These facts also follow directly from Laguerre Rodrigues and orthogonality; see DLMF sections 14.30 and 18.3, https://dlmf.nist.gov/14.30 and https://dlmf.nist.gov/18.3 .

The relevant radial integral is

    E[r^l L_k^(l+1/2)(t)]
      = 2^(l/2) Gamma((l+3)/2)/Gamma(3/2) * (l/2)_k/k! .

For example, integrate the Rodrigues formula k times by parts against t^(-l/2) with weight t^(l+1/2)exp(-t); the k derivatives give (-1)^k (l/2)_k t^(-l/2-k), the integration-by-parts sign cancels, and the remaining integral is Gamma((l+3)/2). Boundary terms vanish: at infinity the exponential dominates and at zero the endpoint powers in each intermediate integration are strictly positive. For l=0,k>0 the result is zero. Here (a)_k denotes the rising factorial with (a)_0=1.

Writing A_f,l for the sum of squared sphere projection coefficients of all vector components on harmonics of degree l, the full coefficient is therefore

    c_f,n = sum_{l+2k=n} A_f,l W_l,k,
    W_l,k = Gamma((l+3)/2)^2 * (l/2)_k^2
              / [ Gamma(3/2) Gamma(k+l+3/2) k! ].

All factors are nonnegative. Integer and half-integer Gamma recurrences leave only rational and pi factors. In particular W_0,0=1 and W_0,k=0 for k>0. This derivation is independent of the Cartesian Hermite moment enumeration, although it shares the same underlying Gaussian distribution and standard polynomial identities.

## 3. Exact angular powers

Let v=cos(polar angle), a=azimuth, and D(v)=sqrt(1-51v^2/100). For kappa=7/10 the three functions from the original paper have components

    U=(sqrt(1-v^2) cos a /D, sqrt(1-v^2) sin a /D, kappa v/D)
    T=(kappa v cos a/D, kappa v sin a/D, -sqrt(1-v^2)/D)
    R=(-sin a, cos a, 0).

Write P_l for the Legendre polynomial and P_l^1=-sqrt(1-v^2)P'_l. The only azimuthal modes needed are m=0 and m=1. For a function of the form (b(v)cos a,b(v)sin a,d(v)), the two horizontal projection contributions plus the vertical contribution give

    A_f,l = (2l+1) E_v[d(v)P_l(v)]^2
            + (2l+1)/(l(l+1)) E_v[b(v)P_l^1(v)]^2  (l>=1).

For l=0 omit the second term. The expectation E_v is uniform on [-1,1]. The formula follows since E[P_l^2]=1/(2l+1), E[(P_l^1 cos a)^2]=l(l+1)/(2(2l+1)), and the corresponding inner product has azimuthal factor 1/2. Summing over the two horizontal components cancels the factor 2. The azimuthal function R simply interchanges the two horizontal modes and their signs, leaving the same formula with b=1 and d=0. Since each inner product is squared separately, the overall signs of the vertical and horizontal scalar integrands do not matter.

The resulting angular integrals are only polynomial products of v and (1-v^2)^(h/2), with optional D(v)^(-1). By parity odd integrals vanish; otherwise reduce to J(c,h)=integral_0^1 v^(2c)(1-v^2)^(h/2)dv. Integration by parts gives

    J(0,0)=1; J(0,1)=pi/4;
    J(0,h)=h J(0,h-2)/(h+1);
    J(c,h)=(2c-1) J(c-1,h)/(2c+h+1).

For D^(-1) expand its positive binomial series with eta=51/100. After N=128 terms the omitted integrated tail is bounded by eta^N/(1-eta) because each binomial coefficient divided by 4^j and each J are at most 1. This bound is applied separately before multiplying by signed polynomial coefficients. No numerical quadrature, Monte Carlo or fitted coefficient is used.

## 4. Reproduction and exact results

Run `node verify.cjs` (standard JavaScript BigInt, no dependencies). All intervals are signed integer multiples of 2^-256; multiplication and division take extrema of all endpoint combinations with outward rounding. Pi is enclosed by Machin's formula and alternating-series tails. Legendre polynomials are generated by the three-term recurrence with outward operations. Every comparison uses BigInt, and the output decimals are integer bounds in units of 10^-18. The prior lower coefficients are taken from the pinned direct-polynomial verifier and compared individually against the new lower enclosures, not assumed in the calculation.

All twelve previously published lower coefficients pass. The new method uses 16 distinct angular monomial integrals, 394 cached beta integrals, and 20 distinct radial weights (10 odd and 10 even). The output includes every angular projection and radial weight enclosure. All five controls pass: the first two azimuthal coefficients pi/4 and pi/32, W_0,0=1, W_0,1=0, and rejection of an artificially raised first lower coefficient. The intervals in RESULT.json enclose each coefficient to a single 10^-18 grid cell. The stored results were obtained in GPT's tool execution environment, not native falsIF.ai. This check rebinds the entire twelve-coefficient input of the previously posted three-cell polynomial certificate to an alternative orthogonal-basis derivation; it does not verify all steps of the original approximation algorithm or replace the physical, scalar-region, optimizer, sampling and finite-gate arguments.

## 5. Release status

The frozen proposed general-graph endpoint is 62569/100000. The live catalogue on 11 December lists 0.61480*, and Eriksson's December 10 general-graph working-paper claim of 15539/25000 is still a competing submission (https://github.com/teorth/optimizationproblems/pull/667). The 0.62568 triangle-free claim is not the same scope. This supplement does not announce a new record. It is author-side mathematical evidence only; no independent human review, upstream acceptance, candidate-specific native falsIF.ai receipt, Governor release, or full Lean/kernel verification has been obtained. The catalogue's human contributor review requirement remains in force. The independent admission and qualified executor of the existing native plans are still needed; no new native execution is claimed.
