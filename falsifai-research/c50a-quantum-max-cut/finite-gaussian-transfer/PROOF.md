# Finite-projection Gaussian transfer for the frozen 0.62569 proposal

Zach Sparks, falsIF.ai; GPT-6.2 author-side proof audit, 2026-12-11. This supplement removes dependence on completeness of the infinite Hermite expansion in the published conventional proof. It is not a new endpoint, external independent verification, or native receipt.

## 1. Finite Hermite projection suffices for all negative-correlation rounding bounds

Let X,Y be standard d-dimensional jointly Gaussian vectors with cross covariance s I, with 0<=s<=1. For any vector-valued L2 function r, use independent standard Gaussians Z,A,B and the coupling X=sqrt(s) Z+sqrt(1-s) A, Y=sqrt(s) Z+sqrt(1-s) B. This has exactly the specified joint Gaussian law (including degenerate endpoints). Conditional independence and Jensen give

E[r(X) dot r(Y)] = E[ || E[r(X)|Z] ||^2 ] >= 0.

The identity is valid by square integrability and conditional Cauchy-Schwarz. In particular it is not inferred from positive values on a grid.

Write He_a for the product probabilists' Hermite polynomials, with E[He_a(X)He_b(X)]=1_{a=b} a!. The latter follows by equating coefficients in E[exp(t dot X-|t|^2/2) exp(u dot X-|u|^2/2)]=exp(t dot u). In the alternative representation Y=s X+sqrt(1-s^2) B, with independent B, the same generating function conditionally gives

E[He_a(Y)|X] = s^{|a|} He_a(X).

The formula is polynomial and holds also at s=0,1 with the convention 0^0=1. Differentiation at zero is justified by the finite Gaussian exponential moments, or by comparing finite Taylor coefficients.

For any finite index set J define p(X)=sum_{a in J} E[f(X)He_a(X)] He_a(X)/a!, and r=f-p. Orthogonality gives E[r He_a]=0 for a in J and the finite Pythagorean identity E||f||^2=E||p||^2+E||r||^2. Conditioning on X gives E[r(X) dot p(Y)]=0; exchangeability gives the other cross term. Consequently, exactly

F_f(s) = E[f(X) dot f(Y)]
       = sum_{a in J} ||E[f(X)He_a(X)]||^2 s^{|a|}/a! + E||E[r(X)|Z]||^2.

This establishes the finite coefficient lower bound and Bessel bound without any assertion that Hermite polynomials form a complete L2 basis, infinite-series convergence, or Parseval equality. For the unit oblate and tangent frame functions u, theta, phi in the manuscript, take J all |a|<=7 (the published shorter certificate uses four parity-compatible degrees each). The squared coefficients and certified lower enclosures are the same as before; only their functional-analytic transfer is simplified. Parity kills the other degrees: u and phi are odd, theta even. For negative correlation use (X,-Y) and parity. Simultaneous sign reversal kills the theta/phi cross terms. In particular F_u(x),F_theta(x),F_phi(x)>=0 for x>=0; their finite lower polynomials have nonnegative coefficients summing to <=1. Every use of the degree-7 lower polynomial in the negative-s regions of the existing proof is therefore unchanged, including the derivative bound on x in [0,1/3]. Do not assume residual positivity at negative s directly: r(x)=x gives residual expectation s if J is empty.

## 2. Positive correlations: elementary density bound replaces the infinite Hermite upper bound

The only other place the original proof needs the infinite expansion is F_u(s)<=s for s in [0,1/3]. We can replace it by the weaker but sufficient F_u(s)<=2s, without completeness. Let P_s be the joint law and Q the product independent standard 3D Gaussian law. For s in [0,1/3], P_s has covariance Sigma with eigenvalues 1+s,1-s, each three times. Its likelihood ratio L=dP_s/dQ satisfies

E_Q L^2 = det(Sigma)^(-1) det(2 Sigma^(-1)-I)^(-1/2) = (1-s^2)^(-3).

Indeed both eigenvalues of the second matrix are positive, and their product is 1; the Gaussian integral formula follows by orthogonal diagonalization and the one-dimensional integral. Thus E_Q(L-1)^2=(1-s^2)^(-3)-1. Since u is odd and bounded in norm by 1, E_Q[u(X) dot u(Y)]=0 and Cauchy-Schwarz yields

|F_u(s)| <= sqrt((1-s^2)^(-3)-1) <= 2s.

For t=s^2 in [0,1/9], the last inequality is exact after multiplying by the positive (1-t)^3: (1+4t)(1-t)^3-1=t(1-9t+t^2(11-4t))>=0. The interval restriction matters: at t=1/4 the asserted chi-square upper bound 4t would fail.

## 3. Preserve the same scalar and algorithm endpoints

In the s>=0 region the original numerator lower bound is c2-F_u(s), with c2=exp(-2lambda), lambda=31/500, because ZZ<=1, YY<=1-c2, crossed terms vanish and negative Y coefficient >=-1. Replace it by c2-2s (F_u(s)>=0, or directly bound ZZ F_u(s)<=2s). Since c2>=1-2lambda=219/250, the margin over alpha(1-3s), alpha=6257/10000, is affine with exact positive endpoint margins 2503/10000 at s=0 and 157/750 at s=1/3. This proves the entire positive-correlation region without the stronger prior upper bound. The other regions and the three-cell degree-26 polynomial are unchanged. The universal ideal endpoint 6257/10000 and finite precision buffer to 62569/100000 are unchanged conditional on the previously posted physical, coefficient, optimizer and state-preparation proofs.

This is a conventional finite-dimensional Gaussian integral argument, not a new native proof or a complete Lean theorem. Existing exact coefficient enclosure and Bernstein checks need not be repeated. The accompanying exact integer diagnostic checks the finite conditional Hermite identities through degree 7, the chi-square polynomial identity, endpoint margins and two domain negative controls. The finite checks are not used to replace the arbitrary-function positivity proof or the Gaussian integral.

Sources / inherited construction: original manuscript https://github.com/zpsparks2026/optimizationproblems/tree/22de7823788b3888acc16d55c0f2b505b29dbc1c/falsifai-research/c50a-quantum-max-cut ; shorter polynomial https://github.com/zpsparks2026/optimizationproblems/tree/e44884543186df41489ef8dad97a0a07e0fc9271/falsifai-research/c50a-quantum-max-cut/direct-polynomial ; harmonic coefficient cross-check https://github.com/zpsparks2026/optimizationproblems/tree/12550b3f47717ceaa5fb62f18442e5b0114d2e69/falsifai-research/c50a-quantum-max-cut/harmonic-coefficients ; Eriksson AIRR v2 https://airr.science/papers/ARR-2026-3WBG0NNYEG9FT9TJ/versions/v2/ . No third-party source redistributed. The catalogue is still 0.61480* and general rival PR #667 is open at 0.62156; no new endpoint or independent verification claimed. Catalogue requires actual human contributor verification, not just an asterisk; existing review index remains the priority. Native S192 profile qualification is historical, no new independently admitted candidate execution here.
