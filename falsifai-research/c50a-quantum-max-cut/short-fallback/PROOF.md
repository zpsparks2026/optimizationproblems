# Shorter competitive fallback certificate — 2026-12-11

Zach Sparks, falsIF.ai; GPT-6.2 author-side derivation and exact replay. This is a weaker, more easily checked route to a proposed general weighted-graph bound of 62319/100000. It does not supersede the public 62569/100000 candidate or count as a separate record. No new native receipt or independent verification.

## Scope and exact argument

Use the physical monogamy constraints, commuting circuit, Gaussian correlation and finite implementation proof in the original [manuscript](https://github.com/zpsparks2026/optimizationproblems/blob/f9ef7941fdc6dee007e65bfbf2b5f156d0ab0f24/falsifai-research/c50a-quantum-max-cut/PROOF.md), sections 2–6. We inherit Eriksson's oblate tangent frame and commuting circuit (AIRR v2, December 10, 2026, https://airr.science/papers/ARR-2026-3WBG0NNYEG9FT9TJ/versions/v2/). The full mathematical transfer is a dependency, not asserted by a numerical test. No external implementation redistributed. The following replaces the 12-coefficient scalar certificate with a standalone 7-coefficient check using coarse rational enclosures and degree-18 polynomial.

For x>=0, the nonnegative Hermite coefficients give lower polynomials
U=(84377 x+8664 x^3+2827 x^5)/100000,
T=(72049+13559 x^2)/100000,
R=(78539 x+9817 x^3)/100000.
The script recomputes all seven coefficient lower enclosures, using the original manuscript's Cartesian Hermite moments, beta factors and Machin pi bracket, but only 32 positive binomial terms (remainder <= (51/100)^32/(1-51/100)), 12 and 6 arctangent terms, rather than the full precision original. The source adapts our own qmc_coeff.py at public e44884543186df41489ef8dad97a0a07e0fc9271; no external source copied. Every decision uses Fraction.

Let lambda=31/500, t=sqrt((3x-1)/2), y=lambda t^2, x=(1+2t^2)/3, A=93988/100000, B=35213/100000. Exact Taylor bounds give A<=exp(-lambda), B^2<=2lambda. The inequality 1-exp(-2y)>=2y(1-y/2)^2 follows from the fourth even Taylor bound by subtracting: difference is 2y^3(5/12-y/3)>=0. Therefore C0=A(1+y+y^2/2) and S0=B t(1-y/2) are lower bounds on exp(-lambda(1-z)) and sqrt(1-exp(-2lambda z)), respectively, z=t^2. On x>=1/3 the required numerator less alpha(1+3x), alpha=779/1250, is bounded below by
P(t)=1+C0^2 U(x)+C0 S0(T(x)+R(x))-2alpha(1+t^2).
The four cells [0,1/4],[1/4,1/2],[1/2,3/4],[3/4,1] cover [0,1]. All 76 degree-18 Bernstein coefficients are strictly positive, as checked by exact binomial substitution; minima rounded DOWN to units 10^-9 are 4992363, 30425650, 983250, 210834. Since basis functions are nonnegative and sum to one, positivity is universal. The six other-region endpoint/monotonicity inequalities in manuscript section 5 remain strictly positive (the derivative uses nonnegative coefficients of total sum <=1). Thus E H_ideal>=alpha L on every feasible SDP point, then by section 6 finite algorithm E H>=alpha OPT-11/10^7 in weight-normalized energy. Since OPT>=1/2 when nonzero, target 62319/100000 has remaining normalized margin 39/10^7. Zero H trivial. All weights nonnegative rational; unweighted catalogue included.

This fallback exceeds Eriksson's reported general endpoint 15539/25000 by 163/100000, and the reported sufficient-envelope infimum 0.62157292 by more than 0.0016; it is weaker than our existing candidate. The current catalogue as of Dec 11 remains 0.61480*. Triangle-free 0.62568 is a different scope. No comparison to unknown actual worst-case ratio.

## Reproduction and limitations

Run python3 verify.py, compare RESULT.json. Local execution used CPython and stdlib exact Fraction. Source raw SHA256 fd83cbb744b5b209779d7d449f9977987124fad6cf5efd4c684005d04660ba4d; output SHA256 ee31695d75abe4dc325080018d0e0123e7ad1cc4e5826fb4d947a0e67e01f870. The two negative controls at 0.624 ideal and dropping U5 fail Bernstein sufficiency, not necessarily the underlying algorithm. Earlier discovery with six retained coefficients did not yield a positive certificate in the searched degree/cell family; this is not a global impossibility.

A eligibility: conventional author-side mathematical argument and exact computation, dependent on the already public original proof; 0.62569 is still the preferred single catalogue row. Actual human-contributor verification of all AI-generated facts and references is required by upstream CONTRIBUTING.md, including for this fallback. No full Lean proof, human verification, independent referee, Governor release or candidate-specific native receipt. Do not submit a duplicate weaker row; use this as a review aid if the stronger scalar certificate is the actual reviewer obstacle. No additional owner authorization required. Preserve the upstream competing PR #667 and its attribution.
