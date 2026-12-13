# Three-base-integral exact Hermite coefficient recurrence — December 12, 2026

Zach Sparks, falsIF.ai. GPT-6.2 author-side derivation and CPython exact arithmetic. This is an alternative review aid for the unchanged proposed 62569/100000 general weighted Quantum Max-Cut theorem, not a new bound or independent verification. Inherit Lluis Eriksson's oblate Gaussian frame and commuting circuit as credited in the [original manuscript](https://github.com/zpsparks2026/optimizationproblems/blob/aa55de27443cece02055c1c319b74a828cb6213d/falsifai-research/c50a-quantum-max-cut/PROOF.md). This derivation replaces only the angular-integral calculation in the [five-decimal certificate](https://github.com/zpsparks2026/optimizationproblems/blob/87af73d0e33c17566d13b908ed16247fd41ee0ee/falsifai-research/c50a-quantum-max-cut/coarse-certificate/PROOF.md); the operator, arbitrary-n circuit, Gaussian Hermite transfer, Bernstein scalar and finite algorithm arguments remain necessary.

Set eta=51/100 and kappa=7/10. For j>=0 define

I_j = integral_0^1 v^(2j) / sqrt(1-eta*v^2) dv,

C_j = (1/pi) integral_0^1 v^(2j) / sqrt((1-v^2)(1-eta*v^2)) dv.

For j>=1 integrate the derivative of v^(2j-1)*sqrt(1-eta*v^2). The endpoints give kappa, so

2j*eta*I_j = (2j-1)*I_(j-1) - kappa.

For j>=1 integrate the derivative of v^(2j-1)*sqrt((1-v^2)(1-eta*v^2)). The endpoints are both zero, and the numerator of the derivative after using the common square-root denominator is (2j-1)*v^(2j-2)-2j*(1+eta)*v^(2j)+(2j+1)*eta*v^(2j+2). The derivative is integrable at 1; one may integrate up to 1-delta and take delta to zero. Hence

(2j+1)*eta*C_(j+1) = 2j*(1+eta)*C_j - (2j-1)*C_(j-1).

These are exact rational affine/linear recurrences with positive nonzero denominators. The angular integral for even h=2b is the finite sum of (-1)^l binom(b,l) I_(c+l), l=0..b. For odd h=2b+1, after dividing by pi, it is the sum of (-1)^l binom(b,l) [C_(c+l)-C_(c+l+1)]. These identities follow directly by binomial expansion and multiplication by 1-v^2 for the odd case. Thus all oblate angular moments needed for all twelve coefficients are exact rational linear forms in (1,I_0,C_0,C_1). In the phi sector there is no oblate denominator and the beta integrals are rational multiples of pi, as in the original manuscript.

Let a_l=binom(2l,l)/4^l. The three base integrals have the nonnegative convergent series

I_0 = sum_(l>=0) a_l eta^l/(2l+1),

C_j = (1/2) sum_(l>=0) a_l a_(j+l) eta^l, j=0,1.

The second identity follows from the substitution v=sin(t) and Wallis integration (integral_0^(pi/2) sin(t)^(2k) dt = pi*a_k/2); the first follows from integrating the uniformly convergent binomial series termwise. All tails after N terms are bounded above by eta^N/(1-eta). No special-function numerical evaluation or floating point is needed.

The radial/azimuth factors and Hermite polynomial expansion follow original section 4 exactly. The verifier propagates rational linear forms and performs cancellation before interval evaluation. For each multi-index a and component i it computes the exact form m for the Hermite moment after factoring the common pi factor. The corresponding coefficient is the sum of squares of those forms divided by a!, times 2/pi (u), pi^2 (theta) or 2pi (phi). Machin's identity supplies the directed pi enclosure. The resulting twelve coefficients can alternatively be represented as eight rational three-term quadratics and four rational constants, with the appropriate pi factors; RESULT.json exports all exact rational coefficients with coordinate indices 0=1, 1=I0, 2=C0, 3=C1. The coefficient sums of squares are used for interval evaluation to avoid cancellation of large quadratic terms. The independent direct positive-series overlap checks are diagnostics, not the proof of the recurrence; the integration-by-parts argument establishes it for all j.

Actual local CPython execution: N=12,16,20,24,28 were tested. At 24 terms all 12 lower endpoints pass but only 11 upper floor-bin endpoints; at 28 all 12 certified lower endpoints and all 12 strict upper endpoints pass. There are 96 recurrence-versus-direct-series interval comparisons (c=0..7,h=0..11), 36 exact quadratic evaluation identities and two deliberately wrong recurrence controls rejected. The previous 28-term per-moment certificate used a different positive series for each angular moment; this alternative uses only three base series, 84 terms at the successful precision, plus rational recurrences and exact linear-form arithmetic. This is a structural simplification, not a measured speedup; the diagnostic includes additional high-precision direct-series crosschecks. It does not alter the original ideal or finite precision bounds. No new ratio, record, claim of novelty, native receipt, kernel certification, independent human review or Governor release.

Reproduce: python3 verify.py > RESULT.json. CPython local execution, source SHA-256 4d1f4ac9400764f1369270cec7aef3722248bd645d6faa7d272169461fe3e1da, output SHA-256 41ca0ca19f8c6309136163f743fbdfd867271eed723a78ba37f772de0db1a4f6. Actual human contributor verification required by upstream CONTRIBUTING.md is still pending; prior native plans require independent admission. No upstream PR or independently verified record.
