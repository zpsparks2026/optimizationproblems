# A smaller scalar upper bound for the Bloch constant

Zach Sparks (falsIF.ai). Candidate first frozen 8 December 2026; public release and additional exact arithmetic review 10 December 2026. Derivation and exact replay developed using GPT-6.2. This is a **source-dependent, provisional computational refinement for public review**. It invokes the compact-cylinder construction, Proposition 8.1, the estimates in the proof of Proposition 8.2, and Lemma 8.3 of Teng Zhang's [arXiv:2610.16808v1, section 8](https://arxiv.org/html/2610.16808v1#S8). It refines Kairui Feng's [7 December scalar calculation](https://github.com/kelvinfkr/tao-57a-certificate-20261207/tree/778cca2aed9bf6e9cf890b4246af1eea817cfc6e), not his construction or Zhang's geometry. The underlying analytic and numerical lemmas retain their original preprint proof status. We have not independently reproduced the entire original quadrature or proved the original geometric construction. No referee or outside independent verification, claim-specific native receipt, full Lean proof or Governor release is claimed. The scalar work was conducted in local exact arithmetic as part of falsIF.ai research; native verification remains pending.

## Claim and scope

Using the cited results, the classical Bloch constant satisfies

B < 235930825929552891 / 500000000000000000 = 0.471861651859105782.

This is not a new underlying extremal function construction. The improvement is a stricter rational evaluation of the existing compact-cylinder family. It is stronger than both Feng's printed ceiling 0.4718616518592 and his actual computed upper expression, not merely a rounding improvement.

## Mathematical transfer

Use Zhang's notation A = Gamma(1/3) Gamma(11/12) / [sqrt(1+sqrt(3)) Gamma(1/4)]. His equation (8.1) defines normalized holomorphic functions with derivative 1 at zero; hence B is at most their Bloch radii. In equation (8.2), the geometric factor is sqrt(1 + 3t^2/4 + 9t^4/16) times c_0/c_t. The energy term of Proposition 8.1, equation (8.3), is nonnegative. Consequently

log(b(f_t)/A) <= I(t) + (1/2) log(1 + 3t^2/4 + 9t^4/16).

For 0 < t <= 10^-4, use the separate estimates in the proof of Proposition 8.2 before the final coarsening: the local rotation discrepancy is at most (18/5)t^2, the annulus quadratic coefficient is 1/16 + log(2)/2, its integrated higher-order remainder is at most 8010 log(2)t^3, and the exterior contribution is at most log(50)t^2. The linear coefficient is q_C. Lemma 8.3 gives q_C < -337/10^6. Retaining the exact logarithmic factor yields the strict upper expression

E(t) = A exp[-(337/10^6)t + (18/5 + 1/16 + log(50) + log(2)/2)t^2 + 8010 log(2)t^3 + (1/2) log(1 + 3t^2/4 + 9t^4/16)].

This is the same scalar envelope used by Feng. Choose t = 4978177/250000000000, rather than Feng's 199/10^7. Both are positive and below 10^-4. The replay proves E(t) is strictly below the displayed rational ceiling and the lower enclosure of Feng's exact expression. This derivation invokes proved-in-the-cited-paper statements and estimates, not an assumed improved geometric or quadrature lemma.

## Exact enclosure and reproducibility

Run `node replay.js` (Node.js with BigInt, no dependency downloads). The original integer-directed checker uses scale 10^60, computes the gamma normalization independently, and encloses every logarithm and exponential with explicit series tails.

For integer n>=2, expand the log Gamma series around 1 and use Gamma(1+x)=x Gamma(x). The linear Euler-constant terms cancel, since 1/3 - 1/12 - 1/4=0. This gives

log A = log(3/4) - (1/2)log(1+sqrt(3)) + sum_{n>=2} (-1)^n zeta(n) [(1/3)^n+(-1/12)^n-(1/4)^n]/n.

The absolute tail after N terms is bounded by 9/3^(N+1): zeta(n)<=2 and the three powers are each bounded in magnitude by (1/3)^n. For zeta(n), the Euler transform of the alternating eta series has differences d_k=sum_{j=0}^k (-1)^j binom(k,j)/(j+1)^n in [0,1], by integrating (1-u)^k(-log u)^(n-1)/(n-1)! on [0,1]. Thus truncating eta at K terms leaves a nonnegative tail at most 2^-K; divide by 1-2^(1-n). Square root uses integer square-root bracketing. Log uses the atanh series with u=(x-1)/(x+1); after J terms the remainder is at most 2u^(2J+1)/[(2J+1)(1-u^2)]. The arguments here satisfy x>=1; logs of larger constants use log(50)=5log(2)+log(25/16). Negative exponent arguments lie in [-1,0], so odd and even alternating Taylor sums bracket exp. All arithmetic is outward-rounded.

The archived JS implementation (N=65, K=100, J=110, exponential terms 79/80) returned the candidate interval
[0.471861651859105781318226767815362801735712983197185164510494,
0.471861651859105781318226767816711191164236533619010729401051].
The coordinator ran an independent Python integer-interval implementation on 10 December with N=70, K=120, J=120, exponential terms 89/90. It returned:
- A in [0.471861653452681784874468793611313609784277526955382890981075, 0.471861653452681784874468793611318689717798475393839635069970].
- E(199/10^7) in [0.471861651859106438787268735727271013086959351806886671845639, 0.471861651859106438787268735727276093020463144248962885369443].
- E(4978177/250000000000) in [0.471861651859105781318226767816026402404917034040930617396538, 0.471861651859105781318226767816031482338420826475928699012736].
- E(1/50000) in [0.471861651859136804393526793778094013620419298049581013596725, 0.471861651859136804393526793778099093553923090818565040004924].
Both replays reject the old parameter and 1/50000 as satisfying the new ceiling. The exact separation between the lower old expression and upper new expression exceeds 6.5746904196791e-16. In particular the difference between the old expression and the proposed rational ceiling exceeds 6.5678726873572e-16. The JS script is original falsIF.ai arithmetic code; the supporting Zhang and Feng source materials are linked, not redistributed.

## Boundary

This is an independently reviewable scalar refinement using published source lemmas on exactly the same scope as the previously catalogue-listed Feng entry. The underlying preprint's geometry, Green comparison, and numerical coefficient enclosure have not been independently certified end to end by us. Treat the upper bound as starred/source-dependent until external review of those dependencies and this refinement; do not present it as a fully independently verified record or a kernel theorem. Further native integration and formal certification remain open.