# 93a: phase-cutoff transfer, 14 December 2026

Zach Sparks (falsIF.ai); GPT-6.2 mathematical and computational assistance. Proposed strict lower bound in the catalogue's squared convention:

**C93 > 302940846898488574752001 / 10^24 = 0.302940846898488574752001.**

The source-dependent transfer improves our preceding endpoint by 2337001044992625 / 10^24. No new Gaussian data, independent replay, claim-specific native receipt, Governor release, Lean theorem, or catalogue acceptance is claimed.

## Proof supplement

Retain the entire dual exclusion argument, all underlying proof obligations, source pins and attributions of [bandwise transfer](https://github.com/zpsparks2026/optimizationproblems/tree/daee1480b2014c28d3db6dfcdc0633278d0f27f1/falsifai-research/c93a-positive-sign/bandwise-transfer-20261214). The earlier phase-sensitive checker covers every frequency y >= Y for each successful integer cutoff Y from 106 to 112. Its envelope cells have a strictly positive threshold t <= 1, with t^2 - (A^2+B^2) >= g > 0 at the target m0=10^-5. Phase cells have direct slack p > 0 over m0. Let epsilon be a positive directed rational smaller than both g/2 and p. Then t>epsilon: otherwise g <= t^2 <= epsilon^2 < 2 epsilon < g (epsilon<1). Moreover (t-epsilon)^2 - (A^2+B^2) >= g-2epsilon >0. Phase cells also retain strict positivity at m0+epsilon. Thus W_r > m0+epsilon on the entire covered tail. The exact integer choices are epsilon=min(floor((g_scaled-2)/2),p_scaled-1)/10^200; convert downward to scale 10^80. The existing checker computes g_scaled and p_scaled as directed lower bounds and the current supplement reads the pinned output, not new underlying interval calculations.

Keep the monotone envelope of these cutoffs. The strictly improved margins apply on [106,107], [107,108], [108,110], [110,111], [111,112], and [112,125]; the weaker 109 row is dominated by the 108 tail certificate. Keep the six compact margins, the 125-to-1000 margin, and the absolute tail. All intervals include both endpoints.

The existing degree-28 cosine polynomial and eighth-power trace bound certify ||K_R|| < 0.928795 for R <= 0.550400624. Using the preceding proof's B,L,e formulas, conservatively use 2*pi < 44/7 throughout the upper perturbation bounds. Exact directed integer arithmetic at scale 10^80 verifies all fourteen strict inequalities at delta=24000/10^12, R=0.550400624. The smallest surplus is >8.0859e-10 in [106,107]. This is the already-certified norm-domain boundary, not a maximum over all radii. The preceding dual exclusion therefore gives C93 >= R^2; report the strictly smaller square (550400623999/10^12)^2. The control at n=24001 is rejected as outside the certified norm domain, not as a mathematical counterexample.

## Reproduce

Download these four exact pinned JSON inputs (no original witness data redistributed):
- [shift-supplement-20261213/RESULT.json](https://github.com/zpsparks2026/optimizationproblems/blob/f2cd54473552265459ae5197a2c7850c0fb85ceb/falsifai-research/c93a-positive-sign/shift-supplement-20261213/RESULT.json) — blob 71173d91f6bd3537662dfe9a612a74e29f05c083
- [compact-closure-20261214/coverage-manifest.json](https://github.com/zpsparks2026/optimizationproblems/blob/160f1ccbee12554fd9192d91a3909f36ca5bf4e1/falsifai-research/c93a-positive-sign/compact-closure-20261214/coverage-manifest.json) — blob 3f2a39b7ffb6b7bc89854014d9effb77b88d9198
- [phase-tail-supplement-20261213/PHASE_RESULT.json](https://github.com/zpsparks2026/optimizationproblems/blob/75d954669537a6a6611010f85305a53f5b32c457/falsifai-research/c93a-positive-sign/phase-tail-supplement-20261213/PHASE_RESULT.json) — blob 97fe38bcd54c78ef72dfb1994cb7f426da3f6750
- [bandwise-transfer-20261214/RESULT.json](https://github.com/zpsparks2026/optimizationproblems/blob/75d954669537a6a6611010f85305a53f5b32c457/falsifai-research/c93a-positive-sign/bandwise-transfer-20261214/RESULT.json) — blob d53b7f0a7710da9809fff3201a94a10f35c13d26

Run `node verify.cjs SHIFT.json COMPACT.json PHASE.json NORM.json`. Expected RESULT.json. The arithmetic function was executed twice with byte-identical serialization in the author-side JS tool environment; source-pin wrapper not yet executed as a standalone Node process. The source-derived compact manifest, endpoint derivatives, Gaussian tails, and previous norm computation require the underlying proof and pinned reproduction drivers; full end-to-end fresh compact replay remains outstanding. The existing source-dependent proof and lawfully pinned reconstruction are retained, with no claim of independent verification. Source credits: Bassem Abi-Farah (Gaussian triples), Kairui Feng (refitted certificate), Tejasvi Singh Tomar (dual method and checker). Asterisk retained.
