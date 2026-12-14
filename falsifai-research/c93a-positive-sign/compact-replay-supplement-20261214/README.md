# 93a: exact compact-interval replay supplement, 14 December 2026

Zach Sparks (falsIF.ai), with GPT-6.2 mathematical and computational assistance.

The proposed strict lower endpoint remains **0.302940834289911211377025**. This is a verification supplement, **not a new numerical record, external independent confirmation, native falsIF.ai validation, Governor release or Lean certification**.

A new author-side exact Taylor–Bernstein interval computation proves W_r >= 1/100000 on [2752003/5000000,2], conditional on the pinned prior moment computation. All 93 closed macro-cells and 100 Bernstein leaves passed; maximum subdivision depth 5. The smallest certified lower endpoint is >0.00007219372, including outward arithmetic and analytic remainders. The previously expensive [1,2] block alone used 199,520 of the inherited 327,593 reported compact evaluations; the replacement used 64 degree-40 Taylor expansions and 71 Bernstein leaves (not a measured wall-clock speedup). A negative control explicitly checks that W at a chosen cell center is less than 1.

The source-dependent proof still uses Feng's compact certificate on [2,106]. The earlier tail and transfer proofs are unchanged. Asterisk retained; full external replay, native receipt and formal certification remain outstanding.

## Sources and reproducibility

- [Feng's exact original certificate](https://github.com/kelvinfkr/tao-93a-certificate-20261207/tree/b297386770dc3bec3042062442ee39325517ec00): continued.json blob 20619f5bca2f11c91b847f197a8cb15171502e87, SHA-256 dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0. Credit Bassem Abi-Farah (Gaussian data), Kairui Feng (refitted witness and compact Arb certificate), Tejasvi Singh Tomar (dual method and checker).
- [Earlier exact moment proof and result](https://github.com/zpsparks2026/optimizationproblems/tree/d3d3c3714dc264df5b8085b272e89b2b05db041d/falsifai-research/c93a-positive-sign/supplement-20261213): moments-result.json blob 7fb3c4ede6ef62f379698484270d9e2631ca1ff9. Reproduce the original author-side moment computation separately.
- [Existing trace8 transfer proof](https://github.com/zpsparks2026/optimizationproblems/tree/b827702698180f862de49b5910fc63f4e62bd46c/falsifai-research/c93a-positive-sign/trace8-supplement-20261213).

Download the two pinned original JSON files directly from their authors/repositories; no original witness data are redistributed. Use Node:

    node polynomial-error.cjs moments-result.json
    node compact-replay-low.cjs continued.json moments-result.json 0 29
    node compact-replay.cjs continued.json moments-result.json 0 64

The exact arithmetic function bodies were actually executed author-side in segmented tool runs, and every interval and receipt was reconciled. The standalone Node command wrappers have not yet been separately executed. The source code and derived integer result receipts here permit review and reproduction. Read POLYNOMIAL_PROOF.md, COMPACT_PROOF.md and LOW_PROOF.md for the conventional mathematical argument.

The results are author-side independent-algorithm checks of the original Arb positivity claim on this *subdomain*, not proof of the entire compact interval and not qualifying second-party verification. No new numerical endpoint is claimed.
