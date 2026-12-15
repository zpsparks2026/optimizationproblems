# 93a: rigorous norm-domain extension — December 14, 2026 (local date)

Zach Sparks (falsIF.ai); GPT-6.2 mathematical and computational assistance. Source-dependent strict lower bound, in the catalogue's squared convention:

**C93 > 302940848011398637500100 / 10^24 = 0.302940848011398637500100.**

This improves our preceding phase-cutoff endpoint by 1112910062748099/10^24. No independent second-party, full native, Governor or Lean certification is asserted.

## Mathematical supplement

Retain the complete dual exclusion, compact and phase margins, perturbation bounds and source pins of the [preceding phase-cutoff transfer](https://github.com/zpsparks2026/optimizationproblems/tree/5ed550ac353375b6278827c21ca91a57001fae77/falsifai-research/c93a-positive-sign/phase-cutoff-transfer-20261214). We extend the previously certified norm domain without recomputing a polynomial matrix. Write R0=0.550400624, R1=0.550400626. The pinned rank-15 trace certificate at R0 supplies an upper bound T for tr(P^8), and eta for ||K_R0-P||. The exact inequality T < (0.9287949-eta)^8 gives ||K_R0||<0.9287949. This uses the very same self-adjointness, trace and Taylor-tail argument as the bandwise supplement.

For R>0 the unitary map L2([-R,R]) to L2([-1,1]), f -> sqrt(R) f(R u), transports K_R to the integral operator with kernel R cos(2 pi R^2 u v). For |u|,|v|<=1 its R derivative is cos(2 pi R^2 u v)-4 pi R^2 u v sin(2 pi R^2 u v), bounded in absolute value by 1+4 pi R1^2 on [R0,R1]. By the mean value theorem and Hilbert-Schmidt bound on the square of area 4,

||K_R|| <= ||K_R0|| + 2(1+4 pi R1^2)(R-R0).

Use 2 pi < 44/7. Directed exact arithmetic verifies 0.9287949 + 2(1+(88/7)R1^2)(R1-R0) < 0.92879492. For R<=R0 the original restriction/compression argument also applies, so the sharper bound holds on the whole needed domain. No spectral approximation or new witness data is needed.

Substitute K=0.92879492 into the unchanged fourteen-band positivity and residual transfer. At displacement 25011/10^12, R=0.550400625011, all fourteen exact inequalities are strict. The least surplus is >2.0874e-14 in [106,107]. The next displacement 25012/10^12 fails this sufficient test; it is not a mathematical counterexample. The inherited dual exclusion gives C93 >= R^2, and we publish the strictly smaller square (550400625010/10^12)^2. No claim of global optimality.

## Reproduction

Use the four exact pinned JSON inputs in the preceding phase-cutoff README (Git blob hashes 71173d91f6bd3537662dfe9a612a74e29f05c083, 3f2a39b7ffb6b7bc89854014d9effb77b88d9198, 97fe38bcd54c78ef72dfb1994cb7f426da3f6750, d53b7f0a7710da9809fff3201a94a10f35c13d26 in order). Run node verify.cjs SHIFT.json COMPACT.json PHASE.json NORM.json. Expected RESULT.json. The verifier retains pin checks, compact coverage checks, directed scalar transfer, adds the exact trace and norm-extension inequalities, and rejects both corrupt phase and trace controls, an out-of-domain displacement, and the next nonpassing sufficient-test point. The mathematical body was executed twice in the author-side JS tool environment and cross-checked against a separately constructed exact calculation. The standalone Node filesystem wrapper has not yet been run; local DNS blocked raw retrieval. Full fresh underlying compact-domain and phase replay, independent review, native claim-specific receipt and Lean remain pending. Attribution: Bassem Abi-Farah (Gaussian triples), Kairui Feng (refitted certificate), Tejasvi Singh Tomar (dual method/checker). No original witness data redistributed. Asterisk retained.
