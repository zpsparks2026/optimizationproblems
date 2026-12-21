# Supplement: alternative all-lag exact replay

Zach Sparks (falsIF.ai), 20 December 2026 (CST). GPT-6.2 implemented and executed this alternative computational replay. It supports the original [two-cell construction](https://github.com/zpsparks2026/optimizationproblems/tree/e718977931e1a0dffd6227f6f8c5fecd69f8290b/falsifai-research/c1b-sparse-20261220), without a new bound or a claim of independent human review.

The original proof used five modular transforms and CRT. Here the height and reversed-complement polynomials are packed in base 2^128 and multiplied as two exact integers. Every coefficient is nonnegative and at most D times the height mass = ND²/2 < 2^128. No coefficient carry occurs, so the 438271 unpacked coefficients are exactly the continuous-overlap knot profile already proved sufficient in README.md. Both original and patched witness profiles were recomputed with this distinct arithmetic algorithm. Their exact maxima, unique maximizing lag, masses, runner-up gaps, and strict comparison matched. Four small direct-profile checks and four assertion controls passed. The original and reconstructed witness SHA-256 values match the original package.

The actual replay used the original pinned verifier's byte decoder and hash routine with the new packed-integer profile computation in V8; this is independent computational implementation of the correlation, not independent source decoding, native falsIF.ai execution, Lean certification, Governor release, or human confirmation. The optional Node + xz adapter is provided for reproduction, but was not executed on the full witness in this session because direct raw-source download failed in the container.

Obtain the pinned compressed witness using the command in README.md; then, with Node.js and xz installed:

    node c1b-kronecker-replay.cjs witness.xz

The script validates the original witness and exact two-cell patch without redistributing witness data. The original Tiruviluamala source and inherited Sun, Qua and Cor credits in README.md apply. The public catalogue review and submission remain pending. No new record is claimed from this corroboration.
