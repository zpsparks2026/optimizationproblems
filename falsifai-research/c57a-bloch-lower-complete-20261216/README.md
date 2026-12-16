# Bloch constant: exact lower-bound transfer, December 16, 2026

**Proposed bound:** B >= 4520815247/10000000000 = 0.4520815247.

Author-side computational proof package, not independently reviewed, not kernel-certified, not a native falsIF.ai receipt or Governor release. Research directed by Zach Sparks (falsIF.ai), mathematical derivation and exact replay by GPT-6.2. Builds directly on G. Du's construction in [PR #947](https://github.com/teorth/optimizationproblems/pull/947) and the [pinned source](https://github.com/math-optimization-problems/c57a-bloch-constant/tree/7a8ab628ac24e9163af2b1da3bd5ecbca03a5081). Du's source carries CC BY-NC-SA 4.0; none of its source data is redistributed here. Reconstruct from the original pin respecting its license. Our change is one arc assignment (leaf 32, zero-based arc 183, reference 251 -> 291) and a separate exact verifier and conventional transfer proof, not an independently invented underlying certificate.

[Proof](PROOF.md) explains the universal statement and exact arithmetic. Run `node reproduce.cjs` with Node 18+ and network access to retrieve the pinned public inputs, check every Git blob, run both verifiers and compare every output. The two substantive verifiers were actually executed on connector-fetched pinned inputs in the author-side research environment; this newly packaged Node network loader itself was not executed there. The JSON outputs are those actual executions, not forecasts.

- 10 caps, 223 minorants, 11,140 sample occurrences, 109 Cauchy coefficients, all checked using 120-bit fixed-point integer bounds.
- 150 partition splits, 137 leaves, 14 pruned boxes, 25,740 arcs, exact rational endpoints.
- Improved minimum 31,066,806,036 units of 2^-36, threshold 31,066,805,820, slack 216.
- Du's original disclosed minimum 31,066,432,716 at the same scale; our direct rational replay of the original assignments gives 31,066,432,929. Both below the changed minimum. The proposed decimal also exceeds Du's submitted 0.452015 by exact rational comparison.
- Genuine negative controls: zero cap RHS, inflated minorant, out-of-disk sample, old arc assignment, invalid reference, missing leaf. The recorded one-unit-above-minimum flag is an arithmetic identity, not another independent mutated execution.

Public posting is a reviewable author-side proof, pending actual human contributor review and independent mathematical review. No catalogue PR, asterisk removal, or acceptance is asserted. Native admission and a theorem-matched kernel replay remain separate obligations. Source and arithmetic rights are preserved by pinning rather than republishing data.

Private research evidence commits: cc815eb88b17b357ed4220be68eca4a54c70f441 and d911612ee43c7e0895a44b51df4b2491bca87d2d. No new compute spending.
