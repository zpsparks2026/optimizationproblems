# Exact endpoint of the existing Bloch lower certificate — 16 December 2026

The completed author-side [proof](https://github.com/zpsparks2026/optimizationproblems/blob/73eec32d9b2c6148f2c08282ded88b59695c852d/falsifai-research/c57a-bloch-lower-complete-20261216/PROOF.md) already establishes the uniform boundary inequality with the full computed minimum, not merely the conservative decimal threshold. The [frozen geometry output](https://github.com/zpsparks2026/optimizationproblems/blob/73eec32d9b2c6148f2c08282ded88b59695c852d/falsifai-research/c57a-bloch-lower-complete-20261216/geometry-result.json) (Git blob bff279e81db70b2db2a246361cb62c513afac464) reports 25,740 arcs, 137 leaves, 150 splits, 14 pruned regions and minimum m = 31,066,806,036 at scale Q = 2^36. Hence the same witness and conventional argument prove

**B >= 31,066,806,036 / 68,719,476,736 = 7,766,701,509 / 17,179,869,184 > 0.452081527851987630128860473632.**

There is no strictness assumption at the boundary: put R=m/Q in Section 4. For every point y in the open disk |y-c|<R, the boundary inequality |G-c|>=R is strictly larger than |y-c|. Rouché and the existing univalence proof apply unchanged. The dilation/automorphism transfer to arbitrary normalized f yields b(f)>=rho M R>=rho R for every rho<1; take the supremum and then the infimum over f. No new analytic hypothesis or change of witness is needed.

Exact arithmetic tests (performed on the pinned geometry result and proof text):
```json
{
  "allArcs": true,
  "exactFraction": true,
  "strictDecimal": true,
  "decimalNextTooHigh": true,
  "improvesPrior": true,
  "improvesDu": true,
  "oldAssignmentBelow": true,
  "proofBinding": true
}
```

This extracts the exact endpoint of the already-published construction; it is not a distinct construction or additional grant record. It supersedes its earlier conservative decimal 0.4520815247. Original data/construction by G. Du, arc substitution and computational proof by GPT-6.2 under Zach Sparks (falsIF.ai). No Du data redistributed. The full prior substantive author-side replay is documented in the original proof; this supplement checked the endpoint arithmetic and transfer, not a fresh full replay. Independent, native and kernel verification remain pending; no Governor release or catalogue acceptance claimed. Human contributor review and authenticated submission remain required under the catalogue policy.