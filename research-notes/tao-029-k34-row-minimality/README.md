# Exact irredundancy audit of the five-dimensional K3,4 graph cuts

Zach Sparks, falsIF.ai. Discovery and exact verification by GPT-6.2, December 16, 2026 UTC. Supplementary finite-relaxation result, not a new unrestricted kissing-number bound or a catalogue submission. Native falsIF.ai admission/execution and external independent verification remain pending; no Governor release.

## Claim and exact scope

Use the 266 canonical triangle-free quartet threshold categories for strict negative inner-product thresholds .60, .65, .70, .72, .73, as defined in the campaign's [complete threshold support](https://github.com/zpsparks2026/optimizationproblems/tree/14b28a47af31f17fe200c175704e19958eea18e8/research-notes/tao-029-complete-threshold-support). Let A be the 916 distinct positive-gcd-normalized integer rows reconstructed from the frozen campaign-generated weighted and integer-lattice cuts; the complete exact row parameters are in compact_input.json.gz. Let B be the 50 K3,4-derived rows from [the preceding graph theorem](https://github.com/zpsparks2026/optimizationproblems/blob/9bd011bd2d0d2b0fba43ecec6c09820e9de900b4/research-notes/tao-029-sharp-k34/four_point_cut.md), in threshold-major order, k=2,...,10 followed by Family B, with positive-gcd normalization.

On the abstract simplex p>=0, sum p=1, with A p>=0:

* Each of the 45 B rows other than indices 8,18,28,38,48 is individually irredundant even in the presence of the other 49 rows: a rational normalized nonnegative p satisfies A and all other B inequalities and strictly violates that row.
* The five omitted rows (k=10 at each threshold) are redundant simultaneously. For each omitted i, the integer componentwise relation 3 B_i >= B_(i-2) holds on every canonical category, and i-2 is retained.
* A separate rational p with denominator 1,000,000 and 13 positive coordinates satisfies all 966 rows strictly; its smallest primitive-row numerator is 116794. Thus this category-only relaxation is not sufficient to exclude 43 points, even with all new cuts.

These statements follow by exact integer dot products, not an LP solver's tolerances. Run python verify_standalone.py (standard library only). It independently reconstructs the 266 categories, 916 rows, 50 new rows, checks all 45 sparse rational countermodels and the five pointwise domination relations, and checks the joint feasible mixture. Observed 45,766 exact scalar checks, all passed. The witness supports and the exact inherited row parameters are included; no external solver matrices or unlicensed third-party archives are redistributed. Floating LP discovery used SciPy HiGHS, followed by integer replay with an independent implementation; the solver is not needed for verification.

## Sign and interpretation

A and B are necessary aggregate constraints on the uniform quartet distribution of a hypothetical 43-point code under the preceding mathematical transfers. These abstract rational mixtures are **not** actual 43-point configurations, nor witnesses for the full spherical-harmonic/PSD/profile model. In particular, irredundancy relative to this stated 916-row category system does not prove irredundancy against every constraint of the full cone. There is no negative global separation score. The five deletions are safe for this row family as long as the corresponding k=8 rows are retained; the 45 others are useful targets for integration but full optimizer effect remains unmeasured.

## Provenance and comparison

Inherited campaign notes: [mixed weighted cuts](https://github.com/zpsparks2026/optimizationproblems/tree/f1a1459a7d42f20fc0307b64c012bb9695831211/research-notes/tao-029-mixed-weighted-cuts), [integer lattice rounding](https://github.com/zpsparks2026/optimizationproblems/tree/bb544feda54e793dede7d093295a4520a8ef4d67/research-notes/tao-029-lattice-rounded-cuts), and the preceding sharp K3,4 theorem. Current catalogue still reports 40–44; Tomar's October 2026 preprint reports <=43, DOI 10.5281/zenodo.23638108. This note makes no competing unrestricted bound, novelty, kernel certification or external verification claim.
