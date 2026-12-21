# Signed-envelope exclusion for the correlated negative-anchor pricing oracle

2026-12-21 — Zach Sparks, falsIF.ai; GPT-6.2-assisted independent adversarial audit and local exact computation. Supplementary scoped result; no unrestricted kissing-number bound, catalogue submission, novelty claim, native execution, kernel certification or external verification.

## Safe strengthened screen

For any physical quartet Gram matrix G with unit diagonal and entrywise closed bounds L_ij <= G_ij <= U_ij, and every real vector y, positivity of G requires
0 <= y^T G y <= sum_i y_i^2 + 2 sum_{i<j} y_i*y_j * (U_ij if y_i*y_j >= 0 else L_ij).
Thus a negative right-hand side excludes the entire box. This elementary PSD consequence generalizes the one-sided nonnegative-vector screen, not its proof of sufficiency for strictly one-sided caps. It is a necessary test only. Equivalently each sign pattern's signed upper envelope must be copositive. Do not require strict positivity in general: a singular physical Gram can have zero quadratic form. Lower endpoints must be rounded outward downward; merging equal local coefficient vectors requires taking the minimum lower and maximum upper endpoints over **all** surviving cells (including root singletons), not just one representative.

## Exact strict strengthening on an actual local coefficient tuple

Use the original N=43 raw 576-row compiler and the pinned correlated-profile oracle. Select marked star edges 03,13,23 at strict levels 1,3,4 (largest passed heights 1125,1300,1400 over 2000); the three leaves 0,1,2 are the active unordered anchors. Their local coefficient vectors in zero-based raw legacy-then-strengthened order are listed in verify_signed.py. The exact local table enumeration, including algebraic singletons, angular exclusions and outward rounding, yields closed bounds:
01,02: [4926,5000]/10000; 12: [-878,-688]/10000.
The marked intervals are [-6000,-5625], [-7000,-6500], [-7200,-7000], respectively, divided by 10000. Let U be the upper-envelope integer matrix with diagonal 10000 and edge entries (5000,5000,-5625,-688,-6500,-7000), in 01,02,03,12,13,23 order.

This U/10000 is strictly copositive. To see this, construct P by replacing entries 01 and 02 symmetrically with h0*h1 and h0*h2, where h=(9/16,13/20,7/10); keep every other entry. Then P <= U/10000 entrywise. The Schur complement of its center entry 1 has isolated first diagonal 1-h0^2 and remaining two-by-two diagonal entries 1-h1^2 and 1-h2^2, off-diagonal -688/10000-h1*h2. Its determinant is exactly 125991/6250000 > 0. Hence P is positive definite, proving strict copositivity and survival of the previous necessary weighted nonnegative screen. In contrast the signed bound for y=(1,-4,-4,-5) is -832/10000 < 0. No physical Gram realizes this coefficient tuple under this star mask. This excludes the tuple, not any 43-point code or entire coefficient vector in other masks. The previously published oracle correctly identified itself as an outer relaxation; this control is not a refutation of its validity.

## Reproduction and limits

Run the pinned previous public generator and checker at https://github.com/zpsparks2026/optimizationproblems/tree/0ab72a92846d65c947a5616ae91ea6dbeb283296/research-notes/falsifai/29-algebraic-anchor-strata to reconstruct TABLES.json. Its SHA256 is 48aa85a0b2910fa7115737e6c832bd062cd58880353b6bebb1b3058eac3cdee5. Run python verify_signed.py TABLES.json with assertions enabled. The verifier sweeps all relevant roots and verifies 29,39,73 local groups and the selected three bounds using exact rational arithmetic. Independent direct evaluation of pinned compiler.js at denominator 10000, edge numerators (4990,4990,-5800,-800,-6800,-7100), N=43, matches the sum of the three local vectors in all 576 coordinates (26 nonzero). This input is deliberately nonphysical and is a compiler check only. See the prior scoped proof at https://github.com/zpsparks2026/optimizationproblems/tree/389ead14f176dd38c4e7421edf735617891a17fe/research-notes/falsifai/29-correlated-profile-price. No private source data reproduced.

No complete signed screening enumeration, integration into the full 6576-atom 125-block optimizer, measured improvement in global price, or unrestricted bound is claimed. Independent native admission and replay are requested separately; no actual receipt or Governor release. Current same-scope benchmark: Tomar reports tau_5 <=43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/); Tao catalogue still lists 44 (https://teorth.github.io/optimizationproblems/constants/29a.html).
