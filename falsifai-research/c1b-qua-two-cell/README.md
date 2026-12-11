# A strict two-cell refinement for Erdős minimum overlap (1b)

Zach Sparks, falsIF.ai — 11 December 2026. Assisted by GPT-6.2. Author-side exact computational proof; external independent replay, native substantive admission/receipt, Governor release and Lean certification are not claimed.

**Result:** C1b ≤ 1576496289973924059700945647 / 4139362006360490294193946624 < 0.380854896854032139438.

This refines the exact QUANTÆGIS witness from [PR 677](https://github.com/teorth/optimizationproblems/pull/677), not a new grid or extremal family. We credit QUANTÆGIS and Corollary Labs (the original MIT-licensed 6,848-cell antecedent). The original Qua2026 exact numerator at the same denominator is 1576496289984223177668478480. The decrease is exactly 10299117967532833 / 4139362006360490294193946624, about 2.48809308e-12. We do not redistribute the source data.

## Reproduction

Obtain the original construction.json lawfully from the [pinned upstream repository](https://github.com/quantaegis-research/erdos-minimum-overlap/blob/97bf27abfaec021f64261efa9eeb62ecc5b39d09/construction.json), SHA-256 5ebda505e14a5b4f1fa4601e7194c3c5dd2a340288978389ad2b713e413178ce, Git blob faafff792e244a6398fef1df91048093f02e699b. Run:

    node QUA_TWO_CELL_20261211.cjs construction.json

The source uses N=6848, D=2^40. With zero-based indexing, add 4747 to height 2349 and subtract 4747 from height 976, leaving all other integer heights unchanged. Source heights at these indices are 569425607200 and 1062687878737, respectively. The updated heights stay in [0,D] and the sum stays ND/2 = 3764727813505024.

For the piecewise constant function f on [-1,1] with heights x_i/D on N equal cells, put g=1-f there and extend both by zero outside. This gives admissible f,g. At shift -2k/N the overlap is 2T(k)/(ND^2), where T(k)=sum of x_i(D-x_(i-k)) over in-range indices. Every pair of cells has overlap length affine between grid breakpoints, so the full overlap is affine between them; outside [-2,2] it vanishes. Thus the maximum over all real shifts is the maximum of the 13,695 signed grid coefficients (and the zero endpoints).

The maximum integer coefficient is 1576496289973924059700945647, attained at k=-211 and +211. This was checked by both carry-free exact packed convolution and direct all-shift integer sums; the signed two-cell delta identity was also checked at every lag. Three malformed/false-maximum controls were rejected. The checker records the exact comparison and verifies the decimal ceiling by integer cross multiplication. No optimization optimality assumption is required. The saved standalone wrapper packages the exact algorithms exercised in the author-side JS tool environment; no separate hosted run has been performed.

The candidate was selected by the exact two-active-lag gradient and a discrete convex one-dimensional line search on the nonzero shifts, followed by exhaustive validation including zero. The proof is independent of that selection heuristic.

## Verification status

This is a reproducible ordinary computational proof of an upper bound only, not an exact solution of C1b. Native falsIF.ai verification of this new witness, independent admission, Governor release, formal kernel certification and external-party replay are pending. This package is not a claim of any of those statuses. The catalogue submission is to retain its verification asterisk.
