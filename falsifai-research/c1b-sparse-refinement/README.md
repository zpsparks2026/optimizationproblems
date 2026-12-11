# A strict rational refinement of the Erdős minimum overlap upper bound (#1b)

Zach Sparks — falsIF.ai; GPT-6.2-assisted author-side research and verification, 11 December 2026. Unrefereed reproducible computational proof; not a claim of independent external verification, native admission, Governor release, or Lean certification.

## Claim and comparator

For the constant defined on [the Tao catalogue page](https://teorth.github.io/optimizationproblems/constants/1b.html), the following explicit rational step function proves

```
C_1b <= 394124072496054694905491845 / 1034840501590122573548486656
     < 0.380854896856519171.
```

The strongest located same-scope comparator on catalogue main `fe733726072fa00b0a7747bbb186b0a4430e61a1`, including the five open PRs returned by GitHub on 11 December, is QUANTÆGIS's 9 December 2026 witness at [97bf27a](https://github.com/quantaegis-research/erdos-minimum-overlap/tree/97bf27abfaec021f64261efa9eeb62ecc5b39d09), itself refining Corollary Labs' 6848-cell witness. Its exact upper bound is 98531018124013948604279905/258710125397530643387121664. W. Kirschenman independently replayed that original witness in [PR #677](https://github.com/teorth/optimizationproblems/pull/677#issuecomment-7605921932); this does not verify our refinement.

The exact gain is 1099511627775/1034840501590122573548486656 > 0. There is no rounding-only claim. Both witnesses have the same grid and denominator.

## Construction and complete mathematical transfer

Retrieve the original `construction.json` from the pinned source above. Git blob SHA-1 `faafff792e244a6398fef1df91048093f02e699b`; SHA-256 recorded on the catalogue: `5ebda505e14a5b4f1fa4601e7194c3c5dd2a340288978389ad2b713e413178ce`. The original and inherited materials are credited and not redistributed here. Their repository carries the MIT license (copyright 2026 Corollary Labs and QUANTÆGIS); see its pinned LICENSE.

Let N=6848, D=2^40. Starting with the original integer heights H, add 2 to H[174] and subtract 2 from H[6146] (zero-based). Both old entries are 2, so this gives entries 4 and 0 and preserves feasibility and mass. All entries lie in [0,D], and the new sum is ND/2=3764727813505024.

Divide [-1,1] into N equal half-open cells (endpoints of measure zero irrelevant). Define f on cell i as H[i]/D after the change, and g=1-f on [-1,1]. Extend both by zero outside. These functions satisfy every constraint of the catalogue definition, in particular the integral of f is 2 sum(H)/(ND)=1.

For signed integer cell shift k define T(k)=sum over valid i,i-k of H[i](D-H[i-k]). At shift -2k/N the overlap integral is 2T(k)/(ND^2). For a fractional cell shift, overlap lengths are affine between the two adjacent integer shifts, since the cell intervals and their shifted endpoints form equally spaced grids. Explicitly, for shift -(2/N)(k+s), 0<=s<=1, the integral is 2[(1-s)T(k)+s T(k+1)]/(ND^2). Extend T by zero at +/-N. Consequently the entire continuum supremum over [-2,2] is the largest exact integer T times 2/(ND^2), not an estimated or sampled maximum.

## Exact verification and reproducibility

All 13,695 signed lags checked using carry-free 96-bit integer packing: each coefficient is at most ND^2<2^96, so the product digits give exactly the cross-correlation, with no carry. In the author-side coordinator audit a separately written direct sum over all 46,895,104 valid ordered pairs independently reproduced the new unique peak.

| Quantity | Original | New |
|---|---:|---:|
| maximum T | 1576496289984223177668478480 | 1576496289984218779621967380 |
| maximizing k | +788 | +788 |
| runner-up T | 1576496289984200087924295184 | 1576496289984200087924295188 |
| number of maximizing lags | 1 | 1 |

The integer decrease is 4,398,046,511,100. At k=788 the mass-preserving swap's first-order difference is -2,199,023,255,550 per unit, and its quadratic term vanishes because the swap separation is 5,972 cells. The packed and direct evaluations check the actual refined witness rather than relying on this local gradient. The ceiling 0.380854896856519170 is too low for this witness and must be rejected. A non-mass-preserving mutation is invalid; a no-change control cannot improve the comparator.

Download the original JSON yourself (pinned; no third-party code needed):
```sh
curl -L https://raw.githubusercontent.com/quantaegis-research/erdos-minimum-overlap/97bf27abfaec021f64261efa9eeb62ecc5b39d09/construction.json -o construction.json
python3 verify.py construction.json
python3 verify.py construction.json --direct
```

The first method obtains all lags from one integer product; the second additionally sums the refined witness directly at every lag. No floating point arithmetic. The committed Python wrapper is a reproduction implementation of the author-side JavaScript exact calculations; the Python filesystem wrapper was not run in the coordinator environment. The author-side actual outputs are recorded in RESULT.json.

## Status and attribution

New sparse two-cell refinement, exact all-lag verification and mathematical transfer by GPT-6.2 under Zach Sparks's direction, using the prior falsIF.ai #1b S001 sparse-move framework; the witness geometry and grid are inherited from QUANTÆGIS and Corollary Labs and their preceding literature. This is a new strict improvement of the known public construction, not a claim of resolving the constant or exhaustive worldwide priority. The catalogue marker remains appropriate until an independent party replays the new witness. Author-side computational verification is not independent external review. Actual native falsIF.ai claim-specific replay and admission remain outstanding; no Governor release, formal proof, or human contributor verification is asserted. Existing authorized native route should replay this exact source-pinned delta and finite transfer; no new resources or approval inferred. Stage A public disclosure under owner v1.3; human verification needed before upstream submission.
