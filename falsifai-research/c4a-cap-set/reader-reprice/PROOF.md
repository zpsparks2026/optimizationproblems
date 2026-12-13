# Rank-seven matching and joint reader repricing

Zach Sparks — falsIF.ai; GPT-6.2 assisted derivation and exact computation. 2026-12-13 UTC.

**Scope:** a reproducible improvement to Lu's Appendix C local acceptance-price certificates, relying on Lu's published mathematical transfer lemmas. This is not a new cap-set capacity bound, independent verification, Lean certification, or a native falsIF.ai/Governor release. The appended combined replay below recomputes the separate higher-syndrome-credit supplement for this changed matching.

## Source and reproduction

Obtain the two original inputs from Alexander LaVerdi's cap-set lower-bound repository, commit c700304f9bab9585b64d72b4efab7e5c2c8751f4:
- https://github.com/alexanderlvdi/capset-lower-bound-/blob/c700304f9bab9585b64d72b4efab7e5c2c8751f4/verify/appendix_c_data/matching.tsv
- https://github.com/alexanderlvdi/capset-lower-bound-/blob/c700304f9bab9585b64d72b4efab7e5c2c8751f4/verify/appendix_c_data/reader_rows.tsv

The source tables are not redistributed here. Their SHA-256 values are pinned in verify.cjs. The patch contains only our proposed replacement targets. Run Node.js with BigInt support:

```
node verify.cjs /path/to/matching.tsv /path/to/reader_rows.tsv
```

All computational cores in this package were replayed on the pinned source in the publication invocation; the Node filesystem wrapper itself was not executed. Exact expected fractions are in expected.json. The reference original ten fractions were separately cross-multiplied against the published L17c1.json in the pinned source repository and matched exactly.

## Argument

Use the same rank-seven window, with the 247 replacement/deletion edits listed in patch.json. Reconstruct the matching from source, check lower/upper endpoint uniqueness and the directed-triangle exclusion, as required in the Appendix C matching construction. The modified window has 15,839 entries, 89,442 edges and 518,575 directed two-step paths, no triangles. Exact coefficient numerators and all nine suffix-weight deltas are checked. Two deliberately invalid matching mutations must fail. The 26,103 central profiles are enumerated in full, along with eight contiguous profiles. Exactly 242 central profiles change request geometry (465 including reflection closure). An earlier exploratory transfer reported 251 because it included a different extra row; that transfer is not used here.

For each affected profile and orientation, form the reader affine equations over F2 using the fixed reader tables and additional XOR row choices. A consistent syndrome of weight at most two contributes 2^(80 - displacement - rank); inconsistent syndromes contribute zero, by uniformity of the image of a linear map. Recompute the old histogram on all profiles and all three modes, and add the exact new-minus-old difference on the reflection-closed affected set only. There are 126 newly required reader keys. Search exact XOR assignments; restore all three zero-syndrome masses and the entire upper-mode histogram. In particular two new upper reader keys use XOR rows 10,11,16 instead of row 10. The 15,920 proposal evaluations include repeats; these are bounded searches, not global optimality certificates.

Apply the same Appendix C.3–C.5 occupancy and rank-conditioning bounds to the resulting histograms; integer power counts, conservative rounding on the 2^176 grid, and exact two-state orientation DP implement the lower certificate. The original 1,927 histogram bins and all ten original rational rates replay. The optimized orientation paths are unchanged for all five arities. The argument relies on Lu's physical construction and transfer hypotheses, not an independent reproof of those universal statements. See full_price.cjs for the exact arithmetic.

## Results

All listed decimals are rounded down to 18 decimal places. The one-zero price eta is 0.313436531455337000 for each of the five arities, versus 0.313436531305094511 originally. The all-nonzero prices are:

| Arity | Original B | Modified B |
|---:|---:|---:|
| 144 | 0.328092514121324724 | 0.328092514178289251 |
| 182 | 0.328035264355070010 | 0.328035264377364838 |
| 183 | 0.328032524173345620 | 0.328032524195033895 |
| 252 | 0.327984670844334477 | 0.327984670844812763 |
| 641 | 0.327904358794513793 | 0.327904358794498851 |

The modified B at arity 641 is slightly smaller (about 1.49422e-14), but its original printed 12-decimal floor is preserved. Four other exact B certificates improve. All five printed B floors are preserved, and the printed eta floor improves to 0.313436531455. The following combined replay establishes separately the higher-syndrome contributions for the changed matching.

Current cap-set capacity comparator: https://teorth.github.io/optimizationproblems/constants/4a.html ; competing starred submission https://github.com/teorth/optimizationproblems/pull/733 reports 2.22967576593. No new capacity number or catalogue submission is claimed here. Native and independent verification remain pending.

## Combined higher-order credit (same invocation)

Using the original support-3/4 method from [the higher-syndrome supplement](https://github.com/zpsparks2026/optimizationproblems/blob/349b4421b8e08bbb2ea08f1b92e25532ee0ea587/falsifai-research/c4a-cap-set/higher-syndrome-credit/PROOF.md), reconstruct the changed matching and all new readers in memory; enumerate the affine image of each of 78,309 profile/mode cases anew, check its cardinality and closure, and conserve total mass 4186067935826785962295296 in each mode. All 207,681 requested reader keys are present; 73,668 inconsistent-syndrome negative checks pass. The modified low-order histograms independently agree bin by bin with the baseline plus affected-profile differences, including zeros. The changed support-3/4 bin counts are 17033 / 16491 / 16865. Compute occupancy lower bounds on symmetric bands, add only the disjoint higher-support events to the exact lower-order B numerator, and round down. The orientation paths used for the low-order certificate remain the same. All five previously published 12-decimal B floors are preserved, with four strictly improved, and the new eta floor improves at all five arities.

| Arity | Combined B (18 decimals, floor) | Combined B (12 decimals, floor) |
|---:|---:|---:|
| 144 | 0.328092517621363226 | 0.328092517621 |
| 182 | 0.328035264786711723 | 0.328035264786 |
| 183 | 0.328032524576567374 | 0.328032524576 |
| 252 | 0.327984670858452712 | 0.327984670858 |
| 641 | 0.327904358794498851 | 0.327904358794 |

The public verifier now also runs combined_credit.cjs and checks combined_expected.json. All computation cores, including the new bin-by-bin reconciliation, were replayed. The Node filesystem wrapper has not itself been run. This is a stronger joint local-rate certificate, not a new global capacity bound. Cited source construction, independent review and native admission remain outstanding. No original input tables are redistributed.
