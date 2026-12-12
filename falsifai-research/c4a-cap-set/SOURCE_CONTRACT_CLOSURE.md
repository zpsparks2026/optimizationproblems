# Actual-map source contract: author-side ordinary proof assembly

12 December 2026 UTC. Zach Sparks, falsIF.ai; GPT-6.2 research assistance, earlier GPT/Claude scoped contributions as recorded in the campaign. Credit Lu's grouped-node construction and Appendix C, the Linge numerical baseline, LaVerdi, and Romera-Paredes et al. This is a public research note, not a catalogue submission, independent human verification, native release or kernel certificate. The frozen candidate is Lambda > 11148248030014859/5000000000000000; shorter candidate 2.229649606000. Both remain provisional pending integrated conventional review. No novelty or record claim.

## Actual-map probability contract

Use the actual fixed one-zero map in ACTUAL_FIXED_MAP.md and the literal all-nonzero filter that rejects a selected mixed pair with equal reader colors. Recovery is the algebraic argument in RECOVERY_AND_JOINT_LAW.md; the two-leg probability is for that same map, not for a different optimized map. For an all-nonzero word with k positive signs and e=b-k negative signs, let l=o(k-2), r=o(k+1) be the two orientations. Ordered roles (leg 0, leg 1) are:

| lr | base flag | mode | leg 0 | leg 1 |
|---|---|---|---|---|
| 00 | forward | same | plus deletion, upper forward, k | minus addition, lower forward, e |
| 11 | reverse | same | minus deletion, upper reverse, e | plus addition, lower reverse, k |
| 01 | forward | upper | plus deletion, upper forward, k | minus deletion, upper reverse, e |
| 10 | forward | lower | minus addition, lower forward, e | plus addition, lower reverse, k |

At height h, upper-forward has k=h+2; upper-reverse has k=h-1; lower-forward has k=h-1; lower-reverse has k=h+2. Same-mode leg is determined by upper/lower; mixed-mode leg by orientation. These formulas bind each globally fixed reader to the actual request. They do not choose the reader after seeing a sampled word.

For the credited central profiles use the actual padded 16-pivot/32-coordinate window T, displacement area delta<=30. The prefix u=k_base-16 and the reversed prefix u' satisfy u+u'=b-32. PADDED_REQUEST_COMPLETENESS.md gives the ambient localization of matched endpoints and readers. In local coordinates reversed transpose sends (r,f) to (33-f,33-r). Other profiles may be discarded for a lower bound, but remain in the normalizing denominator.

For a deletion pair with common last pivot e and difference ending at d<e, the color difference reads the upper canonical vector v_e. For an addition pair with common first vacancy a and first difference d>a, the lower-reader difference is the XOR of the canonical entries v_r(W)[a], with unit contribution for reading a. Thus each failure is the affine bit 1 XOR the actual difference, in the actual free chart coordinates. Matching injectivity gives at most one request per first depth per leg. For short credited heights (minimum sign-class size 9 through 15), use only the contiguous profile and its ideal readers, which read the missing pivot or extra vacancy. Discard heights below 9 and all uncredited events without changing the denominator.

FLAG_BIJECTION.md supplies the exact block factorization V=[A,L;CA,CL+B]. Conditional on the profile the free entries of C are independent fair bits; A and B are independent uniform invertible blocks conditional on C. The depth-order arrays are J_k A^(-T) and B, with the reversed-dual action interchanging the appropriate arrays. Hence the roles above use independent uniform invertible bases of the stated dimensions, even after conditioning on the chart syndrome. The affine image of rank r has 2^r equiprobable elements. Weight its credited syndromes by 2^(80-delta-r) and retain only zero, one and two failures.

For one leg with n columns and H=max credited depth<=10, the first H rows of a uniform invertible matrix are uniform full-row-rank H-by-n matrices, since each has the same number of completions. A forbidden pair at depths j<l partitions the relevant columns into 2^(l-j-1) bins with two classes each of size 2^(H-l); distinct first depths partition disjoint sets. The positive occupancy recurrence counts raw tuples avoiding simultaneous occupation of both classes in a bin. If g raw tuples are safe, and R=product_{i=0}^{H-1}(2^n-2^i), at least max(0,g-(2^(Hn)-R)) are safe full-rank tuples. Divide by R; for two events the union bound also gives a lower bound. Multiply the two conditional safe probabilities. Summation over the credited syndrome histogram is therefore a lower bound for the actual filter. The full Gaussian normalizer satisfies G(k,e)=G(k-1,e)+2^(-k)G(k,e-1), by separating displacement sequences whose first part is zero from those with all parts positive. The prior positive-occupancy checker rounds the normalizer upward at scale 2^256 and safe probabilities downward at scale 2^176; the histogram scale is 2^80. Sign-class counts use exact binomial weights.

## Executed finite evidence

The three new checkers' computational cores ran on connector-returned actual pinned data; the CLI filesystem wrappers have not been run. The actual role checker covered 2,804 roles (2,634 priced), all five arities, 24,940 central contexts across ten selected profile shapes, 99,919 central and 380 short request comparisons. Wrong leg changes 94,627 comparisons; the transpose field is a sensitivity indicator, not a separate executed mutated replay.

The all-profile checker used a distinct column-image basis rather than the earlier row-nullspace parity test. At actual b=144 heights 77,67,72,70 for 00,11,01,10, respectively, all 26,103 central profiles were replayed with actual padded endpoints and readers. It covered all 207,654 reader keys, 1,076,368 potential requests and 975,193 affine image elements. All 2,598 bin comparisons (1,927 distinct mode bins plus a repeat of the 671 same-mode bins for the other orientation) agreed exactly with the archived histogram. No assertion of exhaustive GL sampling is made. The universal arity transfer is the preceding algebraic argument.

The binding checker validated 16,497 matching masks, upper-end injectivity, 207,654 unique readers, 207,655 reader entries, 1,927 positive bins, 3,697 credited failure-depth pairs with depth <=10 and all three histogram masses. An initial diagnostic incorrectly required exactly m window pivots; 10,272 partial masks are legal because remaining pivots may lie outside the window. Corrected <=m and reran; the earlier target function already allowed these masks.

The exact fixed paths and rates match the archived occupancy inputs, and all five strict floors were verified by rational cross multiplication:

| b | all-nonzero floor numerator / 10^12 |
|---|---:|
| 144 | 328092514121 |
| 182 | 328035264355 |
| 183 | 328032524173 |
| 252 | 327984670844 |
| 641 | 327904358794 |

The one-zero floor 313436531305/10^12 is strict for all five arities using E-2(3/4)^(b-1) and ORIENTATION_FREE_ETA.md, independent of which predetermined orientation path is used.

## Conventional physical integration: obligations for final review

Use FIXED_SAMPLE_TRACE.md, FROZEN_MASS_INTERFACE.md, SOURCE_LAW_AND_FIBERS.md, PHYSICAL_RECORD_TRANSFER.md and FINITE_WITNESS.md. From a finite seed cap at rate z in dimension m, L=2^m and beta=z/3, use disjoint pure chains and the corrected mixed compositions (273,13),(9,353). The common sample of maps/signs is chosen across all words; shared layer translates are applied after raw forest averaging. Recovery gives genuine physical caps, not merely counted traces. The mixed cone decomposition has determinant 96252; rounding both nonnegative coefficients down to multiples of the fixed even d leaves fewer than 648d positions. The fiber rates and uniform constants give c=L^(-(7d+2))*4^(-2932d) in the prior conservative bound. The 33-step physical record transfer preserves zero-sum recovery and disjointness across its fixed 1180-dimensional chart. Its two tail tilts and strict main spectral inequality imply a finite n attaining the next rate, rather than extrapolating a finite witness by assumption. SHORT_REPLAY.md contains the executed exact six-round arithmetic. This note supplies the missing actual-map source binding within the author-side proof chain; it does not independently verify the entire conventional composition or discharge the formal six hphys premises.

## Reproduction and provenance

Obtain matching.tsv and reader_rows.tsv separately from https://github.com/alexanderlvdi/capset-lower-bound-/tree/aa3817ccab34ad0864cd515dedffa8d03cd5c868 (locate files by name). Required Git blob IDs a433193c06f45de389e13a50a155a2d18e3e4adc and 5ac14565bbb83c857a56df1f42d30599a97d2e69. The source is pinned explicit finite data, not authenticated here as the original arXiv ancillary archive. No third-party source bytes are redistributed.

Run the existing source-syndrome.cjs to regenerate a histogram and positive-occupancy-count.cjs to replay occupancy. See SOURCE_RATE_BINDING.md for their argument lists. Then run:
```sh
node role-syndrome.cjs matching.tsv reader_rows.tsv ORIENTATION_PATHS.json
node actual-image-replay.cjs matching.tsv reader_rows.tsv ORIENTATION_PATHS.json histogram.json
node source-contract-binding.cjs matching.tsv reader_rows.tsv ORIENTATION_PATHS.json POSITIVE_OCCUPANCY_RESULTS.json ORIENTATION_FREE_ETA_RESULTS.json ROW_NULLSPACE_RESULTS.json histogram.json
```
Public image wrapper accepts a regenerated histogram (compares every bin) while retaining the first three pinned input checks; private execution compared with exact archived histogram blob 23b8b9605fcf339a99ed4fcb6bd2b99df88306bc. The public binding wrapper optionally accepts original-rates.json as eighth argument (private execution used blob 5f2c951e75ca596f8dddd93c5d6617c9f729efc1); without it historical path identity is not independently repeated. The core functions are unchanged. Public wrappers are staged, not executed in this sprint.

Human contributor review and a single end-to-end conventional verification remain outstanding. No new native receipt, full Lean compilation, Governor release or catalogue submission. No NSF record count should be incremented on the basis of this note.
