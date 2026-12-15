# Conditional precision audit of the existing Gu comparator
2026-12-15 — Zach Sparks / falsIF.ai; GPT-6.2 exact arithmetic audit. Category C; not a new catalogue entry or record. Credit Alex Gu for the renewal rule and six-term cancellation inequality, G. Du for the base kernel and coefficient/derivative certificate, Bo Peng and Junyu Ren for upstream construction. No upstream source files or raw coefficient arrays are redistributed.

[Tao #10a](https://teorth.github.io/optimizationproblems/constants/10a.html) lists Gu's 1.77966856*; [PR #815](https://github.com/teorth/optimizationproblems/pull/815) is merged. The exact conservative lower bound implicit in Gu's published Section 5 decimal expression is W=0.882634195959825264... (conditional on his physical premises), giving upper 1.779668558033518944 when pi is bounded more tightly. It is useful to compare our frozen candidates not merely to the rounded catalogue value but to Gu's unchanged six-degree proof evaluated with less rounding. This is our arithmetic refinement of his proof, not a claim that Gu separately published the sharpened numbers.

For his fixed p=834/10^9, r=9/10 and six negative coefficient magnitudes A_j, use W(D)>=G, D_1 in [l,u], C_0 in [c0l,c0u], C(1) in [cl,cu] and L(1)<=Lu. Put xl=((1-p)l+pr)/(1-p c0l), xu=((1-p)u+pr)/(1-p c0u), M=sum_{j=1}^6 min((1-p)A_j,p(L_{2j+1}+xl C_{2j}^{lower})). Then Gu's inequality (5) gives
`W(R) >= ((1-p)G + p(2r-Lu-2xu(cu-c0l)) + 2M)/(1-p cl)`
when the numerator is positive. All divisions use positive denominators and outward endpoints. The bound for K is pi_upper/(2 W_lower). We used Machin alternating series (64 terms) and the positive arcsine series (160 terms, remainder <= first omitted / (1-r^2)), exact factorials and dyadic directed integer rounding at scale 2^160. All six Hermite sums agree with a separately evaluated positive recurrence. Reusing the exact published G and A bounds alone gives conditional K<=1.779668557972181638715254409113.

For a second comparison, form the conservative hull of both original coefficient arrays, exact outward endpoint conversion, and subtract the global 2e-15 once from the signed head and once when bounding any individual coefficient. With H the signed head lower bound, let G=H-C4/sqrt(14*1604^7) using an upward exact integer square root for the latter tail. The two derivative caps give:

| Same physical premise | Upper from Gu's fixed proof, sharpened arithmetic | Frozen candidate status against this comparator |
|---|---:|---|
| Original C4=847012311/1024 | 1.779668557751277988360599408801 | 1.7796685552 and 1.7796685465 smaller; fallback 1.7796685580 not smaller |
| Gu reported repaired C4<=824519 | 1.779668549138905624053959259872 | only 1.7796685465 smaller |

The tight frozen candidate retains a margin of about 2.639e-9 against this sharpened same-cap comparison. The primary candidate can still be prioritized if only the original cap is authenticated. The fallback is still below the listed rounded value, but should not be used as a robust improvement over the existing construction on this refined comparison. These are comparisons of conditional certified upper estimates, not lower bounds on the true constant or a claim of global optimality of Gu's construction.

The 802 odd hull intervals were actually read from the two [pinned Du source files](https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245/upper-bound-exact/certificate), Git blob identities matched, and the exact V8 function executed. Four malformed inputs rejected (reversed endpoints, parity, disjoint intervals, wrong F). A separate local Python Fraction computation with the transferred compact signed-head aggregate agrees with the two refined results to the displayed 30-digit scale; no upstream array bytes copied here. Local DNS blocked source download, so the standalone Node wrapper was not OS-executed; its function was. To reproduce from the lawful pinned checkout:
`node comparator.mjs /path/to/upper-bound-exact/certificate`.
Source: [Gu PROOF.md §2–6](https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/d94d46aded5a78898a771ecf8aef09ceafa775fb/real-grothendieck-constant/PROOF.md).

No physical pair or derivative replay, native certification, Governor release, or catalogue submission occurred. Actual physical coefficient authentication and derivative-panel evidence remain open; neither reported derivative cap is a new authenticated receipt. All three frozen candidates remain Category C pending those obligations.
