# Reduced-frequency head error for the real Grothendieck candidate — conditional research note (C)
Zach Sparks / falsIF.ai, 2026-12-20 UTC. GPT-6.2 arithmetic execution and derivation. Not a record submission, not a complete bound, no native or Governor receipt. Credit the original construction, majorants and source to Peng, Uyar, Du and Ren as appropriate; this note only studies changing the truncation parameter of the inherited construction.

## Result
For the pinned Du profile, N=2403, M=60, L=40, hx=1/640, cut=32, J=72, the directed evaluation of the inherited scalar head-error majorants at F=1408 gives E_head < 3.602e-11 (48 and 70 decimal digits, outward rounding). This does not compute physical head coefficients or establish the inherited analytic transfer independently.

Using the preceding fresh-ingress exact transfer certificate, the conditional fallback 1.7796664744 at original derivative cap 847012311/1024 admits total head perturbation 198518862e-18; conditional tight 1.77966647401 at hybrid cap 823827 admits 1312953074e-18. Subtracting 36020000e-18 leaves projection budgets 162498862e-18 and 1276933074e-18 respectively. If independently valid fresh enclosures overlap the reference intervals and total fresh widths do not exceed 101675028e-18, the projection distance is within that width bound. Overlap without a width bound is insufficient. A direct exact projection gate can replace this sufficient condition. The hybrid derivative result itself has inherited hypotheses requiring review. Neither candidate is A-eligible here.

F=1408 entails 991936 unordered positive-frequency pairs including diagonals, versus 1606528 at F=1792: 38.26% fewer pair indices, not a measured execution time reduction. Degree N is unchanged. Do not rerun historical exhaustive pair work. Only consider the alternative for a genuinely missing fresh witness on a qualified executor, after reconciling active jobs.

## Coarse transfer proof
In Du's verify_e_head_flint formulas, phase and alias norms are independent of F, inner bounds are nondecreasing with F (positive factors including the harmonic sum). Each positive-frequency bound at j>0 scales by exp(y*Delta*(1792-F)); j=0 also by 1793/(F+1). Since y <= 0.7 and Delta=pi/20, y*Delta < 0.11 and exp(0.11)<1.1163 (positive Taylor series through term 8 and geometric tail at most twice term 9). Taking minima over the fixed 42 choices preserves this common upper factor. Thus the frequency norm is at most its previous outward norm times 1793/(F+1)*(11163/10000)^(1792-F). Sum the four component norm bounds by the triangle inequality and apply E_head <= (pi/2)*delta*(2+delta). Direct reevaluation is substantially sharper and avoids excessive uniform scaling.

Direct runs found neighboring sufficient-condition thresholds: fallback original F=1391 (1390 upper bound exceeds budget); tight hybrid F=1345 (1344 upper bound exceeds budget). A failed upper-bound test is not a disproof; no claim of global minimality. F=1408 is the more conservative proposed execution profile.

## Reproduce
Obtain upstream physical JSON lawfully from pinned Git blob 047483ec8440c8ce7e9f420874a43bdddf065df3 at [Du source commit](https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245); use original bytes. Scalar verifier source blob cb290404ada6b733af3f0400b3331622a799d74e. No upstream input data redistributed here. Four-field canonical projection (keys linear, frequency_step, sine_coefficients, outer_profile in that order, compact JSON) SHA256 32838bc0e0ba0d7962345038a5e41e3fa74fa926d59676377605fccc55a2fb2e independently matched GitHub source. Local run used only that projection. An earlier malformed raw transfer was rejected, not accepted as source. The program accepts exact raw Git blob or that pinned projection.

Decode the preserved exact executed script and transcripts:
```sh
for f in *.gz.b64; do base64 -d "$f" | gzip -d > "${f%.gz.b64}"; done
echo '25e5ba3726f016ed0e2019c28484b390df6c47ff1cb578e367c96f6f96325236  direct_frequency.py' | sha256sum -c -
python -I -B direct_frequency.py physical.json 48
python -I -B direct_frequency.py physical.json 70
```
Result JSON timestamps/wall times may differ. Preserved original raw transcript SHA256 71acb45ddd9774bf442f68745c56a5f5ae7aa227aea8eb42399c7d5bf8171c0a (48) and 94eb6d17a274d98e0cedaf8c1b9de47a70402664666b8ea52d21df543d539eea (70). The archives' Git blobs were matched on readback. Python standard library Decimal interval arithmetic with outward rounding, no full native execution. Repeated runs at differing precision are not independent review.

Preceding [fresh-ingress](https://github.com/zpsparks2026/optimizationproblems/tree/3d0082a22bf01133ad5425ffdd555fa0e3236f1c/research-artifacts/falsifai-10a/oneshot-full-head-20261219) and [hybrid derivative supplement commit](https://github.com/zpsparks2026/optimizationproblems/commit/51ad9b2913104f58791a7070ca3a4157b8867a91) supply conditional transfer context. Current same-scope comparator 1.7796664745* (Tiruviluamala, 2026-12-18), [catalogue](https://teorth.github.io/optimizationproblems/constants/10a.html).

Remaining: authenticated valid physical head enclosure and its exact source/parameter binding, projection comparison using the changed error allowance, and validated global fourth derivative/analytic transfer; independently scoped native review. No catalogue PR or NSF record count change.
