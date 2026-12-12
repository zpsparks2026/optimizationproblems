# Three-edge direct reviewer certificate (not a new record)

**Source-custody update (December 11, 2026, US / December 12 UTC):** The pinned upstream graphon and its cited license page cannot currently be retrieved through our available access routes. See [source access, license qualification and replay status](../../../SOURCE_CUSTODY.md). These are historical author-side computational results, not newly independently verified or catalogue-accepted bounds. No upstream data is redistributed.

Zach Sparks — falsIF.ai; December 11, 2026 (December 12 UTC). Author-side research and exact evaluation assisted by GPT-6.2. This is a much smaller supporting construction for the previously published sign-refinement improvement. It is **not** the strongest Sparks construction, a new world record, catalogue submission, independent external review, Lean certificate, or Governor release.

The fixed zero-based base labels are 1503, 3167, 3461. Retain just one balanced sign coordinate at these three classes, with integer amplitudes A(1503,3167)=328893, A(1503,3461)=483172, A(3167,3461)=-355314, symmetrically and zero elsewhere. All three capacities were verified on the reconstructed pinned Iqbal matrix. Each of those classes splits into two equal halves; the other 3837 classes remain intact. Thus there are exactly 3843 weighted classes (not a minimal graphon claim).

With the same denominator D=2^20 and n=3840 as Iqbal, the exact rational upper bound is

    C89 <= 17012999325323744897948498445727553405526265697
           / 564487612837806398270122868776411650620129280000
         < 0.0301388355358155063457.

This improves Iqbal's *exact* base density 0.030138835535903140049... by approximately 8.76e-14; it does not improve the rounded catalogue display at ten decimal places and is weaker than the existing Sparks and Du results. No additional NSF record is claimed.

## Direct proof, requiring no large refinement expansion

Use the Iqbal matrix R and B=D-R. For an ordered quadruple of independently sampled base labels, average the red-plus-blue product over sixteen assignments of independent signs at the four trial positions; the perturbed red integer probability is R(i,j)+A(i,j)s_i s_j, with the signs here indexed by trial position, even when base labels repeat. Capacity implies it lies in [0,D]. Divide by D^6 and average over n^4 equally likely base-label quadruples. The ordinary independent random colouring realization argument in the [parent proof](../../../README.md) gives C89 at most this density.

When fewer than three trial positions carry active labels, the perturbation graph has at most one edge. When exactly three are active but their labels are not all distinct, the graph has at most two edges. In either case every nonempty chosen perturbation edge subset has an odd-degree position, so its sign average vanishes. Consequently only two classes of ordered quadruples can change: (i) all three distinct active labels plus one outside label, (ii) four active labels with repetitions allowed. For (i), evaluate the fixed order of the three active labels and each of the 3837 outside labels, then multiply by 24 for the permutations. For (ii), evaluate all 3^4=81 ordered tuples. Average each by 16. No other tuples can contribute. This is a direct finite sign average, independent of the previously used cubic/quartic enumeration.

Observed exact difference numerator:
- outside contribution -26823287112852359665651528537679978496
- inside contribution 1495599357308542538814403607286251520
- total -25327687755543817126837124930393726976

The existing exact base numerator is 8710655654591085075505175021339344468559841763840, denominator 289017657772956875914302908813522765117506191360000. Add the negative total to this numerator and reduce. The separate cubic/quartic computation found the identical change (-26187479414590391578907538232939241472 + 859791659046574452070413302545514496). The direct evaluator ran 62,688 sign assignments against the actual matrix reconstructed from the 72 hash-verified private archive pages. In that reconstruction all 14,745,600 matrix entries and 103,219,200 automorphism-cell checks passed. Controls: flipping one edge sign reverses the cubic gain; deleting one edge produces a nonnegative change; an overcapacity edge is rejected.

The support size is minimal **within the class of zero-diagonal independent-sign refinements of this fixed base when at most two distinct unordered base pairs are perturbed**: no triangle can occur on the support, while every surviving four-walk has each edge traversed an even number of times, hence nonnegative product. This follows from the parent even-edge-subgraph expansion, not from a global minimality claim. Three edges attain a strict decrease. The candidate was selected by exact evaluation of the 235 triangles of the prior mode 141; no global search or optimality claim.

## Replay

Obtain the lawful upstream input from [Rahim Iqbal's pinned certificate](https://github.com/abdulrahimiqbal/rsi-library/tree/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a). No upstream matrix bytes are redistributed. See the parent proof for the exact base recount. Run:

    node replay.cjs /path/to/base.json.gz

The literal computational core is the same source actually executed against the archive reconstruction. The filesystem wrapper is syntax-checked, not run against the original compressed input in this invocation. The prior separately replayed full Iqbal base contribution is inherited, not freshly recounted. This supplement does not constitute native falsIF.ai admission, release or external independent verification. The upstream catalogue requires human contributor verification before submission.
