# Short reviewer certificate: six exact modes or eight with a quartic majorant

Zach Sparks — falsIF.ai, December 11, 2026 (December 12 UTC). AI-assisted author-side derivation and exact sparse replay by GPT-6.2. This is a shorter reviewer aid for the [previously published construction](../README.md), not a new world record, catalogue entry, external verification, full native falsIF.ai receipt, Lean certificate or Governor release.

## Exact fallback

The 6 modes `141, 120, 91, 106, 22, 9` (zero-based IDs in the final 216-mode schedule) give

```
C89 <= 8710655643875335707663848476829092363519546170592
       / 289017657772956875914302908813522765117506191360000
     < 0.0301388355.
```

The 8-mode alternative `22, 120, 9, 99, 91, 101, 8, 53` gives the conservative upper bound `8710655642816757307331626696953835038748431834112 / 289017657772956875914302908813522765117506191360000`, also strictly less than 0.0301388355. Its exact density is `8710655640580302895605015698357139632734701708976 / 289017657772956875914302908813522765117506191360000`. These bounds are weaker than our earlier full public endpoints (original 0.03013883499930435; merged 0.03013883485786785) and weaker than G. Du's pending PR #697. No separate NSF record is claimed. They are useful for verification: the earlier short reviewer certificate used 83 original modes; six of the merged modes suffice for the same outward 0.0301388355 target.

## Mathematical transfer and majorant

Use the symmetric zero-diagonal integer mode matrices specified by the selected sparse edge lists, with independent signs and Iqbal's pinned equal-weight 3840-class base. The pointwise capacity condition is exactly the one in the parent proof. Deleting other modes can only reduce the absolute load, and the same even-edge-subgraph argument proves that the graphon density is the base density plus the individual cubic and quartic corrections. No cross-mode contribution is omitted. The realization argument in the parent proof applies to every subset.

Let D=2^20, B=D-R and let C(i,k;j,l)=R_ik R_jl+B_ik B_jl. Since R entries lie in [0,D], we have 0<=C<=D^2: D^2-C=R_ik(D-R_jl)+R_jl(D-R_ik)>=0. If P=A_ij A_jk A_kl A_li, then P C <= max(P,0) D^2. Therefore

```
Delta4(A) <= Q(A) = 3 D^2 sum_(i,j,k,l) max(A_ij A_jk A_kl A_li,0).
```

To evaluate Q without any base-matrix quartic contraction, for each ordered pair of endpoints (i,k) let p be the sum of positive two-step products A_ij A_jk and m the absolute sum of negative products. The positive closed-walk mass at those endpoints is exactly p^2+m^2. This follows by pairing paths through j and l, and includes repeated indices. Sum over all endpoints. Thus Q needs only the sparse mode matrix, and the positive mass can alternatively be computed by direct ordered four-walk enumeration. For a subset, the exact cubic plus Q is a rigorous upper bound on its correction; the ordinary sign-graphon realization transfers it to C89.

## Evidence and reproduction

This supplement contains the actual selected mode edges with their ancestry in the public book and merge-schedule data, a separately written literal triangle and ordered closed-walk evaluator, and its observed results. All 10 distinct modes in the union of the two selected sets were evaluated on the actual hash-verified private archive reconstruction of Iqbal's matrix (all 14,745,600 cells; 7 automorphisms checked entrywise). Every cubic, exact quartic and positive-walk majorant matched the earlier independently evaluated mode corrections or the new sparse majorant. The union's 4,001 distinct loaded pairs passed capacity (zero minimum slack; 1,149 tight). Three malformed/over-capacity controls were rejected. The six-mode evaluation uses 1,357 triangles, 5,210,880 inner terms and 196,388 ordered closed walks. The eight-mode evaluation uses 1,815 triangles, 6,969,600 inner terms and 245,442 ordered walks.

The base contribution used here is the independently replayed Iqbal certificate:
red 4347525749574714773367495662280747417382535450880; blue 4363129905016370302137679359058597051177306312960; common denominator 289017657772956875914302908813522765117506191360000. It is documented, with two outside replays, in the [catalogue](https://teorth.github.io/optimizationproblems/constants/89a.html#known-upper-bounds) and the parent package. The full base count was **not newly recomputed** in this short replay. The archived reconstruction is not a new verification of the upstream compressed-file byte hash; the public wrapper requires the actual pinned compressed file and checks that hash.

Obtain the original upstream matrix using the lawful pinned download in [the parent package](../../README.md). No upstream matrix bytes are redistributed here. From this directory run:

```sh
node replay_selected.cjs /path/to/base.json.gz
```

Node >=18. The core function ran on the actual reconstructed matrix; the Node I/O wrapper was syntax-checked, not independently run with the original compressed file in the author environment. For an independent full base count, also run the original package's `recount.py` with its pinned upstream inputs and compare both colour numerators above. This is a short refinement check, not an independent human or kernel verification. All underlying sparse modes are from our own previously published witness. No competitor source code or data is reproduced.

The two exact fallback bounds round upward at 17 decimal places to 0.03013883549882669 and 0.03013883548742589; the eight-mode majorant rounds upward to 0.03013883549516402.
