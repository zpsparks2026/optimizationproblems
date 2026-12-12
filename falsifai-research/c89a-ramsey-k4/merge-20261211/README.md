# Ramsey K4: gauge-merged sign-mode construction (December 11, 2026)

**Source-custody update (December 11, 2026, US / December 12 UTC):** The pinned upstream graphon and its cited license page cannot currently be retrieved through our available access routes. See [source access, license qualification and replay status](../SOURCE_CUSTODY.md). These are historical author-side computational results, not newly independently verified or catalogue-accepted bounds. No upstream data is redistributed.

Zach Sparks — falsIF.ai. AI-assisted mathematical discovery, optimization and separate exact sparse replay by GPT-6.2; base-count replay and earlier generic sign-mode validation by Claude as credited in the [original public package](../README.md). Author-side computational proof, pending human contributor review and external independent verification. No new native full-witness receipt, Lean kernel certification or Governor release. This is an incremental improvement over the previous Sparks construction and the currently listed Iqbal bound, **not** the strongest publicly proposed bound: G. Du's open [PR #697](https://github.com/teorth/optimizationproblems/pull/697) reports a stronger result.

## Claim and witness

For the monochromatic K4 Ramsey multiplicity constant,

C89 <= 8710655458626912557398826228537091205669028464144 / 289017657772956875914302908813522765117506191360000
= 0.03013883485786784619170932623820... < 0.03013883485786785.

The base is Iqbal's pinned 3840-class, equal-weight, symmetric matrix R with denominator D=2^20 and B=D-R. The original 1920 sparse symmetric, zero-diagonal sign matrices are in the parent directory. The four match rounds in merge_schedule.json reconstruct a new set of 216 matrices. In each disjoint matching, merge A and B' into A+G B' G, where G is diagonal with entries +/-1 determined by the recorded shared vertices and gauge mask (first shared vertex and unlisted vertices have sign +1). Retain unmatched modes. No upstream matrix bytes are redistributed.

With n=3840, use independent uniform signs s_r for each base class and define W((i,s),(j,t))=(R_ij+sum_r A_r(i,j)s_rt_r)/D. The final joint capacity was checked directly against the hash-pinned R on all 47,320 nonzero loaded unordered pairs; min slack 0, 15,223 tight. Alternatively the triangle inequality ensures that merging does not increase the total absolute load. There are 48,940 nonzero mode edges, 21,438 active class-mode incidences, maximum 12 per class. Keeping only incident signs gives 503,732 weighted labels, with class-i sign labels having mass 1/(n*2^d_i); this is not a 3840-part final graphon.

The [original mathematical proof](../README.md) applies to arbitrary symmetric sign modes, not merely books. In the red/blue product expansion, independent signs kill every term unless each chosen mode occupies an even subgraph of the four trial vertices. Two nonempty even subgraphs cannot be edge-disjoint in K4. Thus the only corrections are the one-mode triangle and four-cycle sums, including repeated base labels. For each mode A,

Delta3(A)=4 sum_ijk A_ij A_jk A_ki sum_l (R_il R_jl R_kl - B_il B_jl B_kl).
Delta4(A)=3 sum_ijkl A_ij A_jk A_kl A_li (R_ik R_jl + B_ik B_jl).

The monochromatic density is (S(R)+S(B)+sum_A (Delta3+Delta4))/(n^4 D^6). Here S(M) is the ordered six-edge K4 product sum. Independent random assignments of weighted labels and independent conditional edge colours give this exact expected monochromatic density for every finite graph size >=4, so a deterministic colouring with no greater density exists for each size. Uniform subsampling proves the normalized minima are nondecreasing in size; their limit is bounded above by this density. No asymptotic heuristic is assumed.

## Exact arithmetic and reproduction

S(R) = 4347525749574714773367495662280747417382535450880
S(B) = 4363129905016370302137679359058597051177306312960
sum Delta3 = -227527027408866611598176321001402051877440
sum Delta4 = 31562854890760262805374067738511238577744

The separate S085 evaluator reconstructed all four match rounds, fetched and SHA-256 checked the actual upstream base, and independently evaluated all 216 final modes directly (not by adding the reported search deltas): 27,308 triangles, 104,862,720 triangle inner terms, 1,514,772 unordered two-step-path pairs. Its exact totals match the S084 search output. The q computation splits the product of two D-bounded integers into base-D digits. Each digit times the third factor is <=D^2 and each signed accumulation is bounded by nD^2 < 2^52, so the binary64 integer operations are exact, then converted to BigInt; 69 actual triangle inner sums also matched literal BigInt evaluation. Quartic arithmetic uses BigInt. The ordered four-walk count is recovered from two-step paths with multiplicity 2 for unequal endpoints and 2 for distinct middle vertices. All repeated-label cases are retained. Original base counts were separately recounted in the earlier public package; they were not recomputed during this new sparse replay.

Run from this directory after fetching the original upstream input files (instructions in ../README.md):
```
python3 ../recount.py run base.json.gz automorphisms.json base_result.json
node verify.cjs base.json.gz .. merge_schedule.json base_result.json
```
Use Node >=18 and the parent package's pinned NumPy version. The independent replay core was executed on the actual input in the research environment; the public Node CLI wrapper is source-staged and syntax-checked, not separately executed end-to-end there. observed-results.json contains all 216 mode totals. The predecessor match search used separate Walsh gauge polynomials with literal walk sample checks; the full independent direct evaluation above supersedes reliance on those intermediate reported deltas.

Input and attribution: [Iqbal's original certificate, pinned 7bcba0f1; license scope not presently revalidated](https://github.com/abdulrahimiqbal/rsi-library/tree/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a). See the parent package for full prior-art credits and base proof. No G. Du code or witness data was copied. Full native certification and external independent replay are outstanding. The catalogue listing is not claimed; the current [catalogue](https://teorth.github.io/optimizationproblems/constants/89a.html) remains stronger than older results and weaker than this construction, while the competing submission is stronger than this construction.
