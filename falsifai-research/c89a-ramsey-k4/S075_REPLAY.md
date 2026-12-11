# Full author-side replay, December 10, 2026

This supplemental evidence belongs to the [original public proof](https://github.com/zpsparks2026/optimizationproblems/tree/8a761cd600d8e2c35b58de63694c29a09558df1c/falsifai-research/c89a-ramsey-k4). It preserves the frozen exact fraction and does not replace the original mathematical proof, source attribution, or limitations.

Both the original book-specific BigInt computation and a separately implemented exact split-digit / generic closed-walk computation were freshly executed on all eight public refinement witness shards and the same pinned upstream matrix. All **1,920 mode corrections** matched exactly, including both cubic and quartic components. Both computed the same total correction and 1,859,836 weighted refined classes. The independent method checks every mode, joint capacity, 23,728 unordered active triangles (91,115,520 base terms) and 2,713,450 ordered closed four-walks. It includes every zero-valued supplied edge when checking capacity (47,360 keys versus 47,320 nonzero-support keys in the original; zero entries do not change a capacity sum). All mode deltas were strictly negative. Both upstream byte SHA-256 values were independently recomputed and matched. The original code's 1,134 direct sign-averaging controls and shared-sign/overcapacity controls passed.

The split-digit identity is exact: for integer entries x,y,z in [0,D] with D=2^20, write xy=D h+l, 0<=l<D. Each term h z and l z is <=D^2, and each sum over 3840 columns is <2^52; binary64 represents every such nonnegative integer partial sum exactly. The quotient h is computed by division by a power of two, followed by floor; products xy are <=2^40 and the split is exact. Recombine the signed high/low sums using BigInt. The quartic evaluation directly traverses closed four-walks using BigInt, rather than the book-specific three-case enumeration. Thus these are exact calculations, not approximate floating-point optimization or sampled checks.

Reproduce from the original directory with the upstream data downloaded as instructed in README.md:

    node verify_refinement_independent.cjs base.json.gz .
    node verify_refinement.cjs base.json.gz .
    python3 recount.py run base.json.gz automorphisms.json base_result.json

The original and new arithmetic bodies were executed on actual inputs, not the Node filesystem wrappers. This supplemental run does not re-evaluate the entire base K4 density; the original exact base recount and the upstream independently implemented counters remain the base certificate. See S075_REPLAY_RESULTS.json for complete outputs and SHA-256 values. No external human verification, full Lean proof, Governor release, or catalogue acceptance is asserted. Human contributor review remains required before submission.
