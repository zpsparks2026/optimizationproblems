# Full-grid primitive range and signed accumulation guards — 11 December 2026 (local), 12 December UTC

Zach Sparks · falsIF.ai · GPT-6.2 assisted. Class C conditional proof supplement, not a catalogue submission, confirmed record, native receipt or Governor release. Frozen candidate $K_G^{\mathbb R}<1.779706022902$ remains unchanged.

## Exact source-linked guard check

The independent BigInt evaluator reconstructs the original conventional C++ producer's scale 2^80 arithmetic and extracts its 11 physical rational parameters and all 25 local profile exponent vectors directly from the two pinned source blobs. It was executed on the exact GitHub-fetched inputs in three disjoint modes, without repeating an FFT, dot-product pair, or mixed energy calculation.

* Local: all 3,585 nonnegative nodes; 89,625 weight quantizations, 7,170 seed quantizations, 25,095 trig calls and 3,585 exponentials. Every fixed-point range guard and seed-width guard passes.
* Scalar: all 16,384 nodes, 65,536 trig calls, all 81,920 scalar exponential reductions and positivity checks across five radii.
* Twiddle: all 16,383 actual radix-two twiddles, 15 positive radius-divisor checks. The final unused phase update at n=2038 (the source loops through n=2037 inclusive) also satisfies the strict rational phase error guard.
* Five mutated inputs reject: missing coefficient, missing profile, oversized local weight, unknown mode and out-of-domain scalar exponential.

The source's local phase component guard is |v| <= 2U, U=2^56. Let q_i be its actual integer weight for a fixed profile. For every ordering, any partial signed dot-product sum has absolute value <= 2U sum_i |q_i|. Computing that sum for all 25 profiles using outward integer arithmetic and the identical floor quantizer gives maximum 28896139309341411530457337905020928, only 115 bits, with a factor of at least 5888 below the signed 128-bit positive limit. This removes the need to rely merely on checked overflow aborts for the production local dots; no actual dots are recomputed. The largest weight quantization magnitude is 1234963931669781, strictly within signed long on the required LP64 profile.

For the phase guard after the final unused update, the recurrence previously proved e_n <= 6n/(U-4n) applies also at n=2038, since U-4n-6n*2^40 = 58612765853474856 > 0. Thus every updated phase component is strictly less than 2U in magnitude; the two-term 128-bit phase intermediate is at most 4U(U+2) < 2^127. The 1-ulp trig and exp enclosure lemmas are unchanged from the earlier primitive diagnostic. This is a finite guard proof, not an independent recomputation of the 70 energy outputs or a full universal Lean theorem.

## Reproduce

Retrieve the exact conventional source at https://github.com/zpsparks2026/optimizationproblems/tree/e6899677c7873604a19d02739eaa3164f0e6ab73/research-artifacts/falsifai-10a/conventional and use Node 18+:

    node guard.mjs integer_p4.cpp profiles.inc all

The new standalone Node filesystem wrapper is not OS-tested in this environment (DNS unavailable). Its computational core was actually executed, with original source contents fetched through GitHub. The receipt discloses this distinction. No original third-party source data redistributed, no new spend, no production dispatch, no new native receipt. Peng/Ren/Uyar/Pinho credit and previous public conditional proof scope remain unchanged. Human contributor review required by Tao's contribution policy remains outstanding. Full production pipeline replay and qualified native full-project compiler feedback remain pending.
