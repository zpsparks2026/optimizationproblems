# Fresh-witness ingress and competitive fallback (conditional)

Zach Sparks, falsIF.ai — December 19, 2026. GPT-6.2 exact arithmetic. Category C, not a record submission. This supplement to the full-head one-shot note does not assert a new physical witness, independent validation, native falsIF.ai admission, or Governor release.

## Exact transfer

Let J_k be the reference coefficient intervals used in the earlier note, x_k the true head coefficients, and F_k fresh intervals independently proved to enclose the physical approximate coefficients at N=2403, F=1792. Assume the latter's total analytic head error is <= E=10^-15. Choose a point y_k of J_k nearest the corresponding fresh approximate coefficient. Then

    ||x-y||_1 <= e := E + sum_{k odd} max(0, J_k.lower - F_k.lower, F_k.upper - J_k.upper).

This statement does not require J_k themselves to be valid physical enclosures. All reference and fresh even entries must be zero. Overlap alone is insufficient for a tight bound; overlap plus a bound on the total fresh interval widths supplies a sufficient e. The head functional f_1 - sum_{k>=3}|f_k| is 1-Lipschitz in the l1 norm, so for the fixed one-shot mixture R=(1-p)D+pL the head perturbation costs at most (1-p)e, once, without separate cancellation penalties.

The prior verifier's exact W lower W0, computed with tail debit tau0 and with its original conservative E debit retained, bounds the reference box mixture including that debit. Reinstating the known rational debit gives a head-only plus stopping-tail lower B = W0+(1-p)tau0; round down in the implementation. For a newly authenticated global fourth-derivative RMS cap C, Cauchy–Schwarz and the convex midpoint tail estimate from the parent note give

    W(R) >= B - (1-p)(e + C sqrt(sum_{k>=2405 odd} k^-8)).

The implemented sum uses 2048 upward-rounded terms plus 1/(14*6500^7). Comparing the resulting lower with an upward rational enclosure of pi/(2T) certifies K_G <= T, conditional on the fresh physical proof and the global C cap. The earlier E debit is intentionally retained in addition to the fresh E; no optimistic error cancellation is assumed. The source-linked rounding realization and universal transfer are as in the parent note.

## Actual exact results (fixed-point BigInt, scale 10^60)

The pinned source has total odd interval width <= 101675028 * 10^-18. The old global cap is C=847012311/1024.

| T | Maximum certified e at old cap | Largest integer C if e is bounded by reference total width + E |
|---|---:|---:|
| 1.77966647401 | 5096099 * 10^-18 | 826914 |
| 1.7796664744 | 198518862 * 10^-18 | 827407 |

The weaker competitive target 1.7796664744 is below both Tiruviluamala's listed 1.7796664745* and the cited tighter reported 1.7796664744144. It tolerates the entire reference width plus E at the original global cap, whereas the tighter target does not. This is a fallback for publication-critical witness recovery, not further optimization. No new bound is claimed as established. The hybrid cap 823827 remains hypothetical unless independently established.

Seven negative controls were rejected; exact one-unit boundaries for the reported e and integer C thresholds were tested. Feeding the reference itself in the fresh slot is explicitly a synthetic interface check, not an independently generated witness. The actual reference calculation and controls ran in V8 using the committed code; the standalone OS wrapper is staged but not separately run.

## Replay

Use the original pinned head JSON and prior result.json at the parent note's immutable commit c2abbfa21d9c44670fb9f7fc976c2dadcbfd7e10. The CLI validates the pinned head SHA-256 and prior result Git blob. Optional fresh_head.json must come from a separately valid source-matched execution; the CLI cannot certify that provenance by parsing its shape. Do not redistribute upstream source data.

    node run.mjs head_2403.json result.json [fresh_head.json]

See the parent note for original source links and attribution to Du, Wright, Gu and Tiruviluamala (and Ren/Peng and BMMN). The missing physical high-cutoff head and repaired derivative panel transfer remain actual mathematical evidence obligations. No catalogue PR has been opened.
