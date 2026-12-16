# Fresh-head distance transfer for the cutoff-2403 candidates — 2026-12-16

Zach Sparks / falsIF.ai; mathematical derivation and exact arithmetic by GPT-6.2. **Category C conditional research note, not a catalogue record or native evidence receipt.** Credits: G. Du's physical kernel and engine, Alex Gu's stopping rule, Devin Wright (NIGHTFALL)'s degree-2403 head, and Peng's underlying projected error formulas. No third-party source or coefficient data redistributed.

## New conventional lemma (no historical-run validity assumption for the reference intervals)

Fix the same kernel D, odd cutoff N=2403, frequency cutoff F=1792, and projected approximation and error bound E<=10^-15 as in our [previous conditional transfer](https://github.com/zpsparks2026/optimizationproblems/tree/8cb2f3f6ce2870e3250128a5e30b7b5adc746c58/research-artifacts/falsifai-10a/cutoff-2403-20261216). Let I_k=[l_k,u_k] be the reported reference intervals in [Wright's pinned archive](https://github.com/d3lefts/d3lefts/tree/48ea993beb8a38dcec575664af9aea521b6c5704/research/optimization-constants/2026-12-16/10a). Suppose a separately valid computation of the same approximate coefficients produces intervals J_k=[v_k,w_k]. Set

    e = sum_{odd k<=N} max(0,l_k-v_k,w_k-u_k).

The reference intervals need not themselves be physically valid for this transfer. Let t_k be the true approximate coefficient in J_k and clamp it to I_k, obtaining t'_k. Then sum|t_k-t'_k|<=e. Form an odd absolutely summable formal series D' by replacing only the head of D with D'_k=D_k+(t'_k-t_k). The tail of D' is exactly the tail of D, and the head discrepancy from t' is exactly the original projected error, <=E in l1. Consequently the previous exact renewal lower-bound arithmetic applies to D' using I and the same actual tail cap. This is algebraic: the proxy D' need not be a realizable sign kernel.

For fixed p,s and the nonnegative even continuation series C (||C||_1=c<1), write R(D)=((1-p)D+pL)/(1-pC) and analogously R(D'). In the absolutely summable coefficient algebra,

    ||R(D)-R(D')||_1 <= (1-p)/(1-pc) ||D-D'||_1 <= e.

This follows by the absolutely convergent geometric series for (1-pC)^(-1); 0<=p<1 and c<=1. The signed norm W(F)=F_1-sum_{k>=3}|F_k| is 1-Lipschitz in that norm. Therefore W(R(D))>=W(R(D'))-e. Only the actual R(D) needs realizability for the dimension-free Grothendieck transfer.

If a prior arithmetic upper endpoint U is certified under the proxy premises, and a frozen target T>U, the sufficient condition is

    e < (pi_lo/2)(1/U-1/T),

where pi_lo<pi is proved by exact Machin bounds. This follows from W(R(D'))>=pi/(2U) and the strict positive gap. It incurs **one** total extension charge, rather than separately penalizing the signed head, linear coefficient, and cancellations. If every fresh interval overlaps its reference interval, e<=sum widths(J); if not, the exact distance formula still applies. For actual coefficient enclosures, use the same projected approximant and retain the original E once, not an extra charge per coefficient in this lemma.

## Exact conditional budgets

The previous published upper endpoints, rounded outward to the rational U values used here, give:

| Candidate T | Required tail premise | Sufficient e <= (integer)/10^18 |
|---|---|---:|
| 1.7796665145 | actual repaired C4 <=847012311/1024 | 47607254 |
| 1.779666512 | actual repaired hybrid C4 <823827 | 115575957 |

The exact sufficient gaps lie strictly between each integer and its successor on that scale. No new candidate digits are claimed.

Independent connector-side extraction of the pinned archive (three member CRCs/lengths checked; prior archive SHA check retained) gives exact sum of 1202 odd interval widths 0.00000000010167502774889629329287578... and 1202 exact even zeros. Replaying the C++ upward binary64 addition for each width and the sequential sum in exact integer units of 2^-1074 gives 0.00000000010167502774890225893294835..., matching the JSON's outward decimal 1.01676e-10 and reported log's 1.017e-10. The reported precision is 1536 bits, 4 threads, MPFR 4.2.1; the pinned C++ source uses an actual precision argument and a hardcoded MPFR1024 output label. The 1024-bit failed run is a separate reported log. This is a consistency check, not cryptographic attestation that the original process ran with the stated inputs and compiler settings.

The old reported width ceiling 101675028/10^18 is less than the hybrid budget and greater than the original budget. A **fresh independently valid** overlapping family whose total width is no larger than that ceiling would therefore suffice for the hybrid head transfer (with its actual hybrid tail and inherited premises), without needing to authenticate the historical engine execution that produced the reference intervals. The original target may still pass if the exact distance e is sufficiently smaller than the width. No fresh family was obtained here; the old widths are not evidence of fresh width.

## Replay and boundaries

Use source-linked original ZIP by the pinned URL; do not redistribute the noncommercial upstream data. On an independently qualified operator's output run:

    python fresh_transfer.py --self-test
    python fresh_transfer.py --archive ORIGINAL_ZIP --fresh VALIDATED_FRESH_HEAD.json

The Python self-test ran locally: 2352 exact projection cases, four invalid binary64 encodings rejected, containment/disjoint controls, both strict boundary checks, and outward-display controls. Actual archived member extraction and width simulation executed separately in JavaScript via the repository connector. The Python archive/fresh CLI is staged, not run on real bytes in the local OS (no fresh physical family and no mounted upstream ZIP). No upstream pair calculation, reserved derivative work, native run or Governor release was duplicated or claimed. The code's numeric pass is deliberately not a physical receipt. Qualification still requires actual fresh valid enclosures (or authenticated historical source-matched evidence), global repaired C4/analytical premises, independent admission and substantive native integration. Only a complete A-eligible proof may be submitted as a starred record.
