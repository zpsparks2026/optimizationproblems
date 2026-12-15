# Exact parent RMS arithmetic and robust fresh-head ingress (conditional)
2026-12-15 — Zach Sparks / falsIF.ai, GPT-6.2 derivation and exact arithmetic. Category C only. No new catalogue record, no physical replay, no native admission or receipt, no Governor release.

## Pinned inputs and attribution
The dimension-four rounding kernel and original 2048 parent panel endpoint data are G. Du's [certificate at ed68015e](https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245/upper-bound-exact). Alex Gu's [repair verifier and proof at d94d46a](https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/tree/d94d46aded5a78898a771ecf8aef09ceafa775fb/real-grothendieck-constant) bisect each parent arc and check both children against its original endpoint. Credit Gu for Gaussian continuation, Bo Peng and Junyu Ren for the underlying Fourier approach. Our prior [finite-stage exact transfer](https://github.com/zpsparks2026/optimizationproblems/tree/549dad8491ce83898cdf9fd46a3725a8d0bbbd53/research-artifacts/falsifai-10a/renewal-envelope-20261214/public-head-transfer) supplies the Q120 constant and tail weights. No third-party inputs are redistributed.

## Parent RMS identity
For each original parent j, decode its published decimal ball upper endpoint exactly as U_j=(m_j+r_j)10^{e_j}. If the actual fourth-derivative magnitude is bounded by U_j on that parent (or on both of its children), then the normalized quarter-circle mean-square bound is sum_j U_j^2/2048. Bisecting all equal-length parents and duplicating their U_j gives exactly the same weighted sum: sum_j (U_j^2+U_j^2)/4096. This is an identity of arithmetic, not a claim that the actual derivative comparisons passed. Source inspection confirms Gu's child indexing is 2j and 2j+1, and Du's verifier uses the partition [k*pi/(2n),(k+1)*pi/(2n)] and checks the upper bound against the exact stored endpoint. The independently decoded 2048 parent endpoints give RMS in [827160.453903695815,827160.453903695816], strictly below Du's stated 847012311/1024. This supports the two weaker competitive frozen targets IF the parent magnitude lemma and head certificate hold. It does not meet the strongest 1.7796685465 cap. The reported Gu repaired RMS <=824519 would support that stronger target, but is not a new authenticated execution receipt here.

## Robust fresh-head ingress
An overlap between two intervals alone never proves that a value contained in one is contained in the other: e.g. [0,1] overlaps [1,100]. Instead let the published outward interval be I=[l,u], the independently authenticated fresh outward interval J=[v,w] and A in I the original fixed midpoint. Then for every x in J,
|x-A| <= max(A-l,u-A)+max(0,l-v,w-u).
The second term is at most width(J) when the outward intervals overlap. Sum over 802 odd coefficients, retaining the original projected quadrature allowance. Thus fresh replay need not exactly reproduce old endpoints: authenticated fresh enclosures with the sum of outward extensions (or the larger width sum) below the additional exact budget suffice. Even coefficients are required to be zero. This eliminates any need for a historical host attestation *if* a genuine fresh physical enclosure and its source/profile receipt are obtained.

For the single-stage transfer the multiplier of the total coefficient error is 1-p+p C(1)<=1. Use the upper bound 1 for both the tail charge and additional head charge. With Q120 scale S, stored base b, upward pi P, root R=1+floor(sqrt(weight*S)), and derivative ceiling n/d, the integer gamma=b-ceil(R*n/d)-ceil(S*extra) suffices. For target t/10^10 require 2*gamma*t>P*10^10. This exact strict test yields the following conservative *additional* l1 budgets, not new endpoint digits:

| Target | Parent RMS ceiling | Reported Gu ceiling 824519 |
|---|---:|---:|
| 1.7796685580 | 2.332787e-9 | 6.604115e-9 |
| 1.7796685552 | 9.44115e-10 | 5.215443e-9 |
| 1.7796685465 | does not pass | 9.00641e-10 |

The table uses the CPU midpoint route. The exact hull-route gates are also in WIDTH_GATE.json; the fresh_gate.mjs executable implements the CPU route only. All ten positive boundary budgets pass and adding one unit of 1e-15 fails. Both strongest parent-route cases fail at zero additional error. On stored CPU/GPU data used strictly as *fixtures*, the width upper bounds are 1.8135e-11 and 2.65874e-10; the GPU extension relative to CPU is at most 1.23907e-10. Four adversarial fixture types were rejected, including a huge overlapping interval. Neither fixture is a new physical replay.

## Reproduction
Fetch the pinned original tail JSON and pinned prior RESULT.json locally and execute:
    node parent_gate.mjs /path/to/c10a_v2_tail.json /path/to/public-head-transfer/RESULT.json
Then, if an authorized executor provides actual authenticated fresh head enclosures:
    node fresh_gate.mjs /path/to/c10a_v2_eng1_p181.json /path/to/authenticated_fresh.json 944115
for the primary frozen target using the parent cap. Use 900641 for the strongest frozen target only with the reported repaired cap actually established. The scripts check pinned input hashes and implement exact integer gates. The exact cores ran in the connector JavaScript engine, with identical numerical replay for all 12 target/scenario gates; standalone Node CLI wrappers were not separately OS-executed. The output alone cannot authenticate an arbitrary supplied fresh file or prove the derivative lemma. Capture its SHA256, source commit, compiler/runtime and command, actual receipt, and independently admitted native validation separately.

## Outstanding
Actual complete repaired derivative magnitude evidence and authenticated physical head enclosures remain necessary. The existing separate derivative worker's reservation is preserved and was not duplicated. No new paid resources, no catalogue submission, no independent external certification, no kernel or Governor release; Category C research supplement only.
