# Direct mixed-head ingress, conditional proof supplement

Zach Sparks, falsIF.ai. 2026-12-20 UTC. Exact arithmetic by GPT-6.2. **Category C, not a record or catalogue submission.** Frozen targets 1.77966647401 and 1.7796664744; current catalogue 1.7796664745* (Nakul Tiruviluamala, Dec 18, PR #1217). No new physical coefficient computation, derivative contraction, native admission/receipt or Governor release.

## Transfer without the historical head reference

Keep the previously published one-shot kernel R=(1-p)D+pL, the same rational parameters, N=2403, and the same universal sign-correlation transfer. Suppose fresh independently valid intervals F_k enclose the physical approximate D coefficients dtilde_k for k<=N, with sum of absolute physical errors <=E. Let G_k enclose the nonnegative Hermite coefficients l_k of L, and let U enclose L(1) from above. Let I_k=(1-p)F_k+pG_k. Define

    B = lower(I_1) - sum_{odd k=3..N} max(abs(lower(I_k)),abs(upper(I_k)))
        - p (U - sum_{odd k=1..N} lower(G_k)).

The stopping tail sum equals L(1)-sum_{k<=N} l_k by Gaussian Hermite Parseval and positivity, so the last debit is valid. The actual mixed head differs in l1 by at most (1-p)E, and W is 1-Lipschitz in that norm. If the globally authenticated angular fourth-derivative RMS cap for D is C, the D tail is <=C s, where s=sqrt(sum_{odd k>=2405} k^-8). Thus

    W(R) >= B - (1-p)(E + C s).

The convex midpoint integral bound and 2048 explicit terms are as in the parent note. A strict positive lower W with 2 T W > pi proves K_G^R < T by the previously derived universal tensor/sign inequality. This direct evaluation needs no reference coefficient agreement, overlap, or historical head projection. It also avoids separate triangle/cancellation debits on uncertain individual coefficients. It does not dispense with physical validity of the fresh intervals, the analytic E bound, or the global C proof. No new digits are optimized.

## Exact diagnostics

Core evaluated in V8 on the pinned source head (blob f62b12697ba2222d12ac68cd8a851c26a9ce0166) as a **synthetic acceptance test**. The prior W lower at the actual parent RMS improves by 1.7591866077953292087e-11 on direct evaluation. At the slightly larger inherited rational cap 847012311/1024, the sufficient total error allowance is 22688979e-18 (tight) or 216111742e-18 (fallback), compared with prior projection-based ceilings 5096099e-18 and 198518862e-18. At F=1408, E=3.602e-11, the tight target passes the reference-box test if C<=827126; the fallback if C<=827619. The next integer cap fails each respective test. F=1408 at the old cap still fails the tight target and passes the fallback on the same synthetic box. A favorable synthetic 2^-25 increase of the first interval passes both direct gates despite exceeding the old distance budgets; not a physical claim. Four malformed cases and two degraded evidence cases rejected. Exact thresholds reserve one grid unit for strictness. No physical proof is supplied by these tests.

Run:

    node direct.mjs FRESH_HEAD.json EXPECTED_SHA256 CAP_NUM CAP_DEN

The digest must come from the authentic source-matched execution, and C must come from the independently valid global derivative proof. F=1792 uses E=10^-15; F=1408 uses E=3.602e-11, conditional on their previously derived analytic error certificates. The CLI checks its supplied digest; its V8 numerical core was executed, not the standalone OS wrapper. The upstream source file is linked, not redistributed: https://github.com/theslyprofessor/real-grothendieck-c10a/blob/83b3035a648c7351fb87e0da286871b6cf574eaa/nw_cert/head_2403.json . Actual hash previously verified: 0aff6e7075d8783a5cb0f258c6245128c7a503ae8c966ddd85d09faae8657203. This run checked the pinned Git blob identity, not a separate SHA256 replay.

Attribution: Du's Fourier kernel and Mehler/Loewner framework; Wright's degree-2403 head; Tiruviluamala's one-shot construction; Gu, Peng, Ren and BMMN as cited in parent note. Our contribution here is the direct mixed-box ingress and strict rational cap thresholds, conditional on the named physical evidence. No independent verification or NSF record count.
