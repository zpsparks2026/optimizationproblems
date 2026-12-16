# Direct finite integer bridge — conditional theorem supplement

2026-12-16. This note concerns the direct two-hole route and does **not** assert a new cap-set record, completed physical construction, kernel certificate, independent human verification, or Governor release. The original numerical rows and source proof are pinned at https://github.com/zpsparks2026/optimizationproblems/blob/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/PROOF.md. The earlier binary node composition is pinned at https://github.com/zpsparks2026/optimizationproblems/tree/962f71e9349c1c7fd29427a82021f38e55ef32a9/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/node-composition. No new decimal was sought.

## Integer lemma

Write J = ((a,b),(c,d)), C_n = (J^n)_{00}, e_0 = (1,0)^T. Suppose all quantities are nonnegative integers, u>0, and v>=0, with

    J(u,v)^T >= r(u,v)^T,
    2u J e_0 >= r(u,v)^T

coordinatewise. By induction on n>=1, positivity preserves the order, giving 2u J^n e_0 >= r^n(u,v)^T. Cancel u>0 to get 2 C_n >= r^n.

For positive h,k, put G=kh, r=k(h+1), n=h(E+2). The elementary binomial inequality (h+1)^h >= 2 h^h follows from its constant and linear terms, including h=1. Hence r^n >= 2^(E+2) G^n > 2^(E+1) G^n, so C_n>2^E G^n. If a genuine cap of size N in dimension Dn satisfies

    p^(Dn) C_n <= 2^E G^n q^(Dn) N,

with p>0, then multiplying the strict lower bound by p^(Dn) and cancelling the positive common factor proves p^(Dn)<q^(Dn)N. For q>0 this is a strict finite lower bound on cap-set capacity by Cartesian powers. The proof requires one physical witness at the specified width; it neither asserts that the witness exists nor evaluates its astronomical powers.

## Exact rational-to-integer normalization

Let the actual source weight matrix be A/T, A nonnegative integral and T>0. If entrywise p^D T J <= G q^D A, then nonnegative matrix multiplication gives (p^D T)^n J^n <= (G q^D)^n A^n. Given a genuine cap at that width with (A^n)_{00} <= 2^E T^n N, cancel T^n to obtain the previous physical inequality. Thus floor certificates and one uniform loss suffice; per-macro losses do not. This is not a claim that the exact source weights or physical loss have been independently established here.

## Frozen rows

Use D=994, G=10^12, h=100000, k=10^7, r=1000010000000, E=m(2592*131^6+1). With u=b,v=r-a, all four vector inequalities hold for each of the actual three frozen matrices. The checked rows are in result.json, including exact margins and widths. Targets 2.229, 2.2297185, 2.2297192 correspond to rationals 2229/1000, 4459437/2000000, 2787149/1250000. The third row's input seed 2.229709 is weaker than the second target. The source row input seed dimension, loss, target, matrix and sufficient dimension were compared to the hash-pinned original JSON. No physical premise is silently supplied.

## Replay and formal status

Run `python3 check_bridge.py direct_results.json` and `python3 -O check_bridge.py direct_results.json`; the recorded outputs match byte-for-byte. The small-control enumeration is adversarial support, not a substitute for the universal induction. Five one-premise deletion counterexamples, three gap controls, two normalization controls and three extraction controls are retained. `DirectIntegerBridge.lean` stages the bridge using historical Plan I helper theorems. It must be compiled against exact Plan I and independently admitted on an authorized route. No Lean compiler was available locally and no new native receipt was obtained. The physical count, actual floor proof, end-to-end human verification and source rights review are still needed for submission under Amendment A.
