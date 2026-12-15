# Exact integer cardinality of a trimmed genuine cap

Zach Sparks / falsIF.ai, GPT-6.2 mathematical and computational assistance. 14 December 2026 Central / 15 December UTC. Conventional proof supplement for the frozen targets 2.2297185 and 2.2297192. Not an independent human verification, catalogue submission, native receipt, kernel certificate, or Governor release.

## Finite construction and exact cardinality

Use the actual 28-row A/B macro with the two erased sites and fixed external state 0. A path of n macros has N=138n retained seven-dimensional slots and 28n scalar slots. Concatenating the seven ternary digits of each encoded seven-dimensional point and the one digit of each scalar, in increasing macro/row/bit order, gives a bijection from the product of the full slot spaces to F_3^(994n). Its inverse splits the same consecutive blocks. Digitwise negated addition in the encoded seven-vector agrees with ternary coordinatewise zero-sum, so both this map and its inverse preserve the zero-sum triple relation, including repeated triples. There is no extra physical coordinate for a path, tag, erased hole, choice of cap, or layer sum.

Let a_A=[t^A](K(t)^n)00 be the exact admitted path polynomial coefficient including ordinary scalar multiplicity. The pinned record-cardinality proof gives the exact number of records at composition (A,B):

    R_n(A,B) = a_A * binomial(N-A,B) * 64^(N-A-B).

Keep only A,B>=0, A+B<=N, 9B<=718A and 6A<=137B. Here A is the marked seven-slot count and B the ordinary active seven-slot count. The record IDs determine the full path, fixed isolated labels, and physical scalar values; they are not internal random choices of the filling cap. For a fixed actual seed cap of dimension m and the actual frozen round prices, the forest and fiber proof gives a genuine filling cap inside every such record of size at least 2^(-E) X^A Y^B, where d=131072 and E=(8d+1)m+3154d. This depends on the pinned finite simultaneous node law and finite geometry, and is not inferred from the polynomial alone.

Write the positive rational prices as X=U/L and Y=V/L with L=lcm(den X,den Y), U=LX and V=LY positive integers. Use the common integer denominator Q=2^E L^N and define

    W(A,B)=U^A V^B L^(N-A-B),
    k(A,B)=ceil(W(A,B)/Q) = floor((W(A,B)+Q-1)/Q).

Since A+B<=N, every exponent is nonnegative. The weight identity is W/L^N=X^A Y^B. An integer cardinality at least W/Q is at least k. For each record choose the lexicographically first filling cap of size at least k (one exists by the finite forest proof); retain its first k vectors. The trimmed set is a cap by inheritance. The finite record recovery theorem forces any zero-sum triple in the union to come from the same record, and the same tag/slot recovery gives disjointness even for repeated points. Thus the flattened union is an actual finite cap and its exact cardinality, not just a lower estimate, is

    M_n = sum over the cone R_n(A,B) * k(A,B).

No search for the maximum filling cardinality is needed to specify this number. The enumeration of an actual cap at these immense sizes is a mathematical definition, not an executed point-list computation. The count formula is exact conditional on the pinned ordinary physical proof.

## Strict extraction as a natural-number inequality

Put Z=sum_cone R_n(A,B) W(A,B). Summing the inequalities W<=Q*k gives Z<=Q*M_n. For a target tau=tn/td with positive integers tn,td, it suffices to prove

    Q * tn^(994n) < Z * td^(994n).

This gives tn^(994n) < M_n * td^(994n) by multiplication monotonicity and cancellation of Q>0. Cartesian powers of the actual finite cap then give Lambda >= M_n^(1/(994n)) > tau; this step does not extrapolate finite tests. The exact strict fractions are 4459437/2000000 and 2787149/1250000.

For the actual two Gu-rate rounds the preceding spectral and tail certificates give Z/L^N >= tau^(994n) * ((1+1/100000)^n/2 - 2). Take n=100000(E+3). The binomial theorem yields (1+1/100000)^100000>2, so the bracket is strictly greater than 2^(E+2)-2>2^E. Hence the displayed integer inequality follows, without computing huge rational powers or a floating-point limit. This binds the actual exact record cardinality to a strict finite physical cap and removes the need for a real-valued cardinality interface at the final union. The older binary-seed stage has a different spectral normalization and retains its own pinned extraction proof; its output is a strict seed for the first Gu round. The shorter citation route can use Lu's strict seed directly, subject to whole-proof human verification.

## New executed binding

integer_weight.py reads the pinned exact 139 coefficients of K_00(t) and the original frozen price tuples (including the recorded price shrink). It evaluates all 8055 nonzero in-cone composition pairs at n=1 for each endpoint with the common denominator L^138, and independently with denominator (den X*den Y)^138. All 104 nonzero A-rows in each endpoint agree by exact integer rescaling, not merely by comparing rounded values. Six actual denominator/isolated-multiplicity controls reject. Since X,Y<256 and E>8*138 for every m>=1, the exact trimmed size at n=1 is one point per in-cone record; its full integer cardinality is in verification.json. This small-instance count is not claimed as competitive. Two final executions produced byte-identical JSON. The first diagnostic assumed a positive coefficient at A=1; that coefficient is zero in the actual polynomial, so the checker was repaired to select the first genuinely nonzero interior composition. No mathematical inequality failed. No original coefficient DP, price search, spectral arithmetic, or source table was re-executed.

Reconstruct coefficients.json using record_poly.cpp in the pinned record-cardinality package, and gu_results.json using frontier_check.py beside alternate_standalone.py. The exact expected input SHA256 values are 37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840 and b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc. Run with assertions enabled:

    python3 integer_weight.py coefficients.json gu_results.json > replay.json
    cmp replay.json verification.json

Expected output SHA256 04924214534ce2418dfa84ce74c0b900ac292689e8ad19dd84205a34da4694ab. Integer digests encode unsigned minimal big-endian bytes. The attached source/result archive contains derived coefficient/price data already preserved by the previous run, not the third-party flag or geometry table.

## Formal and publication boundary

IntegerRecordUnion.lean stages seven reusable core/Std declarations: list membership, disjoint duplicate-free concatenation, exact scaled finite sum, denominator identity, strict integer cross-multiplication, and their combination with the pinned actual SlotRecordLaw gluing theorem. Its conclusion supplies a duplicate-free finite list satisfying the cap predicate and strict cardinality inequality. The exact per-record filling and actual record enumeration are explicit inputs rather than hidden axioms; the ordinary proof above explains how they arise. It is uncompiled and is not the full instantiated kernel theorem. Compile SlotRecordLaw.lean from the exact record-gluing intake, then IntegerRecordUnion.lean using pinned Lean 4.36.0, and preserve actual diagnostics and axiom reports. Native independent source/profile admission and included compute qualification still required. Do not claim execution.

Dependencies (immutable):
- [Finite forest and fiber proof](https://github.com/zpsparks2026/optimizationproblems/blob/afd29cf4b5cb7eed8ae15129e2dbfe56f8503c33/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/forest-transfer/FOREST_TRANSFER_AND_REVIEW.md).
- [Actual slot/record gluing](https://github.com/zpsparks2026/optimizationproblems/tree/e3ae2cb5b281ada96afe16a7f4b1e2331c5f4102/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/record-gluing).
- [Exact record polynomial](https://github.com/zpsparks2026/optimizationproblems/tree/192066f7c9949b9b32c74d562f22a08a13009715/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/record-cardinality).
- [Compact spectral proof](https://github.com/zpsparks2026/optimizationproblems/tree/509610cd85ccfff22f58f4c2884e734f79734167/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/compact-spectral).

Credit Lu (geometry and grouped recursions), Lin/LaVerdi/DEGKM (row gadget), Wu/deletfsi (scores and flag table), Alex Gu (simultaneous finite node law), Zach Sparks/falsIF.ai and GPT-6.2 (two-hole construction, finite transfer and exact checks). Qian is an optional prior seed citation. Source rights preserved. Current catalogue on Dec 14: 2.229710563* and unstarred 2.229671139787; both frozen endpoints remain competitive. The 35 open upstream PRs were reconciled with the previous changed-file inventory; new #845 and #846 do not modify #4a. The current AI policy requires actual human contributor review and verification of the entire AI-provided argument and sources. No such attestation exists. No upstream PR or qualifying NSF record, no native admission or execution, no Governor release. This note is C-route conditional research evidence only.
