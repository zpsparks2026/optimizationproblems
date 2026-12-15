# Pair-completion certificate and finite puncture induction

15 December 2026 — Zach Sparks / falsIF.ai; GPT-6.2 mathematical and computational assistance. Conditional supplement, not a catalogue record, native validation receipt, human review or kernel certificate.

## Exact local law

Use the 27 printed eight-bit masks in the Lin2026 catalogue entry (catalogue blob c071119ba80421d929a97ed8d70c56ccb19b51b0). Bits 0,1 are internal ports; 2–7 real. A ports are (bit0,1-bit1), B exchanges the raw port bits. Using A ports i,j, P=3(i+j)-2, Q=|i-j|-2(1-bit4)(i+j-1), D=i-j; A scores (4P-2D,3Q-4D), B scores (3Q,4P). Row 236 is the blocker. Credits: Linge/LaVerdi/DEGKM gadget, Wu/deletfsi score method, Lu physical alphabets, Gu weighted law.

For real six-bit masks u,v, compatibility of a third mask w (no exactly-two-ones coordinate) is equivalent to w=(u AND v) OR s, where s is a submask of 63 XOR (u OR v). The four two-bit cases prove the identity directly. Enumerate sorted pairs of the actual 27 rows; each real mask is unique. Enumerating submasks and looking up real masks produces exactly 192 compatible unordered row multisets, including repetition. An independent direct Boolean enumeration of the unordered triples verifies equality of sets, not merely counts.

Let a,b be counts of ones across the three incoming/outgoing ports. Rank(0)=rank(3)=1, rank(1)=2, rank(2)=0. The complete nonempty transition signature follows, with counts of unordered multisets in layouts A,B. D means every triple consists of identical rows; M means no blocker and the maximum sum of the indicated three score contributions is zero.

| Transition | A | B | Constant-rank condition |
|---|---:|---:|---|
|0→0|6|10|D|
|0→1|15|20|–|
|0→3|6|6|D|
|1→1|30|30|M, score 1|
|2→0|15|25|–|
|2→1|30|30|–|
|2→2|30|30|M, score 2|
|2→3|20|15|–|
|3→0|5|5|D|
|3→1|25|15|–|
|3→3|10|6|D|

No compatible transition lowers rank. On a closed triple of macros rank is constant. Rank 1 implies all rows identical. Ranks 0 and 2 imply counts a=b=2 and 1 respectively; every row is blocker-free and the combined score-a contribution is nonpositive. The actual coefficient generator's thresholds 1+root,2-root are positive and agree with the older six first-row-type thresholds because the first three types have inlet 0 and last three inlet 1. Each of the three admitted blocker-free macros therefore has positive score-a total, contradicting the local sums. This proves universal closed-macro recovery, including repetitions.

## Global puncture recovery by left-to-right induction

The left hole is row 14 bit 2 and the right hole row 27 bit 5, zero indexed. The next left hole is the complement of the previous right hole. Outer endpoints are fixed. Suppose three full paths have no exactly-two witness in retained positions but differ at some macro; take the leftmost such macro. Its left hole agrees across the paths by the fixed boundary or the preceding identical macro. Its right hole must therefore contain exactly two ones by the local law. Unless at the last macro, the next left hole contains exactly one one. The next macro then differs, but its left hole is not a witness; its right hole must again contain exactly two ones. Finite induction reaches the last right hole, which is fixed, a contradiction. Thus all path identities agree, and repeating one of two paths proves retained-label injectivity.

Any physical zero-sum triple rules out exactly two marked labels at each retained site by the checked M/U exclusion including repeated marked points (and the elementary scalar exclusion). Apply the preceding recovery to get one common path. Within that path the actual product of filling caps is a cap. If one point belonged to two path sets, assign its repeated triple to the first, first and second paths; recovery shows they coincide. Thus the union is disjoint and a cap without assuming a physical point-to-label decoder. Erasing two seven-dimensional label positions before physical realization leaves dimension 28*(5*7+1)-14=994 per macro, with no auxiliary dimensions.

## Replay and limitations

Obtain the printed row masks lawfully from https://teorth.github.io/optimizationproblems/constants/4a.html (pinned blob above), in printed order, separated by one space with trailing newline. Input SHA256 57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65. Run python3 pair_completion.py < rows.txt > results.json twice with assertions enabled; compare outputs. Source SHA256 db3119b3f18e5509a4c66101dbe03b5bf5f491eea3b363d4ed33f0ddf908d534; output SHA256 9fa982dc214e873aa322167756b3e86ada25c56df314feb7b8b47027b7d9150a. Both actual executions matched byte-for-byte. 378 pairs, 192 multisets, 22 signature cells, 1614 ordered triple/layout combinations. All 162 single-real-bit mutations of one source row were rejected. Example: 209→213 makes layout-A triple (85,85,213) a nonidentical compatible 3→3 edge. This is not a uniqueness or optimality assertion.

python3 emit_lean.py < rows.txt > SyncSignature.lean generates a draft exact finite local-law module for Lean 4.36.0/Std. Emitted source SHA256 eb5e0d73d1ea93b5a77df7a9d86aa11d15a548139e40e0f8468c1764001d5cbc. It is uncompiled; no native dispatch or independent admission. An authorized admitted operator should compile the exact emitted source and inspect the axiom query. Neither generation nor local exact computation is a native receipt.

Dependencies: [prior standalone review](https://github.com/zpsparks2026/optimizationproblems/blob/ff8bffd07ca0f8b5a731f3cb2a5ca042d814fb99/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/REVIEW.md); [actual coefficient generator](https://github.com/zpsparks2026/optimizationproblems/blob/192066f7c9949b9b32c74d562f22a08a13009715/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/record-cardinality/record_poly.cpp); [direct finite proof](https://github.com/zpsparks2026/optimizationproblems/blob/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/PROOF.md). This supplement does not redistribute a raw source table or foreign code, and does not claim to finish separately owned physical-fiber and trace integration. Both frozen endpoints 2.2297185 and 2.2297192 remain conditional pending complete source-bound review and the human contributor verification required by the catalogue. No upstream PR, Governor release, accepted record or qualifying NSF record increment.
