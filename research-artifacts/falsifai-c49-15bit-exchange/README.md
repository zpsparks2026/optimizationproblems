# A strict lower bound of 1.57162527229754 for C49

Zach Sparks — falsIF.ai — December 15, 2026 (US Central; December 16 UTC).
Research and computational verification assisted by GPT-6.2. Ordinary exact computational proof, not yet independently reviewed by a human, kernel-certified, or validated by the native falsIF.ai Governor. Asterisk appropriate.

## Source and delta

This is an incremental refinement of Will Kirschenman's four-state 15-bit construction, [PR #919](https://github.com/teorth/optimizationproblems/pull/919), and its [pinned source](https://github.com/willk30/optimization-certificates/tree/44f4759345d070c369faa4b25e743f8c84701044/c49a-sunflower-15bit), independently replayed by [Manan Gupta](https://github.com/mnn31/sunflower-49a/blob/dcba4c410f16f85a83020e3d0d59bd1159bafb06/collab/REPLAY15.md). Those authors retain credit for their construction, source data and prior work. The only change to the 2,140 labelled edge-word choices is to move integer word 28335 from list 12 (3 to 0) to list 8 (2 to 0). No source lists are redistributed here. Obtain them from the pinned source with its original licensing and attribution intact.

The matrix, with rows indexing initial states and columns terminal states, is
```
562 324 12 10
507 361  0  0
 83  35  0  0
139  64 41  2
```

## Exact finite combinatorial check

A triple of binary words is compatible if no coordinate has exactly two ones; this is equivalent to equal pairwise intersections of their represented sets. For any words a,b on 15 bits, the compatible third words are exactly (a AND b) OR s for every subset s of the complement of (a OR b) in 15 bits. This follows by inspecting the four possible pairs of bits. The checker enumerates every ordered edge-labelled pair and every such s, and consults membership of s OR (a AND b) in all 16 lists. It includes repetitions and counts every ordered compatible labelled triple. No symmetry assumption or sampling is needed.

Sort the three states. Let allowed mean not in {002,003,011,013,112,113}. For every compatible triple of edge words from allowed source triples, the check requires allowed destinations; if all destinations agree, all three edge choices must coincide (same source, destination and word). The exhaustive exact computation on the modified lists gives 4,579,600 ordered pairs, 1,436,311 compatible labelled triples, 846 nonzero ordered edge-list triple counts, zero violations. All lists are individually distinct and within the 15-bit range. A separate direct bitwise test on every unordered old-choice pair after deletion checks all triples involving the inserted choice once or twice; 2,288,730 pairs and zero violations. Keeping the removed choice while inserting the new choice gives two violations and is rejected.

## Transfer to unrestricted capacity

For a walk of length k starting and ending in {0,1}, write its starting bit, the k successive 15-bit edge words, and the complement of its final bit. Each output is a subset on 15k+2 coordinates. The bit order within each block is fixed consistently.

Suppose three such outputs are compatible. Their first bits force an allowed starting triple: 000,001,111 are the possibilities. By induction using the finite local rule every subsequent state triple is allowed. At the terminal states (all in {0,1}), the allowed condition excludes 011, and compatibility of the complemented final bits excludes 001. Thus their terminal states coincide. At the last block the checked equal-destination implication forces the previous states and words all to agree. Applying it backwards through every block forces all three walks and choices to agree. Hence no three distinct outputs form a sunflower. The map from labelled walks to outputs is injective: two different walks with the same output would give a compatible triple by using one walk twice and the other once, contradicting the preceding implication. This argument applies to all lengths, not just tested lengths.

With u=(1,1,0,0)^T, the number of outputs is exactly u^T M^k u. The unrestricted extremal function f(15k+2) is at least this number, regardless of uniformity.

## Directed exact arithmetic certificate

Let q=157162527229754/10^14, r=881525860071230160836868872/10^24, and
```
v = (1000000000000000000000000,
      974015008458217146579416,
      132827101959976879514544,
      235107210724808279096356)^T.
```
All entries are positive; exact integer multiplication verifies 10^24 Mv >= 881525860071230160836868872 v. Exact integer exponentiation verifies r > q^15. Also Mu=(886,868,118,203)^T >= v/10^22. Nonnegativity of M implies by induction, for every k>=1,
```
u^T M^k u >= 100 r^(k-1).
```
Taking (15k+2)-th roots along k -> infinity proves C49 >= r^(1/15) > q, using precisely the unrestricted limsup definition. No unproved spectral or tensor assumption enters this argument.

For an explicit finite certificate, write n=157162527229754, d=10^14, R=881525860071230160836868872, D=10^24, b=D n^15 and g=R d^15-b>0. For k=2^48, the exact inequality
```
100 (b+(k-1)g) d^17 > n^17 b
```
holds (verified by integer arithmetic). Bernoulli's inequality gives (r/q^15)^(k-1) >= 1+(k-1)g/b, hence the family has strictly more than q^(15k+2) sets on 4,222,124,650,659,842 coordinates. The finite inequality needs only modest-size integers, not explicit construction of all outputs. The asymptotic proof above is independent of this choice of k. The numerical exploratory Perron rate is about 1.571625272297548; only q is claimed. This exceeds the submitted threshold 1.57162506806634606505 of #919.

## Replay and disclosure

Fetch the 16 numbered text files from the pinned upstream Replay directory, then run `node verify.cjs /absolute/path/to/Replay` using Node.js. The verifier checks each original Git blob hash before applying the single delta. It recomputes the exhaustive local proof, both delta tests, the exact rational inequalities, and finite witness. The mathematical core was executed in a connected JavaScript environment on the pinned nonempty source lists; the four empty lists use their known pinned empty Git blob. The standalone filesystem wrapper has not been executed here. The finite arithmetic was also checked separately with BigInt. No human independent replay or native receipt has been obtained; this is a Stage-A computational proof submitted for independent review, not a claim of full formal certification, Governor release or catalogue acceptance. The earlier Sparks/falsIF.ai weighted-erasure bound is historical and superseded by this construction.
