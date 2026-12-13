# Finite returning cone-block certificate for the cap-set path

Zach Sparks / falsIF.ai, mathematical derivation and local exact computation by GPT-6.2, 13 December 2026. This is a shorter alternative to the infinite transfer-matrix growth argument for the already published strict candidate Lambda > 2.2296884. It does not change the threshold, claim a second record, or certify native execution or Lean. The auxiliary alternate node-law candidate remains Lambda > 2.2296864. All cited physical filling and original finite matrix enclosures remain dependencies.

## Single-block repetition lemma

Let D=994 and f=2.2292. Let A denote the normalized admitted-macro matrix. Let L be its nonnegative entrywise lower enclosure, and U,V nonnegative upper enclosures of the two unrestricted tilted matrices, as in the pinned original PROOF.md, section 3. In the formulas below matrices are divided by their respective integer scales. For each length n, the normalized mass W_n of returning 0-to-0 records in the closed cone 9B<=718A, 6A<=137B satisfies

    W_n >= (L^n)_00 - (U^n)_00 - (V^n)_00.

Indeed, each record outside the cone has weight no greater than its weight in at least one tilted sum; both upper bounds remain valid when the macro tests are omitted. Subtracting twice in an overlap only weakens the lower bound.

Suppose for a positive tau there is even one integer n>=1 for which the displayed difference is strictly greater than (tau/f)^(Dn). Let B_n be the finite family of returning cone records, including active/isolated choices and scalar signs. Concatenate any k members of B_n. The path gluing condition holds because each block has the same fixed endpoints. Both cone inequalities are additive, hence all concatenations remain in the cone. The path projection lemma proves injectivity for the complete concatenation, and active/isolated labels and scalar values are recoverable. Their normalized total weight is exactly W_n^k.

Apply Lu's Proposition 5.2 and the fixed-height physical forest transfer to the **entire** concatenated record, not separately to each block. The lower filling constant c>0 is independent of the counts and their ordering; it is incurred once per full record. The two-color exclusion and record recovery establish the cap property of the union. Consequently

    r_3(Dnk) >= c f^(Dnk) W_n^k.

The capacity limit gives Lambda >= f W_n^(1/(Dn)) > tau. This does not assert a cap of size W_n in finite dimension, and would be invalid if the filling constant were paid once per block instead of once per full record. In particular it eliminates the need for a quantitative value of c, a Perron eigenvector, a convergence-rate estimate, or a giant finite physical cap dimension. All physical filling assumptions still have to be supplied by the cited theorems.

## Directed-rounding block test

Take integer enclosure matrices L0,U0,V0 on common scale Q, and t = ceil(Q*(tau/f)^994). Normalize each integer entry by t, storing on scale Q; floor L0*Q/t and ceil U0*Q/t,V0*Q/t entrywise. Multiply nonnegative matrices using integer products and directed division by Q; lower powers round down, upper powers round up. Induction on the multiplication tree preserves all three enclosures after division by (t/Q)^n. For n a power of two, repeated squaring suffices. If the integer difference of the three 00 entries exceeds Q, the above lemma applies because t/Q >= (tau/f)^994.

The verifier uses the pinned existing matrix outputs, validates their SHA-256 hashes, tests the exact integer comparison and cross-checks binary powering. It also rejects a length-one control and a target increased by 0.0001 at the certified block length. These controls mean the sufficient certificate does not pass, not that the altered mathematical bound is false.

| Source-law route | Seed | Strict output | Sufficient returning macros | Smallest certified margin across tested evaluations (ppm, rounded down) |
|---|---:|---:|---:|---:|
| Original | 2.229206468135 | 2.2296877 | 16384 | 59709 |
| Original | 2.229673076 | 2.2296884 | 32768 | 226424 |
| Alternate | 2 | 2.2293447 | 32768 | 80181 |
| Alternate | 2.2293447 | 2.2296859 | 32768 | 189747 |
| Alternate | 2.2296859 | 2.2296864 | 65536 | 745573 |
| Alternate, source seed | 2.22967738322 | 2.2296864 | 65536 | 192983 |

All 16 matrix-enclosure evaluations and 32 controls pass. The final original forward normalized lower difference is 12264247346478940922279612561268951267700 / 10^40, strictly greater than 1. The block dimension is 32,571,392, **not** an explicitly constructed finite cap witness.

## Reproduce and provenance

Use Python 3 with assertions enabled: python3 cone_block.py. Obtain the input JSON files from the original and alternate public packages (same directory). Original PROOF.md: commit 24f521f6f1945872fe3f885701df32f87785a207. Original exact JSON package: c601dfc31a944375f4623cf3133ea9b925740e67. Alternate node-law proof and JSON/log: 81fffabdca63cd311ae570e9a4bb08163a0b203e. The checker itself is at 35fdf3c4ca02738bba88b02ecf2fbefd361b718d. If replaying the original checkers, follow each pinned package's own instructions first. This supplement does not redistribute third-party source or tables.

SHA-256:
- cone_block.py: 91fdf9ca79b0bc241ecd29c36e464e0d7d2d8f6e95f99465e48f709126488389
- cone_block.json: 9bad43f5609a465f6b6491a4235f280b2dda50d3860aa073fc6b3e2426f60710
- cone_block.log: a391c10967e42a4c0776d40f13d661070576b005078442d42574d339eb67f083

The original construction cites ZeHua Lu, arXiv:2611.30110v1, in particular Proposition 2.3(1), Lemma 5.1, Table 2, Proposition 5.2 and Theorem 1.1. The alternate route uses the cited competing node-law theorem at deletfsi/cap-set-growth-constant@31f13067357a8e237af064b931f5fd94bdba61dc. No independent recompilation of those source theorems is claimed. The six old recursive physical hypotheses are not assumptions of this path argument, but the new path's geometry, matrix soundness, and physical filling interface must still be justified. This is exact local evidence and a conventional proof simplification, not a full kernel certificate, an independent review, native falsIF.ai admission, a Governor decision, or a catalogue submission. Actual human review and verification are required by the upstream AI contribution policy before submission. No change to the published threshold or additional NSF record is claimed.
