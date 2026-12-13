# Coarse integer-grid returning-block certificate

Zach Sparks / falsIF.ai, derivation and local calculation by GPT-6.2, December 13, 2026. Scoped arithmetic supplement to the existing candidate Lambda > 2.2296884 and alternative > 2.2296864. No new endpoint, record, physical theorem, external review, native admission, Lean execution or Governor release.

Let S=10^40 be the previous matrix grid and Q=10^9. Retain the exact main lower L and unrestricted tail upper U,V matrices from the pinned forward calculations. Write f=2.2292, d=994, r=tau/f. Take B=ceil(Qr). Scan the binary digits of d from left to right, starting t=Q and exponent m=0. At each digit square t with upward rounding to the Q-grid (m doubles), and when the digit is 1 multiply by B with upward rounding (m increases by one). At all stages t/Q >= r^m, because all factors are nonnegative and the rounding is outward. Thus T=t/Q >= (tau/f)^994 without a large exact power in the formal proof.

Normalize each original grid integer x by the divisor S*t, using numerator x*Q^2. For the lower matrix use floor, for both upper matrices use ceil. The resulting grid matrices P0, P1, P2 satisfy P0/Q <= L/T, P1/Q >= U/T, P2/Q >= V/T entrywise. Here L,U,V denote the matrices on scale S, i.e. the underlying rational matrices, not their raw integers. For any integers n>=0 and b>0, floor quotient c is certified by c*b <= n < c*b+b; ceiling quotient c is certified by n <= c*b < n+b. The inequalities characterize the corresponding rounded quotient. This supplies a division-free checker. The two independent local arithmetic implementations below use those cross-multiplication inequalities at every rounding.

For nonnegative matrices entrywise order is preserved by multiplication. If A/Q <= X, then (A/Q)^2 <= X^2, and the entrywise floor of A*A/Q gives C/Q <= (A/Q)^2. Reverse the inequalities and use ceil for an upper enclosure. Inducting through k squarings gives P0/Q <= (L/T)^(2^k) and corresponding upper enclosures for the tails. Consequently if Q+P1[0,0]+P2[0,0] < P0[0,0], the underlying in-cone returning mass is strictly above T^(2^k), hence above (tau/f)^(994*2^k). Apply the finite returning-block repetition lemma in CONE_BLOCK_TRANSFER.md to pass to capacity, provided the original matrix enclosures and physical filling interface are valid. This step does not certify those dependencies; it does not assume a finite weighted count is a cap size. A uniform physical filling constant is still essential.

Exact local forward results:

| Route | Seed | Target | Returning macros | T*Q | Final main grid entry | Margin ppm |
|---|---:|---:|---:|---:|---:|---:|
| Primary | 2.229206468135 | 2.2296877 | 16384 | 1242894423 | 1037538962 | 37538 |
| Primary | 2.229673076 | 2.2296884 | 32768 | 1243282921 | 1157890927 | 157890 |
| Alternative | 2 | 2.2293447 | 32768 | 1066647990 | 1146133398 | 146133 |
| Alternative | 2.2293447 | 2.2296859 | 32768 | 1241897190 | 1191891390 | 191891 |
| Alternative | 2.2296859 | 2.2296864 | 65536 | 1242173421 | 1754527911 | 754527 |
| Alternative | 2.22967738322 | 2.2296864 | 65536 | 1242173421 | 1233196658 | 233196 |

Both upper grid entries are 1 at every terminal block. The six calculations passed 1266 directed-quotient checks and rejected 1266 one-unit wrong-direction mutations (per arithmetic implementation). All final block matrix-squaring intermediate sums fit in 62 bits; source normalization still uses larger integers. A separately implemented JavaScript BigInt version matches all six forward main entries, margins and check counts; this is same-actor local corroboration, not an independent external verification. It also stages six bounded native core-Lean arithmetic cases with 109 theorem targets, not yet compiled or admitted. The existing physical, matrix DP, and source-law dependencies remain.

## Reproduce

Use Python 3 with assertions enabled. The two JSON files are generated outputs, not required third-party input datasets. A direct GitHub contents lookup for those JSON paths returned 404; reconstruct them from the original public source files instead of assuming they are present.

Retrieve the following four own Python sources into one directory, pinned to the indicated commits:
- [verify.py](https://github.com/zpsparks2026/optimizationproblems/blob/23e6ca751abf365bea987227d60d957d74a832a5/falsifai-research/c4a-cap-set/two-score-lu-transfer/verify.py)
- [alternating_exact.py](https://github.com/zpsparks2026/optimizationproblems/blob/c601dfc31a944375f4623cf3133ea9b925740e67/falsifai-research/c4a-cap-set/ab-two-hole/alternating_exact.py)
- [packed_certificate.py](https://github.com/zpsparks2026/optimizationproblems/blob/b69aea8ab4f0a60f2f3dbbbadc71790fd22df6c8/falsifai-research/c4a-cap-set/ab-two-hole/packed_certificate.py)
- [alternate_node.py](https://github.com/zpsparks2026/optimizationproblems/blob/81fffabdca63cd311ae570e9a4bb08163a0b203e/falsifai-research/c4a-cap-set/ab-two-hole/alternate_node.py)

Then run:
```
python3 alternating_exact.py
python3 alternate_node.py
python3 integer_grid.py
```
Primary clean replay completed in 10.71 seconds and regenerated SHA-256 42717ed17577c3a56312f7465914cc945bafee4de74d0e44433516c257caf3b2 byte-identically. The fresh alternate replay did not complete within the remaining 109-second command window; the six grid cases used the previously archived alternate JSON SHA-256 df84afe38e5b8a3b6c32526eb74b65e7fc83f61a61fc1ba63a436bf2c3f8a154. Do not represent the second clean replay as completed. The verifier rejects any mismatch in the two input hashes.

Checker SHA-256 f5d3e224b50b7c94af5ada76da2c5db9e37d4b3adf1ffd012592e185485c3c8e. Output JSON/log SHA-256 be2bf0f61c50d014610d6f9d8b8a76756e1b319957e552ce8c01b257f707f44e. Public script Git blob ba9b440085f99cc3c53df07710a9fe22262009c5 equals the locally executed file. All input data are outputs of our own prior checkers; no competitor code/tables redistributed.

The current Tao catalogue still lists 2.22967738323*; the primary and alternative candidates are numerically competitive but not accepted. The AI-use policy requires human review and verification of the AI-provided information before submission. The cited physical source-law interface remains a substantive dependency and is under separate review. This note is not a catalogue submission, nor an additional NSF record.
