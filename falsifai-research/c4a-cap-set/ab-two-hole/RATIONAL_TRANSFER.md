# Elementary outer-transfer certificate (supplement, 2026-12-13)

Author: Zach Sparks / falsIF.ai research. Generated and locally checked by GPT-6.2. Independent external verification, human contributor review, native admission and Lean certification remain pending. This supplement does not change the published strict threshold Lambda > 2.2296884. It replaces the outer Perron-Frobenius step in PROOF.md with an elementary induction and gives a finite tail cutoff. It still relies on Lu arXiv:2611.30110v1 for the physical alphabet, grouped-node price theorem and filling; it is not an independent proof of those results.

Let L,U,V be the nonnegative normalized matrices represented by the integer DP enclosures in alternating_exact.json (scale 10^40). The record-count, synchronization, filling, dimension 994 per macro, and tilted-tail argument in PROOF.md give in-cone normalized mass at least (L^N)_00-(U^N)_00-(V^N)_00. For an entrywise nonnegative matrix M and a positive vector w with first coordinate 1, M w >= r w and M e0 >= A w imply by induction M^N e0 >= A r^(N-1) w for every N>=1. Both inequalities reverse for upper bounds. This follows directly by multiplication with M preserving componentwise order; it uses no spectral theorem.

Here are the rational witnesses. Each vector is (1,p/10^6), each rate is m/10^6. A=0.64 for L; B1=0.38 for U and B2=0.635 for V. The same witnesses work for both forward and reversed traversal enclosures.

| target | L: p,m | U: p,m | V: p,m |
| --- | --- | --- | --- |
| 2.2296877 | 1495412,1242940 | 2147556,887200 | 1497073,1225340 |
| 2.2296884 | 1495413,1243300 | 2147594,887500 | 1497075,1225700 |

All six componentwise inequalities and first-column comparisons per round/direction are checked by exact cross multiplication in compact_cone.py. Both upper rates are below the target ratio H=(target/2.2292)^994, and each lower rate r is strictly above H. Let t be the greater upper rate. The exact integer inequality 320*m^81 >= 1015*t_int^81, with t_int=10^6*t, holds in both rounds, where m=10^6*r. Because r>t, for N>=82 we have (B1+B2)*t^(N-1) <= 0.32*r^(N-1). The normalized mass of cone records is therefore >=0.32*r^(N-1). The analogous sufficient cutoff at N=81 fails (this does not assert a sharp cutoff for actual mass).

Restoring 2.2292^(994N) and applying Lu's positive length-independent filling constant gives genuine cap sets of size at least c*0.32*2.2292^(994N)*r^(N-1) for every N>=82. Taking roots and the capacity limit gives Lambda >= 2.2292*r^(1/994) > target. This explicitly separates the finite record-count cutoff from the asymptotic capacity claim; it does not give a standalone finite cap cardinality without the filling constant.

Reproduction: use the pinned predecessor verify.py as described in PROOF.md, run python3 alternating_exact.py, then python3 compact_cone.py (assertions enabled). The second script checks the SHA256 of its exact input, 42717ed17577c3a56312f7465914cc945bafee4de74d0e44433516c257caf3b2. Output: four PASS lines, 12 compact certificates, 4 effective cone checks. Source SHA256 f0b36827c97fbb9092f39698aea5fab616b83a4de0dc3ed60583d529016d2920. No competitor code or data used in this supplement. Prior credits in PROOF.md remain unchanged. This is a supplemental ordinary proof step, not a new record or a claim of formal/native/independent certification.
