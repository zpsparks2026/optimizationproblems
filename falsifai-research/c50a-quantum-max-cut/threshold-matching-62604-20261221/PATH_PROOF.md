# Exact weighted five-site path and bounded threshold components

21 December 2026 — author-side supplemental proof. No novelty claim, independent verification, native receipt, or changed approximation endpoint from this lemma alone. Normalization h_ij=I-SWAP_ij, raw surplus Z_ij=h_ij-1=-SWAP_ij (as an operator); z_ij=<Z_ij> on physical states, and positive part on the circuit graph.

## Exact path support

For any five distinct qubits in order 0,1,2,3,4, the universal operator inequality is
```
Z_01+2 Z_12+2 Z_23+Z_34 <= (sqrt(13)-1) I.
```
Each swap preserves Hamming weight; in the weight-k computational basis sorted by integer bitmask, its column v has one unit entry at the bit-swapped mask. The negative weighted sum is real symmetric. Exact characteristic factors in sectors k=0,1,2 are respectively
- f0=(X+6)
- f1=f0 (X^2+4X-2)(X^2+8X+14)
- f2=f1 (X+2)(X^2+2X-12)(X^2+2X-4).
The complementary sectors are unitarily identical under bit complement. The reproducible integer checker constructs each matrix directly and computes characteristic coefficients by Newton's identities k c_k=-sum_{i=1}^k c_(k-i) tr(A^i), with exact divisibility checks. Thus all six blocks, not merely a sample of states, have the displayed spectra. Their greatest root is sqrt(13)-1; all other roots are negative or <=sqrt(5)-1. Tensor the inequality with identity on the remaining qubits and take expectation in any density operator.

Sharpness in the max-min sense: in the weight-two ordered basis [3,5,6,9,10,12,17,18,20,24], the unnormalized vector is
[2,-3-sqrt(13),3+sqrt(13),3+sqrt(13),-8-2sqrt(13),3+sqrt(13),-2,3+sqrt(13),-3-sqrt(13),2].
Its squared norm is 260+68 sqrt(13). Exact Q(sqrt(13)) arithmetic verifies that it is a top eigenvector and each of the four individual surplus expectations equals (sqrt(13)-1)/6. Consequently the exact maximum possible minimum of the four surpluses is (sqrt(13)-1)/6 (~0.4342585459). This is a local physical statement, not an approximation guarantee or claim of priority for a five-spin spectrum.

## SDP and rounding transfer

Add for every ordered distinct five-tuple the rational affine bound with right side U=2605552/1000000>sqrt(13)-1, using raw surpluses (not positive parts). The strict square check is (U+1)^2>13. With h=(1-3s)/2, the coefficient absolute sum is 9, and at the old inner center s=0 the LHS=-3, so the inherited inner radius 1/(100n^2) remains feasible. O(n^5) cuts, no new variables. The existing exact rational separator and weak optimization/repair thus transfer. No assumption that a feasible relaxation point itself is physical.

Build the graph of actual circuit edges with positive surplus >=theta=87/200. Degree <=2 by the inherited star mass <=1, since 3 theta>1. Triangles are forbidden by the inherited triangle inequality sum of raw surpluses <=0. A four-edge path on five distinct vertices is impossible because 6 theta=261/100>U. Therefore every connected nontrivial component is P2,P3,P4 or C4. This proves a bounded-component structural constraint on every feasible SDP point after adding the path cuts. A C4 with all four surpluses 1/2 is physically attainable: for bipartition {0,2},{1,3}, the weight-two state has amplitude 2 on the two same-part pairs and -1 on the four mixed pairs, with squared norm 12. All four edge expectations are exactly 1/2, checked. Thus an automatic matching at an inclusive threshold 1/2 cannot be assumed.

Two-color each component's edges. All edges of raw surplus >1/2 in a component belong to one color (none share a vertex by star mass, and P4/C4 disjoint edges are in the same color). For any dyadic p in [0,1/2], choose that color with probability 1-p if it exists, other color with p; with no >1/2 edge choose each color with equal probability. A single-edge component is always selected. This is a polynomial-time random matching; every eligible edge with surplus <=1/2 has probability >=p, every >1/2 edge has probability >=1-p, and every edge with surplus >1-theta=113/200 is isolated and selected with probability one. Exact comparisons on the repaired rational SDP point and bounded random bits suffice. This is the new global rounding opportunity beyond isolated star-mass estimates.

## Evidence and limits

Run node check.cjs; actual BigInt author-side execution checked all six characteristic polynomials (38 coefficients including leading ones), 10 exact eigenvector rows, four uniform expectation identities, four C4 expectation identities, exact rational root bracket/threshold, and three rejected mutations. No external or native execution. The path spectrum is a complete finite-dimensional operator proof; using it in the revised circuit requires a separate full scalar and bit-model certificate. No new ratio or public record from the path lemma alone.

Exploratory float probe with old Hermite coefficient arrays suggests a revised matching-angle law may exceed 0.62583; do not treat this as a result. First probe incorrectly assumed the old low-region bonus cancellation for changed parameters; corrected by deriving deficit-dependent cancellation using the pinned parity support inequality and checking the middle region. Next exact obligation: uniformly certify revised selected/unselected scalar envelopes, including every threshold discontinuity, and complete finite-bit transfer; use the existing frozen endpoint unless the exact proof closes.
