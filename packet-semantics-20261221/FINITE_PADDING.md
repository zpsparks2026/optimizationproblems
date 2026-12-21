# Explicit finite auxiliary dimension for the two-direction transfer

20 December 2026 local / 21 December UTC. Zach Sparks, falsIF.ai; GPT-6.2 same-actor derivation. Supplement to the unified proposed proof c3f1a7cf33df892239e114995a051e9ab035b3e9 and the special alphabet replacement f71840adaf62b8a30658e17a9a9e40e66fc9b6. The result below concerns the finite-padding probability interface in ZeHua Lu, arXiv:2611.30110v2, Sections 6.2, 6.3 and 8.2--8.4. It neither replaces their structural collision lemmas nor claims independent verification.

## Uniform finite probability comparison

For a physical E block of length m with one hole, append b common plus and b common minus positions, as in Lu's coupled construction. Let n=m+2b. The old set has k<=m-1+b positions, including the auxiliary positions in its chosen reading direction. The k old columns and the hole in the uniform invertible n-by-n matrix have exactly the distribution of k+1 independent uniform binary columns conditioned on full rank: every ordered independent tuple has the same number of invertible completions. Couple them with the first n rows of the independent infinite-column experiment. A union bound over nonzero binary combinations gives

P(old columns not full rank in the first n-9 rows) <= 2^(k+9-n) <= 2^(8-b),
P(selected k+1 columns not full rank in the first n rows) <= 2^(k+1-n) <= 2^(-b).

On the complement of these two bad events, the nine-row window is contained in the first n rows; all actual full old/upper pivots, and the coefficients used to read the two projective labels, agree with those of the infinite experiment. In particular the full upper basis on its pivot rows is already determined. This remains valid for clipped windows since the eventual old pivots are determined in the finite prefix. Let A be any one of the required atomic edge events (new f edge) or edge/label events (old star with specified label). Let A_infty and A_n denote the corresponding events in the infinite and finite experiments, before conditioning, and F the full-rank condition on the selected columns. Then

P(A_n | F) >= P(A_n intersect F) >= P(A_infty) - 257*2^(-b).

This comparison is uniform in the physical word, in its length m, and in the chosen plus/minus reading direction. It needs neither a numerical asymptotic assumption nor an assumption about the signs of different words.

All listed edge weights in the nine-row window have the lower bound w(s,d)>=31/2^50: the integer numerator factors in (6.2) are positive on every admissible edge, and the denominator is at most 32*16^9*2^9. Each old individual projective label has probability at least its last arm weight by Lu Section 6.3. Thus every required edge or label has a specified positive lower probability at least a_min=31/2^50. If epsilon=(257/31)*2^(50-b), the finite matrix probabilities are at least (1-epsilon) times the original lower probabilities. The F-block event already has the finite-rank lower bound p_F of (8.2) for b>=8, so it needs no analogous charge. The coupled matrices at the different heights still have uniform marginals by the source bijections.

## Propagation of the finite loss

Fix the same auxiliary b for all physical E/F block lengths. Conditional on the class sequence of each fixed word, multiply the finite-matrix atom bounds for its B-1 E blocks; the subsequent fresh guard, active-label, strict second-label and projective tests have the original pointwise conditional bounds. The joined component guard uses separate matrices and the strict one-hole code may use the original independent-column construction. The same common-pattern synchronization argument applies. Summation over class sequences and hole placements therefore loses at most a factor (1-epsilon) per E block, i.e.

xi_(j,b) >= (1-epsilon) xi_j

for all modified balanced layouts, including the marked-row layout J=3327. The strict j=37 construction needs no such loss. This is a lower bound on the effective rate after summing over layouts, not an assertion that an individual hole placement enjoys the larger combinatorial factor. The other uniform positive constants of the proof are handled by strict rate approximants in the original order of limits; they are not part of epsilon.

For a positive expression built from sums, positive powers and the filling operation B_j(A,D)=A^(1-1/j)(j*xi_j*D)^(1/j), an input loss of (1-epsilon)^a and (1-epsilon)^d gives a filling loss with exponent (1-1/j)*a+(d+1)/j <= max(a,d)+1. Sums take the larger exponent. All three alphabet rate expressions used in the unified proof have at most three nested filling operations on any path (ordinary one; marked three; special two). Consequently each alphabet loses at most exponent 3. Their leaf multiplicities sum to five, and the marked-row hole selection term adds at most one (pi_M/J<=1). The total downward change of L(s) is at most -16 log(1-epsilon)<=32 epsilon for epsilon<=1/2. The packet and quotient terms are unchanged, since their source row probabilities and dimensions do not depend on this auxiliary reading size. The auxiliary positions are only used for tests, not added to the ambient ternary cap dimension.

Take b=96. Exact epsilon=257/2181431069507584; the conservative log-rate loss bound is 257/68169720922112 (<3.771e-12). Subtracting this rational from the already reproduced sufficient margin in MINIMAL_RESULT.json gives a positive rational strictly larger than 14/10^7. Thus the finite auxiliary dimension can be fixed at 96 common plus and 96 common minus columns; no b->infinity limit is needed for the proposed endpoint. The remaining chain-length limit and all the previously stated structural dependencies are still required.

This removes a potential ambiguity about uniformity in the physical word and the order of limits; it does not raise the target. The verification is same actor and the source-parametric full construction still needs human review. No catalogue PR, new native admission, kernel certificate, Governor release or independent verification is claimed.
