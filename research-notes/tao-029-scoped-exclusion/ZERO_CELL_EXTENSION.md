# Extension: nonempty zero-cell packing by rank-three projective positivity
Zach Sparks — falsIF.ai, December 11, 2026. GPT-6.2 assisted derivation and local exact replay. Continuation of CUMULATIVE_CAPACITY_ADDENDUM.md; not an independent world record or a new catalogue number. Inherits weighted harmonic, ternary-cell and cumulative energy proofs, including earlier GPT and Claude contributions.

## Theorem
Under the same signed 18-representative/five-residual unit-vector hypotheses in R^5, no such configuration exists for any residual Gram matrix in the unit-diagonal box |G_ij-G*_ij|<=10^-7, where G*=(99/100)Q Q^T+(1/100)I, and Q is the five-by-two rational matrix with rows q_i defined in CUMULATIVE_CAPACITY_ADDENDUM.md. This is a third distinct full-dimensional residual box (earlier ridge parameters 15/1000 and 12/1000). No change to frozen L27 radius 43/1000. The new argument does not need the zero ternary cell to be empty.

## Zero-cell capacity lemma
If the second largest eigenvalue of G is >=2, choose the top two-dimensional left singular subspace of R, with orthogonal projection P; the other eigenspace has dimension three. For any unit x with v=R^T x in the zero box (all |v_j|<=a) and c=sum_j g(v_j)<=delta, the energy estimate gives ||v||²<=delta/(1/4-a²). Consequently ||Px||²<=delta/[2(1/4-a²)]. Suppose the latter is <=1/50. Write x'= (I-P)x/||(I-P)x||, a unit vector in R^3 (denominator nonzero). Distinct representatives x,y satisfy
 |x' dot y'| <= (1/2+1/50)/(1-1/50)=26/49.
This follows from |x dot y|<=1/2, Cauchy for Px,Py, and complement norms >=sqrt(49/50).

For completeness, the elementary degree-four projective bound in R^3 is universal: let k2(t)=t²-1/3 and k4(t)=t⁴-(6/7)t²+3/35. These are PSD kernels on the unit sphere. To see the latter directly, use the symmetric traceless rank-four tensor H(u)=u^tensor4-(1/7)sym6(delta uu)+(1/35)sym3(delta delta), in dimension three. Contracting two indices gives uu-(7uu+delta)/7+5delta/35=0; thus correction terms are orthogonal to H(u), and contraction against v^tensor4 gives k4(u dot v). For k2 use uu^T-I/3. For m=(26/49)^2<3/10,
 t^4-m t² = k4(t)+(6/7-m)k2(t)+1/5-m/3.
All kernel coefficients are nonnegative, the constant is positive, and t⁴-m t²<=0 at off-diagonal |t|<=sqrt(m). For n such vectors, summing all ordered pairs gives n²(1/5-m/3)<=n(1-m). If n>=7 this contradicts 7(1/5-m/3)>1-m, since m<3/10. Hence at most six zero-cell representatives can occur. This proof uses no unproved polynomial-positivity premise.

## Exact implementation
At the center, Q^T Q-(21/10)I is PD by its leading diagonal and determinant (both checked exactly). Thus the second largest eigenvalue of G* exceeds 1/100+(99/100)*(21/10); the full box has operator perturbation at most 4epsilon, so the second largest eigenvalue of G exceeds 2 by the min-max principle. Every chosen threshold has delta/[2(1/4-a²)]<1/50. At the first two thresholds the older inverse-Gram argument still proves the zero box empty; at all later thresholds use capacity six. Exact rational endpoints a,l are found on the grid 10^-6, checking strict g(a)>delta and g(l)>delta. The nonzero cells are handled by the same exact KKT sign certificates and matrix perturbation bounds as the cumulative proof. The two retained patterns use rank-three projections. In addition to caps three and four, a cap five is valid when 1-D>1-L: six or more nonzero planar directions force a gap <=pi/3, whose cosine is >=1/2, and squared distance of the two complementary vectors is <=1-L by the corner maximum of p²+q²-pq. A zero complement also cannot form a pair by the same inequality. Thus at most five in that case.

Threshold delta | zero-cell cap | total cap
1/1000 | 0 | 3
2/1000 | 0 | 6
3/1000 | 6 | 13
4/1000 | 6 | 14
5/1000 | 6 | 14
6/1000 | 6 | 16

All 726 nonzero KKT cases (six times 121), including exact primal/gradient signs, and anchored vertex inequalities pass. An initial estimate of total cap 12 at delta=3/1000 was rejected by exact replay; the proof uses 13. This matters: the correct cumulative lower bound is
 sum_i c_i >=(15+12+5+4+4+2)/1000=21/500.
Therefore E>= (10/3)*(21/500)=7/50. Exact quartic evaluation and perturbation give E<7/50-4/1000 throughout the box, contradiction. Local actual gap >0.00432409 approximately, not used as exact evidence. Unit diagonal, PD and all residual kissing upper caps hold throughout the full-dimensional box. The center is a realizable residual Gram matrix, not a full kissing configuration.

## Replay and comparison
Run python3 energy_capacity_zero.py (standard Fraction and finite KKT enumeration with float hints, all acceptances exact). The same program checks the trace-coupled family's gap <-3 at the center for every positive parameter and all 3840 signed permutations, using a rational enclosure of sqrt(5) and AM-GM. The distinct center is outside the preceding published 15/1000 and 12/1000 ridge boxes, but not proven outside every other unpublished predicate. Each individual tested threshold is insufficient; the cumulative method and nonempty zero-cell bound give the contradiction together. Local execution only; no external referee, native claim-specific observation, full kernel proof or Governor release. The historical catalogue remains 40–44; Tomar reports exact rational <=43 (preprint first posted 27 October 2026; no full independent replay here). No unrestricted <=42 or catalogue PR. No third-party source data redistributed. The full original L27 theorem and this extension still require native validation. This extension is part of the same public scoped research note, not a separate grant record.
