# Weighted single-class sign split: an exact scaling criterion for monochromatic K4

**Method-only research note — 12 December 2026.** Zach Sparks, falsIF.ai; GPT-6.2 assisted derivation. No numerical record is claimed or submitted here. This is an ordinary algebraic argument, not a Lean certificate, independent referee report, native falsIF.ai receipt, or Governor release. Related balanced sign-refinement constructions are documented in the [optimization problems catalogue, 89a](https://teorth.github.io/optimizationproblems/constants/89a.html); no priority or novelty for the generic identity is asserted. This note does not include any third-party certificate, data, code, source-specific amplitudes, or numerical candidate. The separate numerical investigation is not released here pending intended-use rights determination and actual human contributor review.

## Proposition

Let a finite step graphon have positive integer weights w_i, sum W, and symmetric red probability numerators R_ij in [0,D] with D>0; the blue numerators are D-R_ij. Indices may repeat in the ordered K4 density sum. Select a root class r and real amplitudes a_j for j != r with |a_j| <= min(R_rj,D-R_rj). Split r into two equal-weight classes, leaving all root-root and nonroot probabilities unchanged. Replace root-to-j numerators by R_rj +/- t a_j. Here |t|<=1, so all entries remain valid; if D, all R_ij, all a_j, and t are rational, the refined graphon is rational.

Write R^c for the numerator of either color c, and set s_j^c = R^c_rj. Define

- Q1 = 12 w_r sum_{j,k,l != r} w_j w_k w_l a_j a_k sum_c s_l^c R^c_jk R^c_jl R^c_kl.
- Q2 = 12 w_r^2 sum_{j,k != r} w_j w_k a_j a_k sum_c R^c_rr R^c_jk s_j^c s_k^c.
- P = 6 w_r^2 sum_{j,k != r} w_j w_k a_j^2 a_k^2 sum_c R^c_rr R^c_jk.

All sums over labels are ordered and permit repeats. In particular P >= 0. Let H=W^4 D^6 and let F(t) be the density of monochromatic K4 in the split graphon. Then

    H(F(t)-F(0)) = t^2(Q1+Q2)+t^4 P.

Consequently, if an exact evaluation gives d=H(F(1)-F(0))<0, then

    H(F(t)-F(0)) = t^2 d - t^2(1-t^2)P <= t^2 d < 0

for 0<|t|<=1. In particular this is a sufficient scale-stability criterion, not a claim that the sufficient threshold is necessary or optimal.

## Proof

Condition on the number of occurrences of r in four independently sampled class labels. Each occurrence receives its own independent fair sign; signs are not shared merely because labels repeat.

With one root occurrence, expand the product of the three perturbed incident numerators. The expectation retains the constant product and the three pair products times the remaining unperturbed numerator. In the blue color the signs of all amplitudes reverse, so pair products remain unchanged. Multiplying by the three unchanged nonroot edge numerators and summing over ordered triples gives Q1: four possible root positions times three equivalent pair choices.

With two root occurrences and other labels j,k, the average incident product for one root in a fixed color is s_j^c s_k^c + t^2 a_j a_k. Independence of the two signs makes the average of all four incident factors its square. Subtracting the original product gives 2 t^2 s_j^c s_k^c a_j a_k + t^4 a_j^2 a_k^2. Multiply by the unchanged root-root and j-k numerators and the weights; six choices of root positions give Q2 and P. With three roots each root sign appears on at most one perturbed incident edge, so averaging leaves the original product. Zero or four roots give no change. These cases exhaust all four-tuples, including repeated nonroot labels. The denominator H follows from four class weights and six edge probabilities. The displayed identity follows, and the inequality follows from P>=0.

To transfer to the Ramsey multiplicity constant, sample N>=4 independent class labels, then color every unordered vertex pair independently conditional on its labels with the prescribed red probability. Each four-vertex set has expected monochromatic indicator F(t). Therefore at least one finite coloring has monochromatic proportion at most F(t). Taking the limit of the minimum proportions yields C(K4)<=F(t). This argument requires no approximation of rational weights.

## Conditional exact comparison

For a base density B/H and an independently reviewable exact correction d<0, a target outward rational L/S is guaranteed by the above inequality whenever B S - L H <= (-d) S t^2. If B,H,d,L,S are integers and t=p/q with integer p,q and q>0, this is an integer comparison:

    q^2 (B S - L H) <= p^2 (-d) S.

This criterion can be checked without recomputing the quartic term, provided the original exact correction and base density are established for the same witness. It does not turn an unverified premise, a rounded bound for another graphon, or an arbitrary numerical estimate into a record. It provides only the stated conditional implication.

No catalogue change is proposed by this note.
