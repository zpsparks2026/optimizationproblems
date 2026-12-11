# Four-point triple-anchor polynomial localizers
Zach Sparks — falsIF.ai. 2026-12-11. New exact separation of two historical restricted pseudo-marginals, not an unrestricted kissing-number record. The inherited N43 variance cap and new trace-variance compression proof are in COMPRESSION_DETERMINANT_ADDENDUM.md. The underlying method uses standard Cauchy–Binet, principal minors, and nonnegative polynomial localization; no priority claim.

For a hypothetical 43-point code satisfying the inherited cap, every three-anchor A has
  (1339/100) det G_A <= sum_{x outside A} det G_{A union {x}} <= (2101/100) det G_A.
This includes singular A, where all terms vanish. It follows from the compression trace of the two-dimensional orthogonal complement. Thus for every nonnegative symmetric function f of the three anchor inner products a,b,c,
  E_{Q uniform 4-subset} sum_{A subset Q, |A|=3} f(A) [40 det G_Q - (1339/100) det G_A] >=0,
and the corresponding upper inequality with [ (2101/100) det G_A -40 det G_Q ]. This normalization follows by summing over all 4-subsets: each triple occurs 40 times. The E notation here is the actual finite-code marginal; on pseudo-marginals these are necessary linear tests. No discretization assumption is used in their validity.

Let s=a+b+c, t=ab+ac+bc, u=abc and h=(1-2a)(1-2b)(1-2c). Kissing requires a,b,c<=1/2, so h>=0 on the full continuous Gram domain. Four explicit localizers f=h*p^2:

| Historical frozen input | Side | p | Degree of f | Exact expectation gap |
|---|---|---|---:|---|
| L48 | lower | -4-53s+403t-124s^2+1000u | 9 | -64177534819024627276881/1677721600000000000000 |
| L48 | upper | 9+10s | 5 | -378782295752009583989/26214400000000000000 |
| L49 | lower | 3+50s+3t+100s^2+49s^3 | 9 | -7534823781220598389317127/429496729600000000000000 |
| L49 | upper | 34+100s+67s^2 | 7 | -166805377122866194134311/6710886400000000000000 |

Here total degree includes h, but not the Gram determinant in the bracket (degree at most four). The negative expectations were independently replayed by direct integer evaluation of the displayed p, determinant3 formula and permutation expansion of determinant4, not by the discovery moment matrix. Original exact rational weights are supplied as frozen_inputs/L48_WITNESS.json and frozen_inputs/L49_WITNESS.json; both are historical internally generated research pseudo-marginals, not physical spherical codes or newly created witnesses. Their earlier sources were private research commits 1175b1312c99c94f7c60f8cb777c0f71dc18e651 and 91ed4936a5914d9441115374bc6e628bdb3cdd30, Git blobs 29157efce8a3e6a09c9b1ed1e669bbe784e1ab59 and a2aea7ede9825f2e1c5ccc1edd50b311f3550279. Both were already rejected by previous stronger directional localizers; these are distinct necessary constraints, not the first rejection of either witness.

Discovery: the rational bin-indicator audit rejected 55 of the L48 anchor/extension bins and 88 of L49, including 52 and 88 triple bins. These exact grid bins motivate continuous polynomial weights but are not assumed to describe the continuum. Pure polynomial-square searches found upper weights of total degree 6 and 10, lower 10 and 12, for L48 and L49 respectively. Adding nonnegative domain factors reduced these to 5 and 7 (upper), 9 and 9 (lower); minimum within the tested factor/basis family only, not a global degree-optimality claim. Exact Schur congruence determined whether each signed moment matrix has a negative direction, followed by exact verification of compact integer coefficients. Discovery search used deterministic rounding of some directions; every claimed negative expectation is exact. A second direct verifier checked the four frozen polynomial formulas independently, and 200 D5 anchored identities (using integer roots scaled by sqrt(2)). D5 is a 40-point positive algebraic control, not an N43 witness.

Run node direct_factored_replay.js frozen_inputs/L48_WITNESS.json frozen_inputs/L49_WITNESS.json. The neighboring frozen_marginal_replay.js, triple_selector_replay.js, and factored_selector_replay.js reproduce discovery, including failed lower-degree attempts. The scope is finite historical witness falsification by continuous-valid inequalities; no full four-point relaxation infeasibility, universal kissing-number improvement, independent external verification, kernel or Governor release is claimed. Actual native falsIF.ai execution remains pending authorized independent admission and the measured host. Do not count this note as a world record or as catalogue acceptance.
