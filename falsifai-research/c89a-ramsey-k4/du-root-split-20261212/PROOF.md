# A weighted one-class split improving the Du K4 Ramsey multiplicity graphon

**Zach Sparks — falsIF.ai, 12 December 2026.** Generated and computationally evaluated with GPT-6.2, author-side. Human contributor review, independent external replay of this new refinement, and native falsIF.ai/Lean certification are pending; no Governor release is asserted. This is an openly reviewable computational upper-bound proof, not a claim of catalogue acceptance.

## The exact result

We refine the existing G. Du [weighted step graphon](https://github.com/math-optimization-problems/c89a-ramsey-multiplicity-constant/tree/7a90379e6ccdb4b74fc9b5367e3d151960dbc837), which was accepted into the optimization-problems catalogue in [PR #697](https://github.com/teorth/optimizationproblems/pull/697) on 12 December 2026. A. Canli independently reproduced Du's finite graphon count with [two exact algorithms](https://github.com/arhancanli/quantavane-replays/tree/main/c89p697). We use that exact base equality as a published input theorem, not a fresh recount or a claim of original discovery of the base.

The new graphon has **7681 weighted classes** (one of Du's 7680 classes is split into two equally weighted halves). Its exact monochromatic K4 density is

$$
\frac{1347908690412303414888342890787848777766740703803743485789007885543497763847}{44723324857499088630017415751205910180002103085636290898536363352672413155328} = 0.0301388301229193977645767909010460\ldots < 0.0301388301229194.
$$

Du's exact density is 0.0301388301229195017766569069584632... with the same reduced denominator. The improvement is exactly

$$
\frac{4651766048134657379991079442170671477039749080965381158338560}{44723324857499088630017415751205910180002103085636290898536363352672413155328}>0.
$$

This is approximately 1.04012080116e-16, a small but strict mathematical improvement over the accepted 0.0301388301229196* bound. The endpoint 0.0301388301229194 is an outward rounded upper bound (not the exact rational).

## Construction and complete density transfer

Let the original red entries be P_{ij}/d, where d=2^24, and let positive integer weights w_i sum to W=503316504. Indices are zero-based, i=0,...,7679. Define H=W^4 d^6. The original integral numerator B is obtained from Du's independently replayed exact density by multiplying by H. In this case B=43133078093193858132940512814247320603077851983207056817218843229588995277024, H=1431146395439970836160557304038589125760067298740361308753163627285517220970496.

Split class r=800 into r+ and r-, with weights w_r/2 each. For j other than r, set the red numerator from r+ to j to P_{rj}+a_j, and from r- to j to P_{rj}-a_j, symmetrically. Set a_r=0; unlisted a_j=0. Every other edge remains as in the base, including all edges between the two half-classes (the original diagonal value). The 94 nonzero integer a_j are newly computed and specified in DU_FROZEN_WITNESS.json. Capacity |a_j| <= min(P_{rj},d-P_{rj}) is checked exactly for every entry. This ensures symmetry, positive class weights, unchanged total mass and probabilities in [0,1]. The weights can be made integral by doubling all original weights while replacing w_r by two copies of w_r. No original matrix or certificate bytes are included here.

For independent sampled trial vertices in a K4, condition on their original class labels. Each occurrence of the split class receives its own independent uniform sign, even when the original class labels repeat. Expand the product of the six red factors and the product of the six blue factors. The perturbation on each changed edge is its source sign times a_j, with the opposite sign for blue. Any term containing an odd number of perturbations incident at one split trial vertex has expectation zero. A surviving nonempty mask either contains precisely two perturbed edges incident at one split vertex (the vertex has degree at most three), or precisely four perturbed edges between two split trial vertices and two nonsplit vertices. There are 4*3=12 choices in the first case, and 6 choices of two split trial positions in the second. No higher or odd term survives. The fourth, unperturbed trial vertex in the quadratic case may also have original label r. Hence this proof includes repeated labels rather than assuming distinct graphon classes.

With all sums ordered, put

$$
Q(j,k)=\sum_l w_l\left[P_{jk}P_{rl}P_{jl}P_{kl}+(d-P_{jk})(d-P_{rl})(d-P_{jl})(d-P_{kl})\right].
$$

Then the exact quadratic and quartic corrections are

$$
L=12w_r\sum_{j,k}w_jw_k a_ja_kQ(j,k),
$$

$$
M=6w_r^2\sum_{j,k}w_jw_k a_j^2a_k^2\left[P_{rr}P_{jk}+(d-P_{rr})(d-P_{jk})\right].
$$

The full refined graphon numerator is B+L+M, with unchanged H. Direct exact computations give:

- L = -148995127968210906887064121142003113201754814045505124743249920
- M = 138614427901870727349578992541625936482843454612927676416000
- L+M = -148856513540309036159714542149461487265271970590892197066833920
- B+L+M = 43133078093193709276426972505211160888535702521719791545248252337391928443104

The negative L+M proves a strict improvement. The two verifiers recompute the correction from the actual pinned source and newly generated amplitude vector without trusting these numbers.

Finally, for any finite n>=4, sample n independent graphon points and independently color each pair red with its graphon probability. The expectation of the monochromatic K4 fraction is exactly the graphon integral, since each 4-element subset has the same expectation. At least one deterministic coloring has fraction no greater than the expectation. Taking the limit in the definition of C_89 proves C_89 <= c4 of the refined graphon. This proves the claimed upper bound; it is not a lower bound or an assertion of the exact Ramsey multiplicity constant.

## Reproduction and assurance

Obtain Du's original certificate from its [pinned source repository](https://github.com/math-optimization-problems/c89a-ramsey-multiplicity-constant/blob/7a90379e6ccdb4b74fc9b5367e3d151960dbc837/upper-bound-exact/certificate/cert_c89a_k4_ub.json.gz), subject to its [CC BY-NC-SA 4.0 license](https://github.com/math-optimization-problems/c89a-ramsey-multiplicity-constant/blob/7a90379e6ccdb4b74fc9b5367e3d151960dbc837/LICENSE). Expected size 4929767 bytes and SHA256 e4d5bdc7354c459ba86031847f290802dabd7769ef77b91ee63004b6ac0e8222. Both Node.js wrappers verify the exact source byte hash before parsing.

- `node verify_grouped_split.cjs cert_c89a_k4_ub.json.gz DU_FROZEN_WITNESS.json`
- `node verify_weighted_split.cjs cert_c89a_k4_ub.json.gz DU_FROZEN_WITNESS.json`

The first exact evaluator uses coarse-block constant elimination and base-2^24 integer limbs (all weighted limb sums bounded by W*d < 2^53). The second independently implemented evaluator uses direct BigInt arithmetic and scans all 7680 labels for each of 4465 unordered support pairs, including diagonals (34291200 literal weighted terms). Both read and validate all 3993600 explicitly represented fractional-block entries, reciprocal coarse neighbors and symmetry, capacity and source identity. Both obtained identical L, M and full endpoint. Exact arithmetic, not a floating-point estimate, establishes the bound. The weighted literal verifier also ran 40 small exact graphon sign-enumeration controls (163840 assignments), and rejected duplicate amplitudes, an invalid capacity, a wrong source hash pin, an altered amplitude and a false endpoint. `DU_GROUPED_REPLAY.json` and `DU_LITERAL_REPLAY.json` contain the actual results. The frozen-vector cores ran on the original compressed bytes after an independently implemented exact SHA256 and gzip CRC check; the Node filesystem CLI wrappers themselves have not been executed against the source in this author-side session. The optional search code `du_weighted_split.cjs` is not needed for verification; it generated directions numerically and evaluated the selected integer vectors exactly. Du's base density has already been independently recounted by A. Canli; the present verifiers do not redo it. The new correction has not been reviewed by an outside party or admitted and validated through the native falsIF.ai kernel/Governor.

## Attribution and rights

Du's base construction and Canli's independent exact base replays are essential prior contributions and credited above. This package contains independently authored mathematics, search and verifier code, new split amplitudes, and arithmetic results only. It does **not** redistribute the original certificate, upstream code, or upstream data files. Obtain the original source through its pinned public link and respect its CC BY-NC-SA 4.0 conditions. This public research-review package follows the same noncommercial/share-alike conditions for any material that qualifies as an adaptation of Du's source; no commercial-use permission for the source is claimed. Human contributor verification and any separate permission required for commercial reuse remain distinct from public noncommercial research review.
