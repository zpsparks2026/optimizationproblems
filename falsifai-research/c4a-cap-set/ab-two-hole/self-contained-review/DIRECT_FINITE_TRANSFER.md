# Direct finite-dimension transfer (two-hole construction)

Zach Sparks / falsIF.ai; GPT-6.2 proof supplement, 2026-12-14. Public research evidence for the same frozen candidates, not a catalogue submission, independently human-verified proof, native receipt or Governor release. Companion to REVIEW.md at ff8bffd07ca0f8b5a731f3cb2a5ca042d814fb99. No new capacity digits.

## 1. Exact source interface, without physical puncturing

Use Lu, arXiv:2611.30110v1 (https://arxiv.org/html/2611.30110v1), Section 5.1 and Proposition 5.2, with the five simultaneous Table 2 rates and the four Appendix A.2 inequalities. The Table 2 entries, the four arities/exponents and the seed in the frozen checker were read directly against the paper. This is ordinary citation-dependent mathematics; it does not independently prove Lemma 5.1 or Appendix C.

Let P_n be the admissible n-macro paths in REVIEW.md, with 28 rows per macro, complementary inlet/outlet bits at the two removed sites, and external ports fixed to zero. Denote by W_n the projected binary layouts obtained by erasing those bits **before** replacing any bit by a vector. Sections 1–2 of REVIEW.md prove that W_n is synchronizing, with repetition allowed, and the projection P_n -> W_n is injective. Each word has 138 seven-dimensional sites and 28 scalar sites per macro, hence 994n physical coordinates.

Define a record by (w, I, ell, sigma): w in W_n, I the subset of its ordinary seven-dimensional sites chosen isolated, ell a fixed label among the 64 isolated points of Lu's ordinary alphabet for each site in I, and sigma the chosen physical scalar at every scalar site. The other ordinary sites are active, and every marked site is open. Let A be the marked-site count and B the active ordinary-site count. Retain only records with 9B <= 718A and 6A <= 137B. The two inequalities describe precisely the nonnegative cone of Proposition 5.2, including its origin. For each such record choose a cap on its open sites with cardinality >= c X^A Y^B, where c>0 is independent of A,B and position order. Extend it by the fixed labels and scalars. This is exactly the full-record filling proposition: no nesting hypothesis or physical-coordinate deletion is required by its statement.

For a zero-sum triple from the union, the physical coordinates split into disjoint slots. In every seven-dimensional slot, two marked and one ordinary cannot sum to zero by the source identity (-M-M) intersect U = empty; the same exclusion holds on scalar slots with marked=0 and ordinary=+/-1. Therefore the three layouts are identical by the synchronizing property. The three full path identities are identical by projection injectivity. If any of the three values in an ordinary slot is isolated, all three equal that value (otherwise a proper line contains the isolated point). Hence all isolated/active choices and all labels agree. Same-color scalar triples also agree. The three vectors thus lie in the very same record cap, and coincide by its cap property. This proves that the union is a cap. Repeated triples are permitted throughout, so distinct record caps are disjoint as well: if a vector belonged to two, repeat it in the triple. This is a direct application of the source geometry, rather than an additional assumption of a global new physical law.

The sum of the sizes is at least c times the total in-cone weight of the records, with scalar factors 1 or 2 and ordinary factor 64+Y. Each of the 138 seven-dimensional sites contributes f^-7 and each of the 28 scalar sites f^-1 under normalization f=5573/2500; the factor per macro is f^-994. The union therefore has size >= c f^(994n) times the normalized in-cone weight. Source theorem dependence is explicit; no unlicensed point tables or competitor code are copied.

## 2. Direct finite extraction with rational vectors

Use the exact integer matrices in self-contained-review/results.json (SHA-256 999f03e6523e99d35ca40830e2a2653599897467a90f60a919773ae943048089), divided by Q=(2^48)^28; call them L,U,T in order main_lower, tail1_upper, tail2_upper. The derivation in REVIEW.md §4 gives a normalized in-cone mass >= (L^n)_00-(U^n)_00-(T^n)_00 for each n>=1. Positivity of the matrices, row-wise outward rounding, and the tilts' direction establish this termwise bound; the isolated factor is not tilted.

For either frozen target tau, let H=(tau/f)^994, delta=1/100000, h=(1+delta)H, e=(1,0)^t, v=(1,7477/5000)^t, w=(1,1)^t, u=(1,3/2)^t. A direct rational certificate checks all coordinates of the following four strict vector inequalities for both rounds:

    L v > h v,    L e > (h/2)v,
    U w < H w,    T u < H u.

All vectors are positive except e's second coordinate. Because the matrices are nonnegative, iteration gives L^n e >= (h^n/2)v for every integer n>=1; e<=w and e<=u give U^n e <= H^n w and T^n e <= H^n u. Thus the normalized in-cone mass is at least H^n [(1+delta)^n/2 - 2]. Combining Section 1 gives an actual cap C_n in F_3^(994n) with

    |C_n| >= c tau^(994n) [(1+delta)^n/2 - 2].

Bernoulli's inequality gives the bracket >= (n/100000-3)/2. For any positive filling constant c, select any integer n>100000(3+2/c). This yields |C_n|>tau^(994n). Taking Cartesian powers of this one finite cap gives Lambda>tau. This is a finite-dimensional existence proof, not an enumerated finite witness or a numeric dimension bound independent of c. No Perron eigenvalue approximation, spectral limit, or uniform finite witness assumption is needed. The second round uses a strictly smaller seed than the first-round target, so its use of Proposition 5.2 is logically sequential.

The check uses the same simple rational vectors in both rounds and verifies 16 positive coordinate margins plus 10 perturbation controls. It does not rerun the price or path counting calculation, whose pinned input remains necessary. The ordinary mathematical bridge is complete relative to Lu's stated source results and the pinned exact local/DP certificate. It is not a new independent proof of those cited results, a full native proof, or a claim of human-contributor review. The separate alternate 2.2296864 construction is not certified by this supplement.

## 3. Reproduction and publication scope

Run `python3 finite_transfer_check.py > finite_transfer_replay.json` in this directory and compare to finite_transfer_results.json. The new exact checker rejects an overstated growth slack, initial coefficient, and unsuitable vectors. The results.json input is already in the pinned parent directory; its digest is checked. The underlying walk checker remains `python3 check.py`. No source data beyond the already public author-produced matrices is redistributed.

As of 2026-12-14 the upstream catalogue lists 2.22967738323* as its strongest provisional lower bound and 2.229671139787 without asterisk. The first and second frozen targets both exceed that comparator. The AI use policy requires actual human contributor verification; GPT cannot attest on the contributor's behalf. Do not open a submission claiming that verification occurred. Formal certification and native admission remain outstanding separately. The finite-dimensional construction above proves existence but does not enumerate the cap points or provide a numeric filling constant.
