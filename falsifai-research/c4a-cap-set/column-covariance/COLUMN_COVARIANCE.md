# Actual fixed-flag permutation covariance and indexed source-rate transport
2026-12-12 UTC. Zach Sparks / falsIF.ai, GPT-6.2 author-side research; credit ZeHua Lu (arXiv:2611.30110v1, Lemma 5.1 and Appendix C), Alexander LaVerdi, Jack Linge, Romera-Paredes et al., and earlier GPT/Claude work. Conditional source-law supplement, not a new endpoint, independent review, catalogue submission, native admission, Governor release or Lean/kernel certificate.

## The deterministic covariance proposition

Let b be a supported arity, V an invertible binary b-by-b matrix and pi any permutation of column labels. Reindex both the columns and the ternary input by the same permutation, so V'[:,j]=V[:,pi(j)] and w'[j]=w[pi(j)]. Write P for the corresponding permutation matrix, so V'=VP. The reverse flag is J(V^(-1))^T. Since P is orthogonal, J((VP)^(-1))^T=J(V^(-1))^T P. Thus the simultaneous relabeling commutes with the actual reverse operation too.

For any subset I of original column labels, the span of V' on pi^(-1)(I) equals that of V on I, and the same holds for the reverse flag. Every truncated row span therefore agrees, as do the pivot profile, matching anchor and target, canonical pivot-unit vectors, and all upper and lower reader row indices. Heights, orientations, and the two reader roles depend on counts and endpoint profiles, not labels. Canonical pivot-unit vectors are unique because restriction to the pivot rows is an isomorphism. Thus the actual selected edge condition and both reader values are unchanged under reindexing. This includes the oriented zero-rank special rule, whether or not that branch is used by a fixed orientation path.

An all-nonzero word uses the set of positive labels and its complement. The simultaneous reindexing transports each unordered mixed pair bijectively to a pair in the same leg. The two one-zero words through that pair are transported exactly, so literal selected-pair rejection and the resulting color (including rejection) agree. The optimized classifier has the same covariance directly: the dual coordinate forms of a basis are permuted with the basis labels, and complement residuals are permuted with their actual columns. They are evaluated in the unchanged canonical pivot chart. First/last nonzero positions, differences and matching tests are therefore unchanged; the resulting reader parity is unchanged. Rejection at unpriced boundary heights and for two or more zeros is also invariant. This proves the entire partial map, not just its acceptance indicator, is invariant under the simultaneous action on V and w. The argument requires the actual deterministic functions with the pinned reader/matching/orientation tables, not an independent random flag per query.

## Exact uniform index and mask sum transport

Use the previous constructive GL codec. Put Q_b=product_{j=0}^{b-1}(2^b-2^j), and let D_b:[0,Q_b) -> GL(b,2) be the unrank bijection. Define the exact index action T_pi(i)=rank(D_b(i)P). T_(pi^-1) is its inverse, by the rank/unrank inverse and P P^(-1)=I. For the actual indexed map chi, covariance yields chi_b(w',T_pi(i))=chi_b(w,i). Consequently any output-type count over the COMPLETE index range is equal for two words of the same numbers of 0,+1,-1. This does not assert that the indexed map is invariant under a word-only or flag-only permutation.

For r=0 or 1 and 0<=h<=b-r, let A_(b,r)(h) denote the exact number of flag indices yielding the desired output type on a canonical word with r zeros and h pluses (zero output for r=0, nonzero output for r=1). For any raw word w with precisely r zeros, its distinct incoming sign targets with h pluses number binom(b-r,h), independent of the original signs. Hence the literal NodeMassBridge flagCount and JointFlagAverage maskSum satisfy the exact identities

    maskSum(w, flagCount(chi,Q_b,r==0)) = sum_h binom(b-r,h) A_(b,r)(h).
    maskSum(w, 1) = 2^(b-r).
    signedSum(w, flagCount(...)) = 2^r sum_h binom(b-r,h) A_(b,r)(h).

The extra 2^r counts BOTH sign choices at every zero. No zero position, rejected flag or uncredited profile is removed from the sample denominator Q_b*2^b. For r=1 the equality is valid for every specified zero location, not merely on average over locations.

For clarity, if the source table's per-height probability lower weights t_h at a common positive integer scale D satisfy D*A_(b,r)(h) >= Q_b*t_h (uncredited events get weight zero), then

    D * maskSum(w,flagCount(...)) >= Q_b * sum_h binom(b-r,h)*t_h.

If the prior exact certificate has 10^12 * sum_h binom(b-r,h)*t_h >= floorRate * D * 2^(b-r), the previous two inequalities imply the exact IndexedSource contract:

    floorRate * Q_b * maskSum(w,1) <= 10^12 * maskSum(w,flagCount(...)).

Cancel positive D by ordinary integer arithmetic. This explicitly binds the height/binomial certificate to the universally quantified arbitrary raw word in SourceLawAdapter.lean, with the same actual partial map on both sides. The earlier finite occupancy, orientation and rate evidence supplies the per-height lower bounds; this supplement does not rerun it or assert that unproved source premises have been kernel-certified. The one-zero orientation-independent floor can be substituted in the same count inequality without changing the map.

## Executed regressions and reproduction

Executed the actual fixed-source-map.cjs core on connector-returned matching.tsv, reader_rows.tsv and ORIENTATION_PATHS.json with verified connector-reported Git blob IDs. For each of the five actual arities 144,182,183,252,641, use two short-rank and four central orientation-mode cases (30 actual flags); test the same deterministic arbitrary column permutation on the flag and word, 210 output checks including 180 one-zero tests, 1,090,764 mixed pair count comparisons, all four modes for every arity. Both accepted and rejected all-nonzero cases occurred. All 30 flag-only permutation controls differed in color or selected/failed pair counts. These are sensitivity controls, not claims that every wrong action must differ. The rank-zero branch was not exercised: the actual fixed paths orient the two extreme heights away from rank zero; both extreme heights were still evaluated in every case.

Executed exact index action regression on the pinned actual gl-index.cjs: 60,822 index transports under adjacent transpositions for GL(2), GL(3), GL(4) (6+2*168+3*20160), checking all indices, inverse, range, uniqueness and onto for each generator. At each actual arity checked the two endpoint indices under reversal and cyclic shift, 20 additional exact rank/unrank transports. This is deterministic algebraic regression, not exhaustive GL at the five actual arities and not a probability estimate. The full general result is the permutation-bijection argument above.

Run Node >=20. Obtain actual source map and orientation from public pin 38925cff71b511f6d6e9205df4f210da30fd31fe, path falsifai-research/c4a-cap-set/; obtain the matching/reader files from pinned mirror aa3817ccab34ad0864cd515dedffa8d03cd5c868, path verify/appendix_c_data/. Obtain gl-index.cjs from private research pin e6f80a5861564e54e7fcd7bb19f5e4ba707442cc or the public authored codec included with this supplement. The runner checks all five Git blob SHA1 pins; no third-party data copied. Execute:
    node run-covariance.cjs fixed-source-map.cjs matching.tsv reader_rows.tsv ORIENTATION_PATHS.json gl-index.cjs
Core functions actually ran in isolated JS. The standalone Node filesystem wrapper is staged, not executed. The mirror is not authenticated as the original arXiv ancillary archive. No new native execution or independent source-law admission.

## Exact remaining obligations
The preferred frozen strict candidate is 2.2296496060029718; shorter four-round candidate 2.229649606000. Both remain provisional. Current catalogue 12 Dec 2026: Linge >2.2296496059*. The proof supplies the actual deterministic relabeling and finite mask-count binding, not a new numerical bound. The full source-to-physical theorem, independent human contributor review, source-matched compilation, independent admission and six hphys instantiations remain outstanding. Do not interpret prior scoped D/E/G/H or I diagnostic jobs as full certification. No repeated price or spectral arithmetic, no duplicate jobs or change to other workers' reservations.
