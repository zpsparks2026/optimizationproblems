# Explicit common-flag chart and dual-basis counting bijection

2026-12-12 UTC — Zach Sparks / falsIF.ai, GPT-6.2 assistance. Ordinary mathematical proof supplement for Lu arXiv:2611.30110v1, Appendix C.4–C.5, and the actual fixed-map implementation at 56d40b4fa39e9d3120089dea4f6fce4fccc4b6f8. Not an independent human review, catalogue submission, native receipt, Governor release or new capacity endpoint. Credit Lu, Jack Linge, Alexander LaVerdi, Romera-Paredes et al., and earlier GPT/Claude work. No external table bytes are included.

## 1. Explicit bijection for a single uniform flag

Fix a raw all-nonzero word's positive coordinate set X of size k in b coordinates, and its complement Y of size e=b-k. Use increasing orders on X,Y. For V in GL(b,2), let P be the row rank-jump set of its X columns, and F its complement, in increasing order. Reorder the rows as P,F and the columns as X,Y. All matrices and operations in this proof are over F2.

The unique canonical chart of the positive span is the column matrix (I_k; C), with C of size e by k. If f_i<p_j, then C_ij=0, since row f_i lies in the span of the earlier pivot rows. Conversely every assignment to the remaining entries defines a span with precisely pivot set P: each nonpivot row is a linear combination of earlier pivot rows and each pivot row is a new unit vector. There are ke-delta(P) free bits, where delta(P)=sum_j(p_j-j) using one-based indices.

The reordered actual flag has the unique factorization

    V = [ A, L ; C A, C L+B ]
      = [ I, 0 ; C,I ] [ A,L ; 0,B ],

where A is in GL(k,2), B is in GL(e,2), and L is an arbitrary k by e binary matrix. In fact A,L are the actual top blocks of V, C is its bottom-left block multiplied by A inverse, and B is its bottom-right block minus C L (minus equals plus). A is invertible by pivot restriction; B is invertible by block factorization. Conversely every such tuple gives an invertible V and exactly the specified pivot profile and chart. This also holds for k=0 or e=0, using the empty identity and GL(0,2) of size one.

Thus for each fixed X,P,C there are exactly |GL(k,2)| |GL(e,2)| 2^(ke) flags, and each pair A,B occurs with precisely 2^(ke) choices of L. Conditional on P the chart bits are jointly independent fair bits, and conditional on the entire chart A,B are independent uniform invertible matrices. This is a finite counting bijection, not an assumption of independence of the two flags or of reader keys.

The number of flags at a given profile is exactly 2^(ke-delta) |GL(k,2)| |GL(e,2)| 2^(ke). Summing over P gives the normalized mass 2^(-delta)/G(k,e). In particular the same exact finite denominator counts all orientations without resampling.

## 2. Literal equality of the two physical basis objects under reversal

Write J_t for row reversal in dimension t, with J_0 the empty identity. The inverse transpose of the displayed block matrix, before ambient reversal, is

    [ A^-T + C^T B^-T L^T A^-T , C^T B^-T ;
      B^-T L^T A^-T             , B^-T     ].

For the reversed dual flag J_b V^-T, the positive set is Y and its pivot rows are reversed F; the nonpivots are reversed P. Its chart is C' = J_k C^T J_e. Its top-left actual basis block is A' = J_e B^-T. Its complementary quotient basis after pivot reduction is B' = J_k A^-T: the L-dependent term cancels against C' times the upper right block. These are literal identities for every flag, not equality only in distribution.

The forward deletion coordinate forms are columns of A^-T. Deletion depths read these rows in reverse pivot order, so put D=J_k A^-T. Forward addition uses columns of B in increasing nonpivot order. Reverse deletion in decreasing reversed-pivot order uses J_e (A')^-T = B; reverse addition in increasing reversed-nonpivot order uses B'=D. Hence all four source leg types reduce to just TWO independent basis objects, D and B, given C. In orientation order (0,0),(1,1),(0,1),(1,0), their ordered assignments are respectively (D,B),(B,D),(D,B),(B,D). In particular forward deletion and reverse addition are exactly the same depth-ordered array, and so are forward addition and reverse deletion. Treating all four as independently sampled would be incorrect. Each actual source orientation pair uses one copy of each independent object. The exact local free-entry index map in a padded window is (p,f) -> (33-f,33-p), consistent with C' above. A chart syndrome therefore does not bias D or B.

## 3. Consequence for the actual acceptance count

For fixed X, the actual fixed-map implementation selects the same one-zero edges and rejects any all-nonzero word with an actual mixed pair of equal selected colors. For a central profile, the reader-difference identities and request localization established in RECOVERY_AND_JOINT_LAW.md and PADDED_REQUEST_COMPLETENESS.md apply to all actual column pairs. Every failed deletion request is a forbidden depth pair in D (or B in the reverse flag); every failed addition request is such a pair in B (or D in the reverse flag). If all failed requests are avoided, the literal filter accepts. This remains only a sufficient event; do not equate the lower count with the exact filter's acceptance.

Given P, the mismatch syndrome sigma is an affine function of the free chart bits; each consistent syndrome of rank r has exactly 2^(ke-delta-r) charts. For each such chart, the number of flags avoiding the required forbidden depth pairs in the two independent objects is exactly 2^(ke) times the product of their safe ordered-basis counts. Summing distinct profile/syndrome pairs and discarding uncredited cases gives a genuine lower count in the original GL(b,2) sample space. On each leg, the positive occupancy recurrence and full-rank correction in SOURCE_RATE_BINDING.md give a lower bound for the corresponding safe-basis count; the two-leg product is justified by the explicit bijection here, not by independence of multiple requests in one basis. For the short contiguous profiles ideal readers distinguish every selected pair; the corresponding chart conditional lower probability is one. Boundary profiles omitted by the actual evaluator contribute zero. All uncredited flags remain in the denominator.

Column permutations preserve this distribution and the actual filter, since the rules depend on the positive-set span, pivot profiles, and all mixed pairs rather than column labels. Therefore averaging the priced per-height lower count with the binomial multiplicities of uniform signs gives the exact rational lower-bound interface of the existing positive-occupancy checker. At a specified zero position, the one-zero orientation-free estimate applies to the same flag family; independent sign masks cover each word with the specified zero pattern with the same multiplicity. These facts justify the integer mask-law comparison in SourceLawAdapter for the same sample space as recovery, conditional on the pinned matching/reader and rate certificate checks. They do not introduce a fresh sampling oracle or assert a Lean proof of the source laws.

## 4. Executed exhaustive regression and scope

Node v22.16.0 standalone run: node flag-bijection.cjs. Enumerates every invertible binary matrix in dimensions 1,2,3,4 and every X; computes actual inverse transpose separately, extracts reverse charts and quotient blocks directly, checks both depth-ordered array identities and chart reversal, groups by X,P,C and verifies the exact number of basis pairs and lift multiplicities, and checks each profile's exact flag count. 20,335 flags, 323,930 flag/subset cases, 386 distinct charts indexed by X, 68,648 chart/basis-pair cells. Incorrect no-reversal, no-dual, and artificial lift-dependent alternatives disagree in 222,438, 179,014, and 255,282 cases respectively. These are exact finite regression controls, not an exhaustive run at b=144 or larger. The dimension-free block identities are the universal proof. The run does not evaluate the actual matching/reader probability tables or native Lean. Source Git blob b6c51d16cb05e4e8a3aa5115d9ee597204982636; SHA-256 872396f3581661ced2395e3c152eaf117f5bd355664747212ba6e244ac7d0e8e; output Git blob 2ef1ba05018a67bed1d8ecf2c5675796eeb22d74.

Both candidate endpoints remain in the conditional register (2.2296496060029718, 2.229649606000). The substantive actual-map certificate integration, six unconditional physical amplification premises and catalogue-required human contributor verification are not certified by this supplement. The 25-module diagnostic remains staged/uncompiled; no independently admitted dispatch or new native receipt. No new digits. No source data redistribution.
