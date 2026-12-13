# Two seven-dimensional holes in an alternating-layout cap-set path

**Claim (ordinary computational proof, independent verification pending): Lambda > 2.2296884.** Zach Sparks / falsIF.ai research, generated and locally checked by GPT-6.2, December 13, 2026 UTC. No full native falsIF.ai check, Governor release, Lean/kernel certification, human contributor review, or catalogue acceptance is asserted. This is a strict asymptotic lower bound using the cited results of Lu, not a finite numerical extrapolation.

The prior public catalogue lists 2.2296496059* (Linge). The strongest pending comparator located on December 13 is 2.22967576593* (PR #737, consolidated into #733); this threshold exceeds it by 0.00001263407. See https://teorth.github.io/optimizationproblems/constants/4a.html and https://github.com/teorth/optimizationproblems/pull/733. Retain all prior credits and verification marks.

## 1. Local synchronizer

Use the 27 eight-bit row masks printed in the catalogue entry [Lin2026] (Linge, based on LaVerdi and the earlier sunflower construction). Bits are numbered from zero, least significant first. Let i=b0, j=1-b1. In layout A a row is an edge i->j; in layout B it is an edge 1-j->1-i. Equivalently B interchanges the two actual port bits. Bits 2,3,4,5,6,7 are real bits in both layouts. A macro is a marked closed walk of 28 rows: positions 0..13 in A and 14..27 in B. The port bits are not real bits.

The alternating layout, the reweighting of mixed-state obstructions, and the P,Q,D notation below are inspired by the mathematical method of the competing submission @deletfsi, https://github.com/deletfsi/cap-set-growth-constant/blob/9ec6ab64/versions/v1/METHOD.md . Its source code and certificate data were not copied or executed. The new threshold vectors, two-seven-dimensional-hole geometry, path transfer and exact checker were constructed in this investigation.

Let h=1-b4, m=sum of bits 2,3,5,6,7, P=3(i+j)-2, Q=|i-j|-2h(i+j-1), D=i-j. The six nonblocking types, indexed 0..5 by (i,j,m,h), are (0,0,0,0), (0,0,3,1), (0,1,3,0), (1,0,2,1), (1,1,2,0), (1,1,4,1). Admit a walk containing row 236. Otherwise require both score totals to be at least the thresholds for the type of its first row:

| Test | A score | B score | Thresholds |
|---|---|---|---|
| 1 | 4P-2D | 3Q | 1,1,1,2,2,2 |
| 2 | 3Q-4D | 4P | 2,2,2,1,1,1 |

Proof of the witness property: a nonconstant triple of real-bit words must have a coordinate with exactly two ones. The finite graph used to prove this has vertices the eight ordered triples of ports. For each layout and each of the 27^3 ordered triples of rows, include the edge between port triples if no real bit witnesses. The checker enumerates both layouts, 39,366 ordered cases, producing 1,614 compatible edges with multiplicity. Take the reachability closure of their union. A closed compatible triple can use only edges whose reverse endpoints are reachable. For all 684 such edges the checker establishes: (a) a diagonal port state can only go to a diagonal port state, and then all three rows are identical; (b) mixed port states keep their number s=1 or s=2 of ones; their rows never include 236; and (c) in state s the sum of test-s scores of the three rows is nonpositive, in both layouts. Thus a nonconstant closed triple must stay mixed with fixed s, and its total test-s score is nonpositive. The actual compatible head-type triples in A, sorted within triples, are 004,114,115,123 in state 1 and 044,145,155,235 in state 2. Their threshold sums are strictly positive. This contradicts admission of all three walks. Consequently the real-bit word family has the desired witness property, even allowing repetition in triples. Taking a triple (w,w,w') also establishes that the full walks are determined by their real words.

## 2. Two-hole path, without physical recursion

In each macro designate real bits (14,2) and (27,5) as inlet and outlet, respectively. Let s be the inlet bit and t the complement of the outlet bit. Both designated positions are seven-dimensional slots. Concatenate N macros along a path, enforcing t of a macro equal to s of its successor, and fix the first s and last t to zero. Erase both designated bits in every macro, including fixed endpoint bits.

Lemma: the projected record is injective and the projected word family has the witness property. Suppose a triple of full assignments has no witness in any retained coordinate and differs somewhere. In each differing macro choose a local witness, which must be a deleted coordinate, not a fixed endpoint. It points to the neighboring macro. The complementary endpoint has exactly one one across the triple and therefore also differs. Two neighbors cannot point toward each other, since complementary triples cannot both have two ones. The nonempty finite set of differing vertices would have an outgoing edge at every vertex, hence a directed cycle. A path has no such cycle except an impossible reciprocal pair. Contradiction. Taking two assignments equal proves injectivity as well.

Only after constructing these projected binary records do we instantiate the physical slots: no actual seven-dimensional vector is punctured or assumed to admit a new color. Each row has five seven-dimensional slots and one scalar slot before deleting the designated bits. The resulting dimension is (28*36-14)N=994N. There is no recursive physical slot or old six-round hphys premise in this path proof.

## 3. Filling, count and exact arithmetic

Use Lu, ZeHua, arXiv:2611.30110v1, https://arxiv.org/html/2611.30110v1 , Definition 2.1, Lemma 2.2, Proposition 2.3(1), Lemma 5.1, Table 2, Proposition 5.2 and Theorem 1.1. The retained bits 1 and 0 are marked and ordinary; scalar realizations have weights 1 and 2, respectively. The two-color slot axioms applied to the projected witness family recover the retained word, isolated ordinary choices and scalar values from any zero-sum triple. By Lu's filling proposition, the remaining A marked and B active ordinary positions can be pooled and filled with at least c X^A Y^B points, with c>0 independent of their counts and order when 9B<=718A and 6A<=137B. Distinct recovered records cannot produce a nonconstant zero-sum triple or duplicate vector. This is an application of the cited published mathematical construction to the new projected word family; it does not purport to independently reprove Lu's Appendix C. Table 2 floors are usable directly as lower weights in Lu's grouped-node matrices (the lower component weights can be retained through the positive matrix products). Four exact strict price inequalities per round certify the filling parameters. The first seed is strictly less than Lu's proved threshold.

Normalize all counts by f=2.2292 per dimension. Each retained seven-slot has weight X/f^7 or (64+Y)/f^7, and a scalar bit b has weight (2-b)/f. For each (s,t), sum normalized walk weights, over closed walks matching the two port bits and both tests, or containing blocking row 236. Let M be this 2x2 matrix, with rows s and columns t. The full normalized mass polynomial evaluated at X,Y is (M^N)[0,0]. Expansion in the ordinary factors counts each choice of active positions and isolated labels. By the path lemma there is no duplicate projected record. Hence this counts exactly the weighted records before the cone restriction, not an assumed finite-cap-to-capacity lift.

For a lower enclosure L of M, compute a downward-rounded unrestricted walk matrix, subtract the upward-rounded weights of live walks failing test 1, and subtract those failing test 2 (double subtraction of the intersection only weakens the bound). For upper tail matrices U,V ignore both tests, and use (X*t^-718,Y*t^9) and (X*t^6,Y*t^-137) respectively with t=1.00001. Every monomial outside the cone gets multiplied by at least one in one of these two tails. For the ordinary isolated part the weight 64 is not tilted. Thus the normalized in-cone mass is at least (L^N)[0,0]-(U^N)[0,0]-(V^N)[0,0]. The checker proves L,U,V entrywise strictly positive.

The finite integer DP uses scale S=10^40. Each row rational is rounded down or up according to its intended bound. DP states store starting port, current port, head type (if needed), and accumulated score. Each step sums nonnegative products and divides by S with the corresponding directed rounding. Induction gives the entrywise bounds. The reversed layout traversal is also replayed using transposed row edges in reverse order with the original scores and head type. This is an alternative computational evaluation by the same model, not independent external verification.

For a positive two-by-two matrix with integer entries a,b,c,d on scale S and target tau, let H=S*(tau/f)^994. Its Perron root is strictly above H if H<=max(a,d), or if (H-a)(H-d)<bc. It is strictly below H if H>max(a,d) and (H-a)(H-d)>bc. These inequalities are checked as exact rational signs. The main lower root is above tau while both upper tails are below tau after taking dimension roots. Perron-Frobenius and positivity of the 00 coefficient give an exponential margin for the in-cone mass. Restoring f^(994N) and multiplying by the length-independent filling constant gives Lambda>tau. Products give the usual capacity limit.

The two rounds, each checked forward and backward, are:

| Strict input seed | Strict output |
|---|---|
| 2.229206468135 | 2.2296877 |
| 2.229673076 | 2.2296884 |

The second seed is strictly below the first output. All four price checks per round and three spectral signs per direction pass. The first round by itself is already competitive. In the final forward replay L*S (i.e., the integer entries representing L) in row-major order is 6448583918582508254752476098860467067296, 4001931094788616953766103192669088719585, 9641526127462038072526258898671019737788, 5985744837351418674052747336512219899696. The checker also rejects 22 controls (two zero-threshold failures, eight perturbed prices, twelve altered spectral thresholds).

## 4. Reproduce

Retrieve our pinned predecessor's stdlib-only verify.py (public commit 23e6ca751abf365bea987227d60d957d74a832a5, directory falsifai-research/c4a-cap-set/two-score-lu-transfer, SHA256 fa79883f272e082168f78de7671bc8c3524bfb5368f7366c49b1b760a27b6c66). Place next to alternating_exact.py, and run without optimization:

    python3 alternating_exact.py

Expected four PASS lines, result alternating_exact.json SHA256 42717ed17577c3a56312f7465914cc945bafee4de74d0e44433516c257caf3b2. Exact checker SHA256 42c25498f97f60b5d220e052b5b1a684af8b01a466b354b32755ab981b546b03. These byte hashes refer to the locally executed files. Published checker blob 12116e2df852e8280610b7829a7174587401dd8c matches locally executed Git blob. All needed finite input is present here and in the pinned predecessor; no competitor files or private source tables are redistributed.

Scope: ordinary computational proof candidate, relying on cited Lu preprint; no claim of absolute novelty, independent verification, native falsIF.ai admission/receipt or kernel certification. Actual human contributor verification is required by the catalogue AI-use policy before submitting the starred row. No new resource purchase. 
