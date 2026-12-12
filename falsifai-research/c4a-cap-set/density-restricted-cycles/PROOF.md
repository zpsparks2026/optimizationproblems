# Density-restricted cycles of synchronized cap-set macros

2026-12-12. Zach Sparks / falsIF.ai research. GPT-6.2 assisted construction, proof and exact replay. Ordinary mathematical proof candidate using the cited published preprint's theorems; human contributor review, native falsIF.ai validation, full kernel certification and catalogue submission remain pending. No Governor release or independent verification claimed.

**Claim:** the asymptotic ternary cap-set capacity Lambda is strictly greater than 2.22967331. This exceeds the catalogue-listed 2.2296496059 and the reported pending PR #733 (2.229671139787), but not the reported pending PR #737 (2.22967576593). It is not a best-known record claim.

## Sources and provenance

- Lu, arXiv:2611.30110v1, https://arxiv.org/html/2611.30110v1, Definition 2.1, Propositions 2.3 and 5.2, Theorem 1.1 and Table 2. We use the theorem as a cited mathematical dependency, not as a native-certified theorem.
- The DEGKM binary gadget as reproduced by Linge and LaVerdi in the Tao optimization problems catalogue, constant 4a.
- Previous public two-score 32-step macro proof and exact verifier, commit 23e6ca751abf365bea987227d60d957d74a832a5, directory ../two-score-lu-transfer. Four exact rounds establish the seed used here.
- Previous public two-erased-seven-dimensional-port path proof, commit 8af36f92346b053a6ebc89019156f2f4da1f883b, directory ../two-erased-7d-ports.
- The nested five-cycle exploratory geometry from the same GPT research lane motivated the density restriction. An independent reconstruction of that particular five-cycle did not reproduce its speculative rate; no such rate is claimed here. The construction here uses 32 macros, independently evaluated exact matrices. We acknowledge the competing nested-walk and reweighted-walk submissions https://github.com/teorth/optimizationproblems/pull/733 and https://github.com/teorth/optimizationproblems/pull/737; no priority claim for nested architecture generally is made.

## 1. Local word family

Use the full 32-step macro word family from the two-score proof: cyclic row-state compatibility, the two-row head, and the suffix G,J cutoffs, with J cutoff vector [-2,0,-1,2,4,3,2,1,-1,1,3,2,1,0,-2,-3,-4,-6] as in the two-erased-port proof. The finite checks in the predecessor and this verifier establish the requisite strict mixed-head cutoff inequalities (maximum G sum 118 < 120; maximum J sum -2 < 0). The predecessor's proof of the triple property therefore applies with these cutoffs. Every triple of full macro words, including repeated words, either consists of identical words or has a real-bit coordinate with exactly two ones. All row coordinates are zero-indexed. Real seven-dimensional slots are bits 2,3,5,6,7; scalar slot is bit 4.

## 2. Cycle synchronization lemma (ordinary universal proof)

At vertex v of a simple cycle of length m >= 3, designate two different real seven-dimensional slots as source and target ports. Define the target state as the complement of the target bit. Require target state at v to equal source bit at v+1, cyclically. Erase both port slots at each vertex, keeping the other real bits. Restrict the allowed assignments to source-bit count strictly between m/3 and 2m/3.

Consider any triple of allowed full assignments having no retained coordinate with exactly two ones. Let S be the vertices at which the three full local words are not all identical. Every vertex of S has a local witness by the triple property, necessarily at an erased base port. The complementary endpoint of that edge has exactly one one in the triple, so also belongs to S. Each edge supplies a two-one witness to at most one endpoint. Choosing a witness at each vertex of S gives an injection into the internal edges of S. If S is a nonempty proper subset, its induced graph is a disjoint union of paths and has strictly fewer edges than vertices, a contradiction.

If S is the entire cycle, the injection is a bijection. Orient each edge from its selected witnessing endpoint toward its other endpoint. Every vertex has exactly one outgoing edge, and thus one incoming edge. On a simple cycle the orientation is uniformly clockwise or uniformly counterclockwise. Therefore the triple of source bits has sum exactly one at every vertex, or exactly two at every vertex, respectively (complementing a triple of sum two gives sum one). Summing over the cycle gives m or 2m. But the three allowed assignments each have source count strictly between m/3 and 2m/3, so their total is strictly between m and 2m. Contradiction. Hence S is empty. This proves the retained family has the triple property and, by applying it to a triple with two equal assignments, the projection from full assignments is injective.

Use m=32, source slot (16,2), target slot (31,5), and source count 11 through 21 inclusive. The base cycle lemma keeps all other slots, including the next two ports.

## 3. Outer path

From each supermacro erase one extra seven-dimensional slot (16,3) in vertex 0 and one extra slot (8,2) in vertex 31, defining source and complementary target as above. Concatenate supermacros on a path with complementary adjacent erased bits and fixed endpoint states 0. For a triple with no retained witness, choose an erased witness for each differing supermacro. Fixed endpoint bits cannot witness; internal complementary edges each serve at most one endpoint, and the other endpoint is differing. Any nonempty induced subgraph of a finite path has fewer edges than vertices. Thus the retained outer family again has the triple property and injective projection. These two applications are sequential: no unjustified assertion of synchronization on a general graph is needed.

Each full macro has dimension 32*(5*7+1)=1152. The base cycle erases 14 dimensions per macro; two further seven-dimensional slots are erased per supermacro. Dimension per supermacro is D=32*(1152-14)-14=36402.

## 4. Physical transfer and uniform loss

We apply exactly the Lu two-color alphabet recovery and filling theorem used by the predecessor proof (Def. 2.1, Prop. 2.3 and Prop. 5.2). With no retained two-one witness, a zero-sum triple must use the same binary record; the same ordinary isolated choices then recover. Within that record use the pooled cap filling for marked count A and active ordinary count B. The polynomial weight is X^A Y^B, with each ordinary slot contributing 64+Y (64 isolated choices, or active), and each scalar factor 2-bit4. The uniform filling factor c>0 from the cited result applies for 9B<=718A and 6A<=137B. Thus there is one cap per admissible recovered record, of size at least c times its monomial weight, and their union is a cap. Erased bits affect the allowed records but carry no physical weight or dimension. The source prices are taken from the predecessor's final round at seed 2.22965686415 (the strict lower bound obtained in its third round); all four price tests pass exactly. No six-round conditional hphys assumption is substituted for the cited theorem.

For clarity regarding conservative source floor rates: the nonnegative two-state chain entries are monotone in eta and B. In the term with a quotient R0=V/U, clear the denominator by U^3: the corresponding entries are beta eta182*(3 V U^2+178y U^3), beta eta182*U^3, beta B182*U^3, 0, where U=beta eta183*(3x+180y) and V=beta B183. These are nonnegative polynomials in the lowered rates, so the floor substitution preserves the needed lower estimates even though V/U alone is not coordinatewise monotone.

## 5. Exact transfer and tail exclusion

For each of the three substitutions (main and two tilts), build the two-by-two matrix for a base macro with erased source and target states. At vertices 0 and 31 use modified matrices conditioned on the extra port bit and omit its weight. The supermacro matrix K indexed by outer states i,j is the sum of products over cyclic base-state sequences s_0,...,s_31 with 11<=sum s_v<=21, of the entries M_v[s_v,s_(v+1 mod 32)]. This is exactly the trace contraction with a count variable. Nonnegative products count all and only permitted choices. Outer path length L gives the entry (K^L)[0,0].

For t=1.000001, the substitutions X -> X*t^(-718), Y -> Y*t^9 and X -> X*t^6, Y -> Y*t^(-137) multiply every out-of-cone monomial for the corresponding inequality by at least 1. The total excluded mass is bounded by the sum of the two substituted path weights. The verifier normalizes every slot by f^dimension, f=2.2292, takes Q=10^40 and rounds down for main, up for tails. Backward row DP tracks the two suffix scores or a dead-row flag; the two-row head enforces the exact source cutoff and cyclic row closure. Rounding after each positive sum/product gives an entrywise enclosure by induction. Integer tensor DP tracks the base source count and cyclic closure; divide by Q^(m-1) with directed rounding. This gives integer matrices enclosing Q times the normalized actual K.

Compare with h=Q*(2.22967331/f)^36402 using rational arithmetic, via the two-by-two characteristic determinant (and the diagonal tests). Main lower matrix has Perron root strictly above h and all entries positive. Both tail upper matrices have Perron roots strictly below h. Exact signs are +1,-1,-1. Consequently the main path weight minus excluded weights grows at an exponential rate strictly greater than 2.22967331^D. The positive main matrix gives a positive Perron coefficient in the fixed boundary entry, and the tails are exponentially smaller. The uniform factor c does not change the limiting D L-th root. This establishes the claimed strict asymptotic lower bound on actual cap sets, not merely a finite cap witness extrapolated without a construction.

## Reproduce

Run the predecessor first, then this verifier, with assertions enabled and Python 3 standard library only:

    cd ../two-score-lu-transfer
    python3 verify.py
    cd ../density-restricted-cycles
    PYTHONPATH=../two-score-lu-transfer python3 verify_density.py

The predecessor verify.py raw SHA256 is fa79883f272e082168f78de7671bc8c3524bfb5368f7366c49b1b760a27b6c66.
This verifier raw SHA256 is 91bec5414776f90102667b8c5982076cf5b9b48d20bce0241bf0ccf6e39acf02.
Generated density_results.json SHA256 is 0cf54deae89d488b72d2b597b9e99d65c44375a0a723dd8823c9d5242d2a1a8e.
Replay log SHA256 is c6b4bdfabd67bf8948aa33231b3033b0ab24c89d693842fabdc7f2850f44b6f8.

Local exact replay passed. This is a public ordinary proof candidate, not independently verified, native-certified, accepted by the catalogue, or a full Lean proof. Actual human review of AI-assisted contributions is required under the upstream contribution rules; no attestation is implied.
