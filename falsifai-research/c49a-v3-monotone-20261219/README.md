# A source-linked 120-word monotone refinement of the 21-state sunflower-free walk

Zach Sparks (falsIF.ai), 19 December 2026. GPT-6.2 assisted discovery, construction, mathematical derivation and author-side computational checking. This is an openly disclosed conventional computational proof, not independent third-party verification, a full Lean proof, or a claim-specific native falsIF.ai/Governor release.

## Claim

For the unrestricted Erdős–Szemerédi three-sunflower-free capacity,
\[
 C_{49}>\frac{1571689807273776363}{10^{18}}=1.571689807273776363.
\]
The improvement over the then-current independently replayed catalogue lower endpoint 1.571689807218387522 is exactly 0.000000000055388841. The proof also compares against the *actual* upstream construction's growth rate, not just its printed endpoint, using an exact positive-vector upper certificate.

This is an incremental extension of Nakul Tiruviluamala's 21-state v3 automaton (the Kirschenman–Du 15-bit walk construction, extended by Wright, Gupta, Arifuddin and Tiruviluamala). The original source, relation, and all 7,292 old edge words are retained. We add 120 distinct labelled words, giving 7,412 words on 152 nonempty edges, without changing the 2,838 ordered state triples or boundary convention. We do not claim novelty for the walk lemma, Perron argument, or the underlying automaton. The new contribution is the independently generated insertion delta and its exact check.

## Reproduction (no redistribution of inherited source)

The original author hosts the two input files. Obtain them at their exact pinned revision:
```sh
curl -fL https://raw.githubusercontent.com/theslyprofessor/opt-certs-2026-12/059163751e408b5b9ebebb0ce750ddda023480d0/C_49a_v3/automaton.txt -o automaton.txt
curl -fL https://raw.githubusercontent.com/theslyprofessor/opt-certs-2026-12/059163751e408b5b9ebebb0ce750ddda023480d0/C_49a_v3/certificate.json -o old-certificate.json
node verify.cjs automaton.txt CANDIDATE.json old-certificate.json
```
The verifier checks raw Git blob SHA-1 identities: automaton 7d3caca28a86bf673a0fb9f4abc5d0522870a11b; old certificate 5f70ab7cca2fa43c16c5cd8c715493889a3ea47e. Upstream SHA-256 values are respectively 10a23b7880a8375a2c594ce02b30414b04b961a87f08a1a7e8985060490c257c and 2297d57c52af9a68a5464d1eae91652753796f10360a408c00ed9345fc4afaca. No original relation or edge lists are included here. CANDIDATE.json stores only new labelled associations, derived arithmetic certificate and search metadata. The original input's redistribution license was not established; its original public location is cited, not mirrored.

The exact verifier function was actually executed in a connected JavaScript execution environment using both fetched pinned source blobs. It checked 147,586 unordered triples of nonempty edge lists with allowed source triples, including repetitions, 152 diagonal cases, and 71,598 other potentially forbidden triples. No violation occurred; six deliberate negative controls were rejected. See VERIFICATION.json. The standalone raw-hash Node command above has not yet been run in an independent OS checkout (local DNS prevented fetching the input); connector blob identities were checked. The result is author-side, with a catalogue asterisk requested.

Optional search reproduction (may be slower than verification):
```sh
node screen.cjs automaton.txt old-certificate.json 0 441 > screen.json
node optimize.cjs automaton.txt screen.json > reconstructed-candidate.json
```
The exact screen visited all 441 possible state pairs and found 148 individually admissible additions in 17 pairs. It enumerated 1,337,137,044 old-word pairs and 8,047,450,999 subset-loop iterations. The selection routine found 120 mutually compatible additions after checking 103 pair conflicts and 50 residual triple conflicts. The randomized ordering uses a fixed deterministic seed and an approximate sensitivity score only for discovery; the proof does not require optimality, approximate eigenvalues, or the search routine.

## Complete transfer argument

Represent a 15-bit word by a subset of a 15-point block. Call a triple of words compatible if each bit column has 0, 1, or 3 ones. Equivalently, their three pairwise intersections agree. This definition allows repeated words. Let R be the given symmetric relation of ordered triples of states, and E(i,j) the distinct edge words after applying the delta.

The exact graph check establishes:

1. R is symmetric and contains every diagonal (i,i,i). On states {0,1}, R consists precisely of triples whose three bits do not have exactly two ones.
2. For any three edges (i,a),(j,b),(k,c) with (i,j,k) in R, any compatible choice of their three edge words has (a,b,c) in R. Moreover, if a=b=c then i=j=k and all three chosen words are identical. This includes repeated edges and words.
3. Words in each edge list are distinct, all are 15-bit, and all state labels are in range.

The checker proves item 2 exhaustively. It builds a binary tree for each word list and follows all five compatible bit patterns. A branch is rejected early only when a forced column has exactly two ones, or the identical subproblem has already been shown impossible. For three occurrences of one edge, the search additionally tracks whether any differing bit has been encountered; it rules out every nonconstant compatible triple. For distinct edge labels with a forbidden destination triple or a common destination, the search rules out *any* compatible triple. All other edge triples are allowed by item 2. Symmetry lets us enumerate unordered triples of edge labels with repetitions. No probabilistic assumption is used.

Encode a length-m walk starting and ending in {0,1} as 15m+2 bits: its initial state bit, its m successive words, and the complement of its final state bit. Let three such encodings be compatible, allowing repeated walks. Their initial state triple lies in R by item 1. Compatibility of their word blocks and item 2 propagate membership of R to the final state triple. The three final state bits also have compatible complements. If their sum is s, R requires s not equal to 2, and compatibility of complements requires 3-s not equal to 2, so s is 0 or 3. Thus their final states coincide. Applying the diagonal-destination clause of item 2 backwards at each step forces the three preceding states and the three words to coincide, all the way to the start. Hence the three walks are identical.

Consequently the family admits only constant compatible triples, and the encoding is injective: if two different walks encoded the same set, the three walks consisting of two copies of one and one of the other would be compatible, contradicting the preceding argument. This is the stronger repeated-set property and implies ordinary sunflower-freeness.

Let M(i,j)=|E(i,j)| and u=(1,1,0,...,0)^T. Matrix multiplication counts labelled walks, so the family size is exactly u^T M^m u. Strong sunflower-freeness is preserved by Cartesian products on disjoint coordinates: a compatible triple projects to compatible triples on each factor, each constant, hence is itself constant. It follows that any finite walk family of size A on d coordinates implies C49 >= A^(1/d) (take arbitrarily many disjoint tensor copies in the unrestricted limsup).

## Exact finite strict growth certificate

All quantities below are integers except explicitly defined rational ratios. Write q = 1571689807273776363 / 10^18 = a/b. The certificate supplies a positive integer vector v, positive integers P,Q,L, and K=3. The checker recomputes M from the actual reconstructed word lists and verifies, componentwise,
\[
 Q Mv\ge Pv,\qquad Lu\text{ propagated by }M^K\ge v,\qquad P b^{15}>Q a^{15}.
\]
The middle inequality means L M^K u >= v. Thus for any k>=0, u^T M^{K+k}u >= (u^T v/L)(P/Q)^k, by nonnegativity of M.

Set d=P b^15-Q a^15>0 and f=Q a^15. The certificate chooses k=303181275598910526, checks exactly
\[
(f+kd)(v_0+v_1)b^{15K+2}> fL a^{15K+2},
\]
and verifies the dimension 15(K+k)+2=4547719133983657937. By Bernoulli's inequality (1+d/f)^k >= 1+kd, the walk count is strictly larger than q^(15(K+k)+2). The finite tensor argument above proves the stated strict lower bound without relying on an asymptotic approximation.

For completeness the checker also verifies Q Mv <= Uv for a supplied integer U. A positive-vector upper bound gives rho(M)<=U/Q; exact arithmetic brackets the growth rate between 1.571689807273776363 and 1.571689807273776364. This brackets the growth rate of this particular construction, not the unrestricted capacity from above. The original certificate's positive vector is used on the original count matrix to verify M_old v_old < q^15 v_old in every coordinate, establishing a strict gain over the original construction itself.

## Sources and verification status

* Nakul Tiruviluamala, 21-state automaton and exact certificate, 18 Dec 2026: https://github.com/theslyprofessor/opt-certs-2026-12/tree/059163751e408b5b9ebebb0ce750ddda023480d0/C_49a_v3
* Sonny (GoCheckYourself.org), independent data-only replay of the original construction, 19 Dec 2026: https://github.com/SonnyChecksIn/replay-49a-lb/tree/60c1c015063b836354755916687bf5e497ed5e08
* G. Du, 15-bit walk reduction, Palomar registration: https://palomar-registry.org/ (PALOMAR-2026-12-16-000034 v2; see catalogue for precise link and source).
* Catalogue and prior contributors: https://teorth.github.io/optimizationproblems/constants/49a.html

This new delta has no independent third-party review, full kernel certificate, or claim-specific native falsIF.ai receipt. Prior internal native evidence for historical sunflower constructions is not transferred to this new 21-state theorem. Human contributor review of the information and references is pending before an upstream catalogue submission; asterisk retained. No Governor release is claimed.
