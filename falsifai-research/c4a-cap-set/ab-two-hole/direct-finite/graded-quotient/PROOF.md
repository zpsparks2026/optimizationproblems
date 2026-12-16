# Graded-direction theorem for actual cyclic quotient graphs

15 December 2026 Central — Zach Sparks / falsIF.ai, GPT-6.2 mathematical and computational assistance. Scoped conventional proof supplement, not a new capacity record, independent human verification, native receipt or compiled Lean certificate.

Let E be a binary vector space with ordered coordinate blocks. For any subspace H, p(H) lists its local images: at block i take the image of vectors vanishing on all preceding blocks. A selected edge of profiles adds exactly one dimension in one block. Suppose:

(R) Each lower profile has at most two selected successors, all changing the same block.

(G) For a base profile p of rank at most two, form a graph of its one-block, one-dimensional extensions. Distinct extensions x,y have an arc x to y iff the edge from x to the componentwise span of x and y is selected. There is no directed triangle, and any mutually connected pair changes the same block of p.

**Theorem.** For every actual H of rank at most two, the graph on nonzero cosets of E/H, with arc a to b for distinct cosets iff the actual profiles of H+<a> and H+<a,b> form a selected edge, has no directed triangle.

**Proof.** By the [profile-preserving unitriangular normal form](https://github.com/zpsparks2026/optimizationproblems/tree/af8d67cb67cbd1b8d700c6dde15d8d09904d85bd/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/quotient-orbits), take H to the direct sum of its local subspaces L_i. Choose complements C_i of L_i and represent each coset uniquely in their direct sum. Define its leading type tau(a)=(d,u), where d is the first nonzero block and u the nonzero value in C_d. The profile p(H+<a>) is p(H) extended at d by u and uniquely determines tau(a).

If two leading types differ, either their first blocks differ or their leading values are distinct nonzero vectors of the same binary block and hence independent. In either case the actual profile of H+<a,b> is the componentwise span of the two lower profiles: eliminate the earlier vector first, or use independence in the common block. No leading C_i component can be canceled by H. If tau(a)=tau(b), use the basis a,a+b instead. The second vector is nonzero and starts strictly later, so the actual upper profile extends the common lower profile at that later block. These facts concern actual spans, not an assumption that arbitrary profiles commute with sums.

Suppose a to b to c to a is an actual triangle.

1. Three distinct types: the three lower profiles are distinct extension vertices, and all arcs transport into G. Contradiction.
2. Exactly two equal types: relabel cyclically so tau(a)=tau(b) differs from tau(c). The first arc changes a block strictly later than their leading block d. The remaining arcs give mutual arcs between distinct extension vertices of p(H). By G they change the same leading block d. Hence b to c changes d, contradicting R because a and b have identical lower profile and a to b changes a later block.
3. All three types equal: the nonzero differences a+b, b+c, c+a start strictly later than their common leading block, and sum to zero. R forces their first nonzero block to be one common block e, with at most two possible nonzero leading values (the selected extensions). At e their leading values sum to zero. Three vectors drawn from at most two nonzero binary vectors cannot sum to zero: a repeated pair cancels leaving a nonzero vector. Contradiction.

Thus actual quotient triangles are impossible in all ambient dimensions under R and G. In the [cyclic prefix proof](https://github.com/zpsparks2026/optimizationproblems/tree/074ca8054f0e3ba095226878a642d599ee52df86/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/cyclic-prefix-quotient), Case A needs only R/G, rather than the previous 42 actual quotient graphs; Case B already follows from R via its linear quotient map. No mixed-reader or physical-fiber obligation is discharged here.

## Source and replay

Wu/deletfsi's actual FlagTable.lean at 39a732e2b70092dc748e480d9ffdb79ef74fb9a7 (https://github.com/deletfsi/cap-set-growth-constant/blob/39a732e2b70092dc748e480d9ffdb79ef74fb9a7/versions/v4/FlagTable.lean) has Git blob 57f231d7846da6195f0bce23b5779efb80757313 and SHA256 735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52. Its rows_ok and graphs_ok statements are precisely R/G with the edge validity conditions. Credit Wu's table and Gu's original profile-graph argument; the explicit graded quotient implication is a proof simplification, not a literature novelty claim. The foreign source is not bundled.

Run node verify_graded.cjs FlagTable.lean. Two exact Node executions matched; an independent Python set-of-vectors checker matched all 11 shared counts and rejected three synthetic quotient triangles isolating the R, mutual-arc and triangle conditions. Their triples of actual coset representatives for H=0 were respectively (1,3,5), (1,3,2), and (2,4,6). The local Python archive also records the controls and normal/optimized replays. Both implementations reject a changed source byte. The local source transfer initially missed a blank line, repaired and verified against both hashes before execution.

The source has 200 rows and 114 edges; the 42 base profiles of rank at most two have 261 extension vertices, 1,398 ordered pairs (699 unordered), 6,342 ordered distinct triples, 332 arcs, 16 mutual pairs, no cross-block mutual pair, no triangle. Compared with the preceding 40,458 unordered actual canonical pairs, only 699 unordered type pairs are needed (57.88-fold reduction in pair count, not a runtime measurement). The earlier full actual graph enumeration used 1,496,187 pairs. No price or actual quotient graph enumeration was repeated.

Lean unavailable locally; reuse source rows_ok/graphs_ok and formalize the general three-case implication with the profile-preserving normal form on the independently qualified, admitted full-project route. No new kernel result, native dispatch or Governor disposition. Both 2.2297185 and 2.2297192 remain conditional on universal mixed-reader, recursive physical and whole-proof integration/contributor verification. Donahue's 2.2297163382* (PR #857, merged Dec 15) and Qian's 2.229671139787 are the same-scope comparators. No new catalogue submission, record, spending or schedule change.
