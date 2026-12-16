# Orbit compression of the actual cyclic quotient graph

16 December 2026 (15 December Central) — Zach Sparks / falsIF.ai; GPT-6.2 mathematical and computational assistance. Scoped conventional proof and kernel-oriented staging, not a new cap-set capacity record, independent human review, native receipt, Governor release or compiled Lean certificate.

## 1. Profile-preserving normal form

Let E be a finite binary coordinate space partitioned into ordered contiguous blocks E_0,...,E_(m-1), and let F_i be the vectors zero in all blocks before i. For a subspace H, define L_i(H) as the image of H intersect F_i on E_i. Write p(H) for the list of these actual local subspaces (not merely their dimensions), and H_0 for the direct sum of L_i(H) in E. The following lemma works in any finite block widths.

**Lemma.** There is an invertible block-lower-unitriangular linear map T on E, with identity on every diagonal block, taking H_0 onto H and satisfying p(TV)=p(V) for every subspace V of E.

Proof: take the unique reduced row-echelon basis b_j of H using the earliest nonzero coordinate as pivot j, and with value zero at every other pivot. Write c_j for b_j restricted to its own pivot block and zero elsewhere. Each L_i(H) has basis the c_j for pivots j in block i: a vector of H vanishes on the earlier blocks exactly when its coefficients at earlier pivots are zero. Vectors with later pivots contribute zero on block i. In particular the c_j form a basis of H_0 and contain exactly one nonzero pivot coordinate among all the pivots of H, at j. Define T(e_j)=e_j+(b_j-c_j) for pivot coordinates j and T(e_j)=e_j at nonpivots, where e_j are the standard basis vectors. Every added tail b_j-c_j is in blocks strictly later than j. Thus T=I+N with N strictly block-lower triangular, N^m=0, and T^{-1}=I+N+...+N^(m-1) in characteristic two. By the pivot-coordinate property of c_j, T(c_j)=b_j. Hence T(H_0)=H. For each i both T and its inverse preserve F_i, and on F_i the projection to E_i is unchanged. Consequently T(V intersect F_i)=TV intersect F_i and L_i(TV)=L_i(V), as actual subspaces. This proves the lemma.

## 2. Actual quotient graph, not a symbolic join

For H of rank <=2 in F2^7 and block widths (1,2,2,1,1), define the quotient graph with nonzero cosets a+H as vertices and an arc a+H -> b+H for distinct vertices exactly when the Wu source table selects the edge from p(H+<a>) to p(H+<a,b>). Here both profiles are computed from their actual spans, never by equating the profile of a sum with the blockwise sum of profiles.

The map from Section 1 induces a bijection of the nonzero cosets of H_0 and H, a+H_0 -> T(a)+H. It transports both actual spans to their corresponding spans and preserves their profiles, hence is an isomorphism of the directed graphs. In particular it preserves every directed triangle. Thus it is enough to check each canonical H_0, one per actual profile of rank <=2. This uses no conjecture that equal profiles imply equal actual subspaces. It instead constructs a simultaneous linear isomorphism of the whole quotient graph. The previous all-one-zero prefix proof (commit 074ca8054f0e3ba095226878a642d599ee52df86, cyclic-prefix-quotient/PROOF.md) can replace its exhaustive graph step by this smaller certificate. Its other prefix case, common-block/outdegree bound and two-line obstruction are unchanged. Mixed reader recovery and the full recursive physical construction do not follow from this lemma.

## 3. Exact orbit multiplicity and validation

For a fixed profile, choose the canonical reduced basis of every local L_i. Its lift in reduced row-echelon form has exactly dim(L_i)*(width_j-dim(L_j)) freely assignable binary coefficients in each later block j>i, since every other pivot coefficient is zero. These independent coefficients uniquely specify the global reduced basis, with the given local profiles, and every H with that profile has such a basis. Therefore the multiplicity of an orbit is 2^sum_{i<j} dim(L_i)*(width_j-dim(L_j)). This is a count of actual subspaces, not a multiplicity of coset representatives.

The checker verify_orbits.py enumerates all canonical profiles directly as products of local subspaces, then checks the actual quotient graph for every canonical H_0. Its separate RREF enumeration runs through all choices of pivot positions and free tail coefficients in F2^7, verifies the constructed unitriangular map and its bijectivity, checks T(H_0)=H and cross-checks orbit multiplicity against the formula above. This is a different finite enumeration from the previous extension/deduplication method. Multiplying graph statistics by orbit multiplicity exactly reconstructs the earlier full enumeration, rank by rank.

| Rank | Actual base spaces | Canonical graphs | Representative pairs | Weighted full pairs | Weighted full arcs |
|---:|---:|---:|---:|---:|---:|
|0|1|1|8001|8001|6336|
|1|127|9|17577|248031|182112|
|2|2667|32|14880|1240155|894124|
|Total|2795|42|40458|1496187|1082572|

The 42 canonical graphs contain 26,870 selected arcs and no directed triangles. The earlier all-space graph check required 1,496,187 unordered pairs; the new exact reduction needs 40,458 (36.98-fold reduction). The all-extensions mutation gives a concrete directed triangle with cosets 1,2,3. A swap across blocks, or a swap of the two coordinates within a two-dimensional block, is invertible but fails the profile-invariance property, demonstrating why both triangularity and identity diagonal matter. A changed source byte is rejected by digest validation. The finite graph proof is ordinary exact computation plus the general linear-algebra lemma, not a statement that the graph has been certified by Lean.

## 4. Reproduction and native scope

Source: Wu/deletfsi, FlagTable.lean at https://github.com/deletfsi/cap-set-growth-constant/blob/39a732e2b70092dc748e480d9ffdb79ef74fb9a7/versions/v4/FlagTable.lean (Git blob 57f231d7846da6195f0bce23b5779efb80757313; SHA256 735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52). Obtain the original file at that pin; the third-party source is not bundled. Gu's simultaneous node law and Wu's table remain credited. This linear-algebra proof is a simplification of the falsIF.ai actual quotient verification, not a claim of novelty for flag normal forms.

Run python3 -I -B verify_orbits.py FlagTable.lean and python3 -O -I -B verify_orbits.py FlagTable.lean; compare both outputs to result.json. Both modes were executed locally with identical outputs. The first manual source reconstruction failed the pinned digest because one 4 entry was shifted two positions; a partial base64 copy also failed. The final reconstruction matched both the exact Git blob and SHA256 before computation. The original table is not distributed. The prior full Python and JavaScript check results are preserved separately at the earlier commit. Local Lean is unavailable; OrbitGraph.lean is an uncompiled 42-theorem finite-check draft, which imports the original table rather than duplicating it. Its theorem statements do not establish the abstract unitriangular lemma in Lean. An independently qualified operator must compile the exact project with the original table imports on the pinned Lean 4.36.0 toolchain, repair any elaboration or performance defects, check transitive axioms and independently review and admit native execution. Local calculations are not a native falsIF.ai receipt.

## 5. Release boundary

Both numerical candidates 2.2297185 and 2.2297192 remain conditional. Repository source on this invocation has Donahue's starred 2.2297163382 (PR 857, merged 15 December 2026) and Qian's independently replayed 2.229671139787, blob 509dc982b0b6b5a85083ff6f6c867ba056046114. The old 2.2296496060029718 candidate is overtaken. This proof narrows one already supported component, not the outstanding universal mixed-reader and grouped-fiber/cardinality obligations or whole-proof human verification. No catalogue submission, qualifying NSF increment, native admission, Governor release, extra expenditure or schedule change.
