# Seven-row quotient certificate for cyclic one-zero exclusion

15 December 2026 — Zach Sparks / falsIF.ai, mathematical derivation and computational assistance by GPT-6.2. This is a source-bound conventional proof supplement for the all-one-zero part of the simultaneous Gu/Wu node law, not a new capacity record, human verification, Lean kernel certificate, native receipt or Governor release. It does not assert mixed-reader correctness or the full recursive physical construction.

## 1. Reduce the actual ternary triple to cyclic binary spaces

Use the finite full-column-rank binary row matrix from the simultaneous node law (the partial map is empty on rank failure). Three one-zero ternary words summing to zero either have a common zero and are identical, or have three distinct zero coordinates. Indeed two coincident zero positions would force the third to be zero there too. Away from the distinct zeros, all three nonzero entries coincide, since three signs sum to zero in F3 only when equal. At each of the three special positions the two nonzero entries are opposite. The numbers of plus signs differ by at most two; equal coordinate sums imply equality of those counts modulo three, hence exact equality. There are three plus signs among the six nonzero entries at the special positions, so each word has exactly one there. The plus assignments at these positions form a fixed-point-free permutation, necessarily a 3-cycle. Orientation reversal when the plus count is less than three is the same for all three words, and preserves this conclusion. Write h for the oriented common plus count (h>=3).

The common plus columns outside the special positions span K of dimension h-1. Let u_0,u_1,u_2 be the distinct special columns, numbered in the cyclic order of the oriented edges. Full column rank gives

    V_i = K + <u_i>,   W_i = K + <u_i,u_(i+1)>  (indices modulo 3).

Thus dim V_i=h, dim W_i=h+1. Each accepted edge requires that the prefix pivots of V_i and W_i agree up to the stopping row of the (h-3)-rd pivot of V_i (empty prefix when h=3), and then uses the same five-block table of widths (1,2,2,1,1).

Let p be the earliest of the three stopping rows, pi the projection onto rows through p. At each prefix through p, the rank of V_i equals that of W_i; and V_(i+1) is contained in W_i. Cyclic inequalities force equality of all three ranks. At p all reach h-3, so all stop at p. Inclusion with equal rank also forces equality of their actual projected spaces, pi(V_i)=pi(W_i)=D. As K has codimension one in each V_i, dim pi(K) is either h-3 or h-4. Let K0=K intersect ker(pi), and let T be restriction to the next seven rows. All local profiles of the original spaces in those rows are exactly the block profiles of T(V_i intersect ker(pi)) and T(W_i intersect ker(pi)). This is true even if T has a kernel: requiring zero on any additional prefix of the window is a condition on T itself.

## 2. Case A: the common K fills the prefix

If pi(K)=D, choose lifts v_i in u_i+K with pi(v_i)=0. Then

    V_i intersect ker(pi) = K0 + <v_i>,
    W_i intersect ker(pi) = K0 + <v_i,v_(i+1)>.

Here dim K0=2. Set H=T(K0) in F2^7 and a_i=T(v_i)+H in the quotient. The window spaces are H+<a_i> and H+<a_i,a_(i+1)> (using any representatives). A selected table edge strictly raises one local dimension. A zero coset a_i would make the preceding upper and lower actual spaces identical; equal adjacent cosets would likewise prevent that edge. Thus all three quotient cosets are distinct and nonzero.

For every actual H of dimension at most two in F2^7, form the directed graph on nonzero cosets of H, with arc a->b exactly when the actual block profile of H+<a> has a selected table edge to the actual block profile of H+<a,b>. The new exhaustive certificate finds no directed triangle for any such H. Therefore this case is impossible. No assumption that two abstractly equal profiles give identical actual spaces is used.

## 3. Case B: K lacks one prefix dimension

If dim pi(K)=h-4, select d in D outside pi(K). Each u_i has nonzero class in D/pi(K), which has dimension one. Replace u_i by v_i in u_i+K with pi(v_i)=d, the same actual prefix vector for all i. Now

    V_i intersect ker(pi) = K0,
    W_i intersect ker(pi) = K0 + <v_i+v_(i+1)>.

Here dim K0=3. Write H=T(K0), x_i=T(v_i+v_(i+1)); then x_0+x_1+x_2=0. All three edges start at the very same actual H. The source table has at most two selected successors, changing one common block I. Before I the projected dimensions of H and H+<x_i> agree: cumulative dimensions of local profiles give exactly these prefix ranks. Hence their actual prefix projections agree by inclusion.

Let P be projection onto the window rows preceding I, and L the local image on I of vectors in H with P=0. On the linear subspace of vectors x with P(x) in P(H), define q(x) by choosing any k in H with P(k)=P(x), and returning (x+k)|_I modulo L. It is well-defined (different choices differ by an element of H with zero prefix) and linear (one may add lifts). In an actual selected extension H+<x_i>, q(x_i) is nonzero and spans exactly the new local line modulo L. Over F2 a line contains just one nonzero vector. There are at most two possible such vectors, from the two selected successors. But three elements from a set of at most two nonzero binary vectors cannot sum to zero. This contradicts linearity and x_0+x_1+x_2=0.

Thus a nonidentical all-one-zero triple is impossible for every finite full-column-rank matrix accepted by the source law, with no bound on the original word length. This substitutes for the more involved all-identical/mixed-profile case split of Section C of the pinned finite-node-law proof. The mixed nozero/one-zero reader theorem (Section D) is not implied and is not claimed here.

## 4. Exact finite graph and reproduction

Source: Wu/deletfsi, [FlagTable.lean](https://github.com/deletfsi/cap-set-growth-constant/blob/39a732e2b70092dc748e480d9ffdb79ef74fb9a7/versions/v4/FlagTable.lean), Git blob 57f231d7846da6195f0bce23b5779efb80757313, SHA256 735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52. Obtain the original file lawfully at that pin; its table is not bundled or republished. Alex Gu's simultaneous node law and original proof remain credited. Pinned prior source-law reconstruction: [FINITE_NODE_LAW.md](https://github.com/zpsparks2026/optimizationproblems/blob/12f91683cf08714dbda9419e30bda6e844b022bc/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/finite-node-law/FINITE_NODE_LAW.md).

The two implementations independently enumerate all actual subspaces H of ranks 0,1,2 by extending each lower subspace with every nonzero coset and deduplicating actual sets. Their counts are 1,127,2667 (also the binary Gaussian binomial coefficients). Every quotient has 2^(7-rank(H))-1 nonzero elements. The JavaScript implementation checks each unordered pair using its union of four cosets; independently computes the profile by direct restrictions and first-pivot elimination. The Python implementation visits each quotient plane once (its three nonzero cosets), checking all six ordered pairs. Both compute the actual profile of the whole span; neither substitutes a join of symbolic profiles. The intersection of outgoing neighbors of b and incoming neighbors of a detects any directed triangle through an edge a->b. There are 1,496,187 unordered pairs and 1,082,572 selected directed arcs across the 2,795 actual H; no triangle. Both independently produce the same counts, including 26,416 distinct subspaces whose profiles are evaluated. The source's 114 selected edges and common-block/outdegree constraints pass. An all-extensions mutation produces the explicit triangle H={0}, cosets 1,2,3; allowing three nonzero quotient lines produces 1 XOR 2 XOR 3=0. The Python reader rejects altered source bytes. The 21 two-line ordered cases checked by JavaScript supplement, rather than replace, the binary linear argument above.

Run `git hash-object FlagTable.lean` and `sha256sum FlagTable.lean`; verify the pinned values. Then `node verify_quotient.cjs FlagTable.lean > js_replay.json` and `python3 -I -B replay_quotient.py FlagTable.lean > py_replay.json`. Both wrappers were executed locally twice, using Python normal and optimized modes and Node separate launches. Outputs matched byte-for-byte within each implementation; all summary counts agree across implementations. JavaScript execution on exact connector-fetched source preceded the standalone replays. The first attempted manual base64 transfer failed digest validation; the final UTF-8 reconstruction matched the original Git blob exactly before any local computation. No source table is included in the package. These are ordinary exact computational certificates, not independent human review or a kernel proof.

## 5. Scope and release

The new proof is an independently structured alternative for the cyclic one-zero source lemma. It does not re-execute the rate, macro coefficient, price or physical-fiber calculations and does not change either frozen candidate (2.2297185, 2.2297192). Donahue's catalogue 2.2297163382* (PR #857, merged 2026-12-15 16:32:06Z) remains the current starred comparator as verified by the repository source; Qian's 2.229671139787 is unstarred. Both frozen targets remain numerically higher but conditional. Mixed-reader recovery, the full recursive physical theorem, whole-proof integration and contributor human verification are not closed by this result. No record submission or qualifying NSF increment, new native admission/receipt, Governor release, spending, or schedule change is claimed.
