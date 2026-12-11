# Corrected mixed-ray weighted mass interface — 2026-12-11

Zach Sparks / falsIF.ai, GPT-6.2 assistance. Conditional ordinary proof supplement. No independent human verification, native receipt, kernel certification or catalogue record. Builds on Lu arXiv:2611.30110v1 Lemma 5.1 and §5.3, Linge's 33-step synchronizer and the frozen-ray/pooled-layer corrections. No source dataset republished.

## Exact original-sample mass

For an independent subtree, write (N,Z,Q) for its integer numerator of nonzero output mass, numerator of zero output mass, and positive common denominator, all referred to the ORIGINAL sample space (not conditioned on acceptance). For an independent input list, count zero-free words and exactly-one-zero words by truncating the polynomial product of (N+ZT) at degree 1. Combining two sublists gives (N1 N2, Z1 N2 + N1 Z2, Q1 Q2). This remains valid when some N are zero. A common node coloring with uniform independent input signs, as in Lu Lemma 5.1, then gives lower mass numerators (e Z, f N) over Q R for e/R=eta, f/R=B. This is a lower bound, not an equality for the actual coloring's acceptance. No separate coloring is chosen for each word. The integer lower operation is monotone under positive-denominator componentwise rational inequalities.

The frozen wire construction uses one bottom node per step, not the older 137/6 or 9/718 layouts. The marked/ordinary fresh counts (u,v) on the bottom and (s,t) on the main node are respectively (138,6),(135,7) for arity 144 and (6,176),(3,177) for arity 182. The main input order is bottom output, previous main output (or a fixed nonzero virtual seed), then the fresh marked and ordinary leaves. The physical leaf coordinates are all distinct by the earlier explicit slot chart. For each bottom and main input list, tensor the individual original-sample triples in exactly that order. Different physical fresh positions and previous subtrees use disjoint independent random choices; grouping them by identical leaf weight does not identify their physical coordinates.

Let U,V,Q0 be the rate-transformed bottom triple, and let P,S,Q1 be the fresh-only main triple. For preceding main masses (n,z,q), the next lower triple is exactly

(e[(VP+US)n + UPz], fUPn, R Q0 Q1 q).

Here e and f are the same node arity's rational floors. This formula follows by enumerating the three disjoint ways to have one zero: bottom, preceding root or exactly one fresh leaf. The all-nonzero count is UPn. This gives a homogeneous linear 2x2 matrix in numerator pairs and a multiplicative denominator. At depth zero the fixed virtual seed has triple (1,0,1), not a physical leaf and not a two-choice sign weight. Induction gives the matrix power at arbitrary depth, with all unused/rejected samples retained in the denominator. For a forest of distinct chains the raw root masses multiply before common translations; this factorization is not asserted after filtering.

## Exact connection to the frozen price formula

Normalize the two fresh types to nonzero mass 1 and zero weights x,y. Set t0=u x+v y, t1=s x+t y, beta=z_seed/3. The raw matrix (without translates) is

[[eta(eta t0 t1+B), eta^2 t0],
 [B eta t0, 0]].

All its entries are nonnegative, so the local lower bounds can be substituted repeatedly. There are exactly two nodes per step; after applying the joint layer translate factor, the matrix for weighted growth is beta^2 times this raw matrix. Equivalently set U0=beta eta t0, R0=B/(eta t0) (when t0>0); then it is U0 times the main-node matrix beta [[eta(t1+R0),eta],[B,0]]. This equality is entrywise, and uses both factors of beta exactly once. It proves the interface to the four strict prices already checked in minimal-certificate.cjs; it does not rerun or increase those prices. The separate finite loss for cA+cB chains of fixed length D is L^-(D+1), not per-chain L^-D and not one L per node. This follows from the previous pooled layer theorem conditional on raw maps and each word. The nonzero fixed leftovers cost only the previously bounded constant.

For each raw sample the acceptance mechanism must still produce a genuine scalar cap by shared translate/equal-sum recovery. The sample average is then an average over weighted sets of distinct physical words (not counted histories). Only after this step does the earlier physical fiber lift give actual cap cardinalities. Thus this supplement closes the corrected graph-to-matrix lower-mass algebra conditional on the actual common flag law and independent sample realization; it does not discharge all six hphys.

## Real-host diagnostic and limitations

Run node frozen-mass.cjs (Node v22.16.0). The independent ordered tensor DP agrees exactly with the closed binomial blocks, direct matrix step and matrix powers at both literal arities; nonunit denominators, zero masses and asymmetric previous roots included. A separately cleared-denominator normalized matrix check verifies the price interface. Five adversarial changes per ray (wrong marked count at bottom/main, changed B floor, nonzero virtual seed polluted with zero weight, extra beta) are detected. 160 block, 80 step, 320 depth, 80 normalized comparisons and 10 mutation controls passed. These are finite algebra regressions, not tests of the actual flag probabilities or a proof of universal recovery. Source Git blob c426fc152731a1eb7d18bde4004da35cfb60a56f, SHA256 e292291632e1bc44dda5cfe1c9d4e8c519e5c63416b6e1142b7c4959a72408b0; output blob e8f186154e1da6b730ba1aaebc72041b1752cfe2, SHA256 3b6425411bed509d375237356d384ff71cbdf46f2811299726e0da3109b41d45. The two Lean drafts bind ScaledForestMass and actual corrected ray port order and expose the precise source mask-law premises; they are uncompiled. The older 86-module bundle contains incompatible old graph-dependent modules: do not replace ActualForestRecovery globally and pretend the old downstream proof compiles.

Both 2.2296496060029718 and 2.229649606000 remain conditional candidates, with no catalogue record submission. Independent human contributor verification, exact source-law review and native admission remain outstanding. Full Lean is not a blanket initial publication gate.
