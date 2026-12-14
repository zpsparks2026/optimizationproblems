# Independent ordinary proof of the alternate all-nonzero node acceptance bound

Zach Sparks / falsIF.ai. Derivation and exact checker by GPT-6.2, 2026-12-14 UTC (December 13 US Central). This supplement verifies one input inequality of the alternate A/B two-hole capacity candidate, not a new capacity bound, independent human review, kernel result or native falsIF.ai receipt. Attribution: Lu's grouped-node framework (arXiv:2611.30110v1, Lemma 5.1); deletfsi's v2 node coloring and matching, pinned commit 31f13067357a8e237af064b931f5fd94bdba61dc. No third-party source code or matching data are reproduced.

## 1. Exact probability from subspace graphs

Fix arity n, a word with all coordinates nonzero, and independently uniform input sign flips. The set X of its positive signed coordinates is uniform among all subsets of {1,...,n}. Independently choose a uniform invertible binary n-by-n matrix G. Conditional on X of cardinality k, its corresponding columns span a uniformly random k-dimensional binary subspace W: the action of GL(n,2) is transitive on such subspaces, with equally many preimages. Under the pinned source definition of nodeColor, this signed word is accepted with output zero precisely when 3 <= k <= n-3 and the first k coordinate rows are the pivot rows of W. The latter is equivalent to the first-coordinate-block projection W -> F2^k being an isomorphism (the source's pivotRows_eq_prefixSet_iff). Thus an accepted W is exactly a graph {(u,Tu):u in F2^k} of a linear map T:F2^k -> F2^(n-k). There are 2^(k(n-k)) such graphs, each different.

Count all k-subspaces by counting ordered independent k-tuples, then dividing by the number of ordered bases of one such subspace:

    G(n,k) = product_{j=0}^{k-1}(2^n-2^j)/(2^k-2^j).

Define P_0=1, P_m=product_{j=1}^m(1-2^-j). The conditional probability of the graph condition equals

    g(n,k)=2^(k(n-k))/G(n,k)
          =P_k P_(n-k)/P_n.

This identity holds for k=0,n as well, though the source excludes those layers. It is symmetric in k and n-k. The exact unconditional acceptance probability on a fixed all-nonzero word, using the signed distribution, is

    B(n)=2^-n sum_{k=3}^{n-3} binom(n,k) g(n,k).

No assumptions about the one-zero matching enter this counting identity. The definition of accepted zero outputs is unchanged by the v2 matching, and the signs are the SAME per-node input signs used in the recovery rule, not an unrelated distribution.

## 2. Uniform bound without an infinite-product evaluation

For all k<=n, g(n,k)>=P_k because P_(n-k)>=P_n. If k<=30 then P_k>=P_30. Otherwise the product of the remaining factors is >=1-sum_{j=31}^k 2^-j >=1-2^-30, by finite product induction. Thus g(n,k)>=P_30(1-2^-30) for every k.

The probability of an excluded layer for n>=144 is exactly 2(1+n+binom(n,2))/2^n, at most 2(1+n+n^2)/2^n. The latter decreases for n>=2, since 1+(n+1)+(n+1)^2 <= 2(1+n+n^2) for n>=2. At n=144 it is strictly below 10^-8. The finite rational inequality

    P_30(1-2^-30)(1-10^-8) > 288788/10^6

is verified by integer multiplication, giving B(n)>288788/10^6 for all n>=144. This is the exact conservative value already used by the alternate certificate. This proof supplies the probability bound from the pinned zero-acceptance rule directly, not from its source acceptance theorem or a numerical fit. It does not independently prove the pinned node's equal-sum recovery or one-zero acceptance.

## 3. Independent finite controls

The checker computes a separate exact directed enclosure of B(n) by floor/ceiling products on scale 2^128. For each product P_m, the previous interval is multiplied by (2^m-1)/2^m with outward rounding. For g(n,k), use the product of the two lower numerators divided by the upper denominator, rounding down, and vice versa for the upper bound. Binomial coefficients are exact integers. All five arities n=144,182,183,252,641 have B(n) in the same displayed interval

    [0.288788095086602421, 0.288788095086602422].

These are rounded probability bounds, not new capacity digits. Independently enumerate ordered independent column tuples for 18 small (n,k) cases, 264338 tuples in total, checking the first k-row rank test against the graph count. Controls excluding every central layer produce zero; an attempted B>=0.288789 is rejected for each of the five actual arities. These tests corroborate, but are not the justification for, the universal formula.

Run `node all_nonzero_audit.js` (Node 22, standard library only). The executed standalone checker SHA-256 is 19400bb0bf0cd4bdba9f7a7f678105c81228eaa509f8ea0468fa419fe4f1fcc6, Git blob d9e79fa4b3c3c29ff8e9a4ce503e5fb94e92d0bc. The standalone JSON SHA-256 is 40c8cef7cbf425ef9f7626b92726f89a9e6b2ce890cc49bee03f9587c661d1e5. Local run 0.41 s, exit 0, peak RSS 32368 KiB.

## 4. Scope and pinned source bindings

Source: https://github.com/deletfsi/cap-set-growth-constant/tree/31f13067357a8e237af064b931f5fd94bdba61dc/versions/v2/CapSetLowerBound . Files checked in place:
- NodeColorAndMixed.lean, blob 51626cfdd918fd0d50ca0f4a7a8eec463d0fa13c, zero-output rule and equivalence nodeColor_some_zero_iff.
- SchurPivotAndQPoch.lean, blob ae1723ee2b86f76349202941934611000c16b34d, contiguous-pivot criterion and prior count.
- NodeRecoveryAndAllNZ.lean, blob 0828ecfa96f4ad529abac3c530826d4e5bd58e59, recovery and old conservative B.
- SignedFlipAndType1.lean, blob a53892b263a5e3529d75a7ecf3f3be71757fd429, signed configuration and recovery uses signed sums.
- PreAcceptSoundAndEta.lean, blob e128a197a6be455943ab6b23b5ad6aff75ef07da, one-zero theorem for every n>=144 and fixed word.

The all-nonzero result here agrees with the source rate and does not prove novelty; the source itself already supplies a formal count. The remaining alternate dependencies are the same source coloring's recovery and eta theorem, the physical alphabet and forest transfer, and the A/B synchronization/walk and exact weighted mass certificate. The original 2.2296884 candidate and weaker 2.2296864 alternative remain unchanged. The catalogue lists 2.22967738323* as of December 13 Central. Human verification is required under the upstream contribution policy; no new claim of catalogue submission or independent admission/verification. Native validation remains pending; no new compute resources, schedule, release or NSF count changes.
