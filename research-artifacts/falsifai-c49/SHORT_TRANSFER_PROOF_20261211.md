# C49: short reviewer proof of the transfer (11 December 2026 Central)

Zach Sparks (falsIF.ai), assisted by GPT-6.2. Supplement to the already merged [catalogue PR #680](https://github.com/teorth/optimizationproblems/pull/680), not a new bound, a new submission, or an independent review of our own work. This supplies a short proof of the gluing step explicitly outside the programmatic scope of [Arhan Canli's independent exact replay](https://github.com/teorth/optimizationproblems/pull/680#issuecomment-7636072179). It credits the original gluing construction to Deuber, Erdős, Gunderson, Kostochka and Meyer, *Intersection Statements for Systems of Sets*, JCTA 79 (1997), 118–132, [Lemma 4.4, printed p.129](https://kostochk.web.illinois.edu/docs/old/jcta97degm.pdf#page=12), DOI 10.1006/jcta.1997.2778.

## One seam, then induction

Let F and G be antichains with no three distinct members forming a sunflower, on disjoint grounds X,Y. Choose ports p in X and r in Y. Form H by taking pairs (A,B) in F×G whose port membership bits are complementary and deleting p,r from A∪B.

In either family, an intersection-equal triple must be constant, even if repetitions are allowed: if two coincide, their common set is contained in the third, so the antichain property forces equality; if all are distinct, it would be a sunflower.

For two projected outputs with the first contained in the second, each surviving coordinate has an ordered bit pair (first ≤ second). Of the two complementary deleted bit pairs, at least one is ordered (only (1,0) is unordered). Restoring that port therefore gives containment in one original family. Its antichain property forces equality, so its port bits are constant across the two outputs. The complementary port bits on the other side are also constant; restoring that port gives containment there, hence equality there too. Thus projected containment implies equality of the original pairs. This proves both injectivity and the antichain property.

For three projected outputs with equal pairwise intersections, the bit pattern at each surviving coordinate has a number of ones other than two. Of the complementary deleted triples, at least one has a number of ones other than two, since their weights sum to three. Restoring that port gives an intersection-equal triple in one original family, hence a constant triple by the first paragraph. The complementary port is then also constant; restoring it gives a constant triple in the other family as well. Thus no three distinct projected outputs can form a sunflower.

The proof applies to arbitrary antichains, not just uniform ones. Inductively glue a fresh copy of the 54-point base family to the exposed end of an open chain, deleting exactly two distinct ports each time. The chain family is an antichain and sunflower-free, with 52k+2 coordinates for k blocks. Injection at each seam shows that every compatible sequence of original blocks is counted exactly once. No assertion is made for a cyclic chain.

## Exact rate from the independently replayed counts

The public source-linked base certificate is at [299d5c0](https://github.com/zpsparks2026/optimizationproblems/tree/299d5c0aa9937e8c3c4b5fce71db942a59e25c5f/research-artifacts/falsifai-c49). Canli's replay reports the following port counts, in order 00,01,10,11: a=4397947596, b=7212127346, c=7211954490, d=11504691990, totaling 30326721422. It independently checks the antichain and sunflower-free hypotheses. We do not copy the inherited source family.

The count vector by left bit for k blocks is v_k, with v_1=(a+b,c+d). Prepending a block with left bit i and right bit j forces the old left bit to be 1-j, so v_(k+1)=M v_k for M=[[b,a],[d,c]]. All entries are positive. The larger eigenvalue λ of M has a positive eigenvector w=(a,λ-b), since λ>b and (λ-b)(λ-c)=ad. For some ε>0, v_1≥εw coordinatewise. By nonnegativity of M, v_k≥ελ^(k-1)w. The unrestricted limsup of the maximum sunflower-free family size to the reciprocal ground-set size is therefore at least λ^(1/52), by restricting to n=52k+2. No assumption that the limit exists is needed.

Let q=1.5678684781350837082, P=(7839342390675418541)^52, Q=(5000000000000000000)^52, so q^52=P/Q. The following exact integer check is sufficient:

```python
a,b,c,d = 4397947596,7212127346,7211954490,11504691990
P,Q = 7839342390675418541**52,5000000000000000000**52
assert a+b+c+d == 30326721422
assert (P-b*Q)*(P-c*Q)-a*d*Q*Q < 0
```

A negative characteristic polynomial at P/Q places it strictly between the two real eigenvalues (the discriminant is positive since ad>0), hence q^52<λ. Consequently C49>q. The exact sign check above passed author-side in Python; the signed decimal integer has SHA-256 82d8a4be635af970d3d72f559d32f997a6fc30e645e7725c07668a64950a075e. The negative integer's magnitude has 1947 decimal digits. This is a short reproducible arithmetic cross-check, not a new independent replay of the witness.

## Scope and attribution

This note gives a self-contained conventional transfer argument conditional only on the base hypotheses already checked by the published computational verifiers, and connects the exact independent reported port counts to the existing bound. See also the [longer author-side transfer review and fixed-point checker](https://github.com/zpsparks2026/optimizationproblems/tree/7b0ceddc680bd1500bdc5ff833783506e2e83878/research-artifacts/falsifai-c49). The independent replay is by Arhan Canli (Claude assistance disclosed there); the present note is by the original claimant with GPT-6.2 assistance. It is not independent formal certification. Full native falsIF.ai/Lean verification and Governor disposition are not claimed, and the catalogue asterisk must remain until the maintainer decides otherwise. No new witness, record, or inherited data redistribution.
