# A 53-point shortening of the 54-point sunflower-free construction

Zach Sparks (falsIF.ai), 12 December 2026.

**Strict lower bound (author-side exact computational proof):** C49 > **1.5679965224768030008**. The exact growth rate of this particular chain lies strictly between 1.5679965224768030008 and 1.5679965224768030009. The result strengthens our 10 December construction and the 1.5678696358162856844 value listed in the catalogue at the time of preparation. It is **not claimed as the strongest known or submitted bound**: on 12 December the stronger G. Du construction and Fultz's [open PR #758](https://github.com/teorth/optimizationproblems/pull/758) reported bounds above 1.5704. This package is a reproducible construction improvement in the earlier lineage, not an assertion of priority over those results.

## Witness and exact transfer

Obtain the original [Röhrig source](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json), Git blob 38bd6333b242a63ee301e3c09f71071bdb4c0308. Reconstruct the [Sparks 54-point family](https://github.com/zpsparks2026/optimizationproblems/tree/299d5c0aa9937e8c3c4b5fce71db942a59e25c5f/research-artifacts/falsifai-c49) from the pinned source and our 31-deletion/30-insertion delta. The parent checker verifies the entire 458-product family, including 127190 within-half triples, 104653 product pairs and 16116562 nonconstant unordered product-label triples. No inherited dictionary, masks or products are redistributed here.

In the right seven-coordinate core (bit positions 1,4,5,6,7,8,9), retain precisely those members having original bit 7 equal to 1, then erase this fixed coordinate. Use right-core bits 4 and 6 as the two distinct ports. No other coordinate or member is changed. If three shortened members have equal pairwise intersections, restoring the common fixed coordinate gives equal pairwise intersections in the original family; hence all three coincide. The same restoration proves the antichain property and injectivity of shortening. Thus the new 53-point family has the strong property that every intersection-equal triple, repetitions allowed, is constant.

Because the parent products and boxes are disjoint, count by summing cardinalities of the right boxes with bit 7 set, partitioned by their bits 4 and 6, times the left half cardinality of each product. The four counts in order 00,01,10,11 are (a,b,c,d)=(2964634304,4945754090,4945790419,6032870878); total 18889049691. The discarded family has 11437671731 members. These values are recomputed directly from the public pinned source; the complete parent checker is rerun as a prerequisite.

The opposite-port join of two strong families is strong and injective: for an intersection-equal triple of projected pairs, the two deleted port-bit triples are complementary, so at least one has no exactly-two-ones pattern. Restore that port: the three local sets are equal by strength. The complementary port bits are then constant, so restoring them proves equality on the other side. This applies also to repeated projected members, proving injectivity, and implies the antichain property (a containment pair would give a nonconstant repeated triple). Iteration therefore constructs a strong family on 51k+2 points of cardinality (1,1) M^(k-1) v, where M=[[b,a],[d,c]] and v=(a+b,c+d)^T. Cartesian powers of a strong family remain strong on disjoint coordinates, so a finite family of cardinality exceeding q^n gives C49>q for the unrestricted limsup definition.

For q=15679965224768030008/10^19 and S=10^90, start H=floor(S M/q^51) entrywise and replace H with floor(H^2/S) entrywise 59 times. All entries are nonnegative, hence H/S is entrywise no larger than (M/q^51)^(2^59). The exact integer check gives (1,1)Hv>S q^53. The chain at k=2^59+1 thus has more than q^(51k+2) members, proving the strict bound. The exact characteristic polynomial (t-b)(t-c)-ad is negative at t=q^51 and positive at t=(q+10^-19)^51, both above the diagonal entries; this brackets the Perron rate. No floating-point decision is used.

## Reproduce

Clone this evidence branch (which contains the pinned prior package as its sibling directory), obtain the original data from its author, and run Node.js:

```sh
git clone --branch falsifai-c49-shortening-evidence-20261212 https://github.com/zpsparks2026/optimizationproblems.git
cd optimizationproblems
curl -fL https://raw.githubusercontent.com/AndreRoehrig/optimization-constants-certificates/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json -o base-c49.json
node research-artifacts/falsifai-c49-shortening/verify.cjs base-c49.json
```

The CLI pins the parent delta and verifier as well as the original input. The exact mathematical functions (including the parent exhaustive checker, all new arithmetic and six negative controls) were executed author-side; the standalone filesystem CLI wrapper was not separately run in this invocation. The full output is in results.json. The earlier 54-point parent's scoped native evidence does not certify this new 53-point theorem. This is an ordinary computational proof by Zach Sparks/falsIF.ai with GPT-6.2 assistance; it is not a Governor release, end-to-end native/kernel verification, independent third-party review or an asterisk-clearance request. Full native integration/certification remains pending.

Attribution: the original Tilley–Canli–Röhrig join lineage, Deuber–Erdős–Gunderson–Kostochka–Meyer gluing method and the earlier Sparks delta are credited. No novelty claim about shortening as a general mathematical operation is made.
