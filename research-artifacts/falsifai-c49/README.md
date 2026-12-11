# A strict improved lower bound for three-sunflower-free capacity (C49)

Zach Sparks (falsIF.ai), 10 December 2026.

**Claim (computational proof; independently unrefereed):** C49 > 1.5678684781350837082. This is a lower bound, not the exact value of C49. It improves the previous catalogue-listed provisional bound >1.567868436047630 of André Röhrig. The finite 54-point family has 30,326,721,422 members, 43,505 more than Röhrig's 30,326,677,917.

## Sources and reproducibility

This is an extension of the Tilley–Canli–Röhrig 54-point construction (ultimately using the opposite-port gluing method of Deuber, Erdős, Gunderson, Kostochka and Meyer). Credit the original construction and data to those authors. The original 459-product certificate is independently obtained from [Röhrig's pinned source](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json). We do not republish the inherited source file, dictionary, or retained products. Our new contribution is the 31 zero-based product deletions and 30 newly selected singleton-box products in `delta.json`, the verifier and the exact finite growth calculation below. The resulting 458 products are reconstructed from the pinned original plus this delta.

Use Node.js (BigInt support, standard library only). Download the original file from its author:
```sh
curl -fL https://raw.githubusercontent.com/AndreRoehrig/optimization-constants-certificates/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json -o base-c49.json
node verify.cjs base-c49.json
```
The CLI verifies the original raw Git blob SHA-1 before reconstruction. `results.json` records the mathematical checker executed on the retrieved pinned input, including deliberately corrupted candidate controls. The CLI wrapper itself was not executed in that JavaScript sandbox; independent reproduction via the command above is invited.

## Compressed finite certificate

Each of the 54 coordinates belongs to one of two disjoint 27-coordinate halves. Each half consists of a seven-coordinate core (left core bits 0,4,5,6,7,8,9; right core bits 1,4,5,6,7,8,9) and two disjoint ten-coordinate pendant blocks. A box [m,i,j] fixes the core mask m and uses any mask in pendant family D[i] and any in D[j]. A half is a union of boxes, and each product is the Cartesian product of a left half and a right half. The outer union consists of 458 products. Left bit 0 and right bit 1 are the ports.

For masks x,y,z, write IE(x,y,z) when their three pairwise intersections agree. This holds coordinatewise precisely when the three bits do not have exactly two ones. For fixed x,y all completions z are (x AND y) union any subset of the complement of (x OR y). Therefore the checker exhaustively computes for every pendant type pair the set of third types admitting an IE triple, and computes existence of containment and strict containment. It separately rejects every strict containment and every nonconstant IE triple within each individual pendant family. No floating point arithmetic enters these Boolean relations.

For boxes on disjoint core/pendant coordinates, containment and IE existence factor into the three corresponding component conditions. Within each half, distinct box labels admit neither containment direction and no IE triple involving at least two labels. All-equal box-label triples reduce to the individual pendant checks. Thus each half union is disjoint, an antichain, and admits only constant IE triples. The same factorization applies to left/right halves of each product. Across distinct product labels the checker rejects containment in either direction, and rejects IE existence for every unordered label triple with at least two distinct labels, including repetitions of one label. The all-equal label triples are handled by the already verified halves. These checks are exhaustive, not sampling. This proves the represented 54-point family is an antichain and has no nonconstant IE triple. In particular it has no three distinct sets forming a sunflower. Pair/triple checks do not rely on any unverified cache or on validity of the original family's certificate.

Disjointness permits exact counts by summing products of the pendant cardinalities, partitioned by port bits. In order 00,01,10,11 the counts are
(a,b,c,d) = (4397947596,7212127346,7211954490,11504691990).
Their sum is 30326721422. The checker visits 127190 within-half label triples, 104653 distinct product pairs and 16116562 nonconstant product-label triples.

## Transfer and strict finite inequality

Let F and G be antichains on disjoint ground sets admitting only constant IE triples. Glue them at one port each by retaining pairs with opposite port bits and deleting the two ports. If two projected unions are comparable, projected containment holds in both sides. At least one side has its first original port bit at most its second, since opposite bits are paired. Restoring that side's port gives full containment; its antichain property forces equality including the port bit. The other side now has equal original port bits too, so restoring its port also gives equality. Consequently the join is an antichain and projection is injective.

For three projected unions satisfying IE, at least one side's three port bits do not have exactly two ones (the two sides have complementary bits). Restoring that side's port preserves IE, so the three sets on that side coincide, including the port bits. The complementary port bits on the other side coincide; restoring them preserves IE on that side too. All three sets there coincide. Thus the join admits only constant IE triples. Cartesian powers also preserve this property coordinatewise.

Prepend copies of the block, joining opposite bits. The initial vector is v=(a+b,c+d)^T, and the exact transfer matrix is M=[[b,a],[d,c]]. A chain of k blocks has 52k+2 coordinates and exactly 1^T M^(k-1)v members, by injectivity of every join.

Put q=15678684781350837082, D=10^19, S=10^90, and initialize H=floor(S M D^52/q^52) entrywise. Repeat H <- floor(H^2/S) entrywise 59 times. All entries are nonnegative. By induction H/S is entrywise at most (M/(q/D)^52)^(2^59). The checker verifies exactly that
(1^T H v) D^54 > S q^54.
Hence for k=2^59+1=576460752303423489 the chain size is strictly greater than (q/D)^(52k+2). Its Cartesian powers are sunflower-free, giving the claimed strict lower bound for the unrestricted limsup capacity. The checker also brackets the Perron rate rho(M)^(1/52) strictly between 1.5678684781350837082 and 1.5678684781350837083 by evaluating the characteristic polynomial on exact rational powers, above both diagonal entries. This bracket concerns this construction, not an upper bound on C49.

## Verification and attribution

This report is an author-supplied computational proof, with the exhaustive mathematical checker and exact arithmetic executed before publication. Research used falsIF.ai with GPT-6.2 (candidate search, proof and computational checking) and Claude Opus 5.5 (independent implementation/review and formalization assistance). Prior internal native falsIF.ai Lean/Nanoda validation of 14 component cases succeeded; that scoped observation explicitly did not authorize scientific release or certify the final capacity theorem. The present public release is a separately disclosed, owner-authorized ordinary computational proof, not a claim of Governor release or of end-to-end native/Lean certification. Full kernel formalization is ongoing. No independent third-party verification or refereeing is claimed; retain the catalogue asterisk pending qualifying external verification.
