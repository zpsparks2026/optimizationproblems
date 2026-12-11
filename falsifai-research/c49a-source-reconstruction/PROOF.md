# Improved three-sunflower-free capacity lower bound by local product replacements

Zach Sparks (falsIF.ai), 10 December 2026. Search and derivation developed with GPT-6.2; earlier independent finite replay by Claude, separate GPT-6.2 coordinator review and exact replay. This is a public computational proof for review, not a peer-reviewed paper, independently accepted record, complete Lean proof, or Governor release.

**Claim:** For the unrestricted three-distinct-set sunflower-free capacity C_49 as defined in [catalogue 49a](https://teorth.github.io/optimizationproblems/constants/49a.html),

$$ C_{49}>15678684781350837082/10^{19}=1.5678684781350837082.$$

The exact previous construction rate lies between 1.5678684360476304383 and 1.5678684360476304384; the exact new rate lies between 1.5678684781350837082 and 1.5678684781350837083. Thus the constructed growth-rate improvement exceeds 0.0000000420874532698. These enclosures concern the constructed rates, not upper bounds on C_49.

## Reproduction and source boundary

The 54-coordinate construction refines the pinned André Röhrig certificate, which itself credits Tilley and Canli. Obtain the original separately from [c49.json at commit 812a0aa62e5ca32d6c3d09efa98045dca0bc6489](https://raw.githubusercontent.com/AndreRoehrig/optimization-constants-certificates/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json), Git blob SHA-1 38bd6333b242a63ee301e3c09f71071bdb4c0308. The original source remains attributed and is **not redistributed here**; no license grant for it is asserted.

Run Node.js 18+:

~~~sh
node verify.cjs c49.json
~~~

The independently written verifier embeds an edit recipe consisting of 31 original label indices to remove, 30 newly found product combinations described by source-location references and 13 newly generated box triples. The other 47 half-boxes are referenced by location in the original rather than copied. Neither the baseline dictionary or product data, original source code, nor a derived full copy of the witness is included. All 30 product combinations are distinct and absent as products from the pinned baseline. Fetch the pinned original independently; the script checks its Git blob identity.

The coordinator executed the exact computational verification function on the pinned data on December 10, with the following complete results (the Node file-reading wrapper itself was not independently executed in this invocation):

| Test | Original | Improved |
| --- | ---: | ---: |
| Products | 459 | 458 |
| Within-half nonconstant box-label triples | 126034 | 126034 |
| Nonconstant sorted product-label triples | 16222131 | 16116562 |
| Left support hits | 164069 | 155711 |
| Simultaneous left/right support hits | 0 | 0 |
| Set cardinality | 30326677917 | 30326721422 |

All 114596 nonconstant dictionary triples and all 8000 dictionary existence relations were checked; all five exact finite amplification inequalities passed. An earlier independent exact replay and negative controls were also performed within the research workflow. This is exact local evidence; selected related arithmetic/lemma observations were obtained through native falsIF.ai, not a complete claim-specific native or kernel-certified proof. Full native validation and formal certification remain pending; no Governor scientific-release authorization is asserted.

## 1. Finite witness validity

Write IE(A,B,C) for equality of all three pairwise intersections, allowing repetitions. In bit coordinates this holds precisely when no coordinate has exactly two ones. Call a family strong when an IE triple is necessarily constant. In particular it has no sunflower of three distinct members.

Each half of the 54-coordinate block consists of seven core coordinates and two separate ten-coordinate pendant dictionaries. The two cores use disjoint copies of the K5 edge order 01,02,03,04,12,13,14,23,24,34. Keep the left mask positions 0,4,5,6,7,8,9 and the right positions 1,4,5,6,7,8,9, with independent port bits at positions 0 and 1 respectively. The checker enforces the corresponding core masks 1009 and 1010. Each box (k,u,v) consists of all choices of masks in dictionary u and dictionary v, with fixed core k. The two dictionaries occupy disjoint coordinates, so these choices and the core uniquely identify a half-member. Each product label denotes the Cartesian product of a left union of boxes and a right union of boxes, on disjoint coordinate sets.

IE factors on disjoint coordinate sets. Consequently three boxes admit an IE triple exactly when the three cores satisfy IE and both triples of dictionary indices admit IE triples. Similarly three product labels admit an IE triple exactly when the corresponding left and right half-unions each admit one. The two half-witnesses can be chosen independently since each label is a Cartesian product.

For a finite collection of strong families, if IE triples with labels not all equal are absent then their union is strong and the families are pairwise disjoint. To see disjointness, an element in two labels would give the constant triple on different labels. For strength, choose labels for any IE triple: they must all coincide, and then the triple is constant within that family. This includes triples with repeated labels. A Cartesian product of strong families on disjoint coordinates is itself strong by the coordinatewise IE property.

The verifier first checks the 20 dictionaries for strength by checking every sorted nonconstant triple of their mask indices. It computes the full ordered dictionary-existence table by direct enumeration. Each box is then strong. It checks every nonconstant sorted triple of box labels in each half-union; hence each half-union is strong and its boxes are disjoint. Each product is strong. Finally, every sorted nonconstant triple of product labels is checked for simultaneous left/right support. Because IE is symmetric these cover all label triples; equal labels were handled by product strength. Thus the constructed block is a disjoint union of strong products and is strong. The improved block is checked in its entirety, not merely inferred from a good baseline.

The disjointness also proves the count formula: each box has size |D_u| |D_v|, the port is fixed by the core, counts add in each half-union, multiply across halves, and add across product labels. The actual port count matrices in order 00,01,10,11 are

- Original: (4397940852,7212117527,7211947658,11504671880).
- Improved: (4397947596,7212127346,7211954490,11504691990).

The net cardinality gain is 43505.

## 2. Gluing and amplification

Take strong families F,G on disjoint coordinates. Select one port from each; keep pairs of sets with opposite port bits, delete both ports and unite the remaining coordinates. This resulting family is strong and the projection on compatible pairs is injective.

Indeed, for three compatible pairs with projected IE, the counts of ones at the deleted ports are m and 3-m. At least one of these differs from 2. Restoring that side's port preserves IE on that side, forcing equality of its three sets by strength. Their port bits are then equal, and the opposite port condition makes the other side's three port bits equal, so restoring its port also preserves IE and forces equality. The projected triple is constant. If two compatible pairs have the same projection, take the triple consisting of one pair twice and the other once: projected IE holds, and the same proof forces both original pairs equal. This proves injectivity.

Write the four improved counts as a,b,c,d. Prepending a block with its right port opposite the previous chain's left port changes the counts by

$$z_0=(a+b,c+d)^T,\quad z_{j+1}=Mz_j,\quad M=\begin{pmatrix}b&a\\d&c\end{pmatrix}.$$

There are 54+52j coordinates and S_j=(1,1)z_j sets; the gluing proof ensures these are actual sets, not just representations. The unused outer ports survive, so induction is valid.

The larger eigenvalue rho=(b+c+sqrt((b-c)^2+4ad))/2 exceeds b,c, and (a,rho-b)^T is a positive eigenvector. The positive initial vector lies between positive multiples of that eigenvector. Multiplication by the nonnegative matrix preserves these inequalities, hence S_j grows as rho^j up to positive constant factors. Taking (54+52j)-th roots gives constructed growth rate rho^(1/52). The sign of (x-by)(x-cy)-ad y^2 at x=q^52, y=D^52 determines the side of the larger root once x>by,cy; this polynomial is strictly increasing above the larger diagonal. The checker verifies both exact brackets at denominator D=10^19 by integer arithmetic.

Alternatively a finite strict bound is obtained by the following short integer induction, without computing an enormous family explicitly. Put q=15678684781350837082, D=10^19, x=q^52, y=D^52, w=(10^18,1617361854402083924)^T, H=86413016, L=3621444255944389421 and t=588895582570830835. The checker proves all five componentwise/scalar inequalities

$$Hz_0\ge w,\quad LyMw\ge(L+1)xw,\quad (L+t)(w_0+w_1)D^{54}>LHq^{54}.$$

By induction LH y^j z_j >= (L+j)x^j w: the initial inequality gives j=0; multiplying by yM and using the second inequality gives the next step because (L+j)(L+1)>=L(L+j+1). Summing at t and applying the final strict inequality gives D^(52t+54) S_t > q^(52t+54). This is a finite implicit strong family on 30622570293683203474 coordinates. Strong families have strong tensor powers by coordinatewise IE. Therefore f(k(52t+54)) >= S_t^k for every positive integer k, establishing C_49 >= S_t^(1/(52t+54)) > q/D. No unproved assumption of unrestricted product closure is used.

## Attribution and status

The block format and original source are credited to Röhrig, Tilley and Canli; the K5 and Z11 constructions are attributed to the original contributors recorded under [Cla2026] in the catalogue. The gluing method is from Deuber–Erdős–Gunderson–Kostochka–Meyer (1997); the transfer-count approach is credited to [IRSI2026]. See the full historical references on [catalogue 49a](https://teorth.github.io/optimizationproblems/constants/49a.html). The new contribution is the specific local product replacement recipe, independent exact checking and the complete derivation above. The catalogue as inspected on December 10 listed the earlier starred Röhrig lower bound 1.567868436047630; no stronger same-scope pending 49a submission was located in the targeted search. This is a provisional improvement over that identified comparator, not a universal priority assertion. Full external review and native/kernel verification remain open.
