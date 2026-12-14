# Homogeneous-count return blocks and exact mixed-ray tiling

Zach Sparks / falsIF.ai, mathematical derivation and exact local computation by GPT-6.2, 2026-12-14 UTC (December 13 Central). This is a scoped ordinary proof supplement to the existing capacity candidates, not a new lower-bound digit, independently verified theorem, full native receipt, Lean certification or Governor release. The earlier return-block enclosures, actual synchronization and source-dependent physical filling remain dependencies. No source tables or third-party code redistributed.

## 1. One common physical filling per length

Take the finite returning cone-record family from CONE_BLOCK_TRANSFER.md with n macros per block, dimension Dn=994n and 138n retained seven-dimensional slots. A record includes the admitted full path, active versus isolated choices, each isolated value and every scalar value. Its positive unnormalized mass is X^a Y^b, where a is the number of marked seven-slots and b is the number of active ordinary seven-slots. All records satisfy 9b<=718a and 6a<=137b. Concatenating any k such records preserves the fixed endpoint compatibility and the cone by additivity. The original path-injectivity and record recovery proof applies to the entire concatenation, not just its components.

Let W be the normalized mass of the original returning family, so that its unnormalized mass is f^(Dn)W, f=2.2292. Suppose the archived exact inequality gives W >= R (tau/f)^(Dn), with R>1. The k-fold concatenation has total unnormalized mass at least R^k tau^(Dnk). Partition the concatenated records by their two integer counts (A,B). Since A+B<=M=138nk, the number of possible pairs is at most T=(M+1)(M+2)/2. All records in a class have the same mass X^A Y^B; there are no extra weights because isolated/scalar values are now separate discrete labels. Choose one class H of maximum total mass, with C=|H|. By the finite pigeonhole inequality,

    C X^A Y^B >= R^k tau^(Dnk)/T.

The checked strict inequality R^k>T(101/100)^k proves C X^A Y^B > (101/100)^k tau^(Dnk).

Repeat ONLY members of this one homogeneous class, j times. Every complete record now has exactly jA marked and jB active ordinary coordinates. Choose a single physical cap of size >= c X^(jA)Y^(jB) on the canonical ordered list of these coordinates, using the cited physical filling theorem. For each record, put the marked and active ordinary slots in increasing physical position order separately and use the corresponding coordinate permutation of this one cap. The permutation is a linear bijection and preserves coordinatewise sums, so each filled record is a cap. The projected binary path witness and two-color exclusion force identical projected words in any zero-sum physical triple; injectivity of the projected path, scalar recovery and isolated-letter recovery force the same complete record. Inside that record the single permuted cap forces all points identical. Disjointness also follows by considering the triple (x,x,x) if a point were represented by distinct records. Thus

    r_3(Dnkj) >= C^j c X^(jA)Y^(jB).

Taking roots as j tends to infinity gives Lambda >= (C X^A Y^B)^(1/(Dnk)) > tau. There is no finite-cap-to-asymptotic shortcut: the physical theorem is invoked for the complete repeated records, and the uniform loss is incurred once per entire record. The class is existentially selected from an explicitly finite family; we did not enumerate its billions of coordinates or claim a literal finite cap witness. The proof eliminates a choice of a different cap for each record and replaces a varying-count union with a single canonical filling of one composition per length.

## 2. Weaker physical premise: exact multiples of one composition

In fact the preceding capacity argument needs only the following weaker physical statement: for each fixed integral pair (A,B) in the cone, there is an unbounded sequence of positive j for which the canonical physical filling size is >= c X^(jA)Y^(jB), with c>0 independent of j. The same product/count proof works along that subsequence. It does not need an all-length construction for all pairs, nor any bound on leftover physical slots.

Here is exact ray tiling for this weaker premise. Put Delta=137*718-9*6=98312, P=718A-9B, Q=137B-6A. Both P,Q are nonnegative. Direct multiplication gives

    137P+9Q = Delta A,
    6P+718Q = Delta B.

Fix any positive integer chain length d for which the four prior strict chain price comparisons give the required lower masses. Define q=Delta*d,

    rP=q/gcd(q,P), rQ=q/gcd(q,Q),
    h=lcm(rP,rQ).

For any j which is a positive multiple of h the numbers K=jP/q and L=jQ/q are nonnegative integers and

    jA=d(137K+9L), jB=d(6K+718L).

Consequently K disjoint first-ray chains and L disjoint second-ray chains of length d consume ALL actual marked and active ordinary positions exactly, with no remainder or fixed-unused physical leaf. The internal starting symbols are still fixed nonphysical inputs, and the three-child second-ray node retains its exact arities (183,183,183,182). Minimality of h: q divides jP precisely when rP divides j, because P/gcd(q,P) is coprime to rP; likewise for Q. Hence h is the least positive multiplier that makes both chain counts integral. The formula handles A=B=0, either ray boundary and all d>=1; gcd(q,0)=q. Also h divides q, so the universal choice j=q,2q,... would already suffice.

Apply the previously derived signed-sum forest recovery/expectation and physical fiber-lift argument to these exact mixed chains, with at most d+1 nonempty translate levels, and the same cited pointwise rate/fiber premises. No bounded-tail loss is now needed at the mixed-chain level. The lower scalar mass on the used physical leaves is >= L_z^(-(d+1)) p^(jA) q_price^(jB), where q_price is the old ordinary price and q=Delta*d above is the integer divisor, not that price. Restoring the type-wise physical masses produces c X^(jA)Y^(jB) with constant c independent of j. Inner fiber all-length estimates and source node/geometry facts remain substantive dependencies; this does not establish them. In particular the alternate source law is still a separate dependency. The new route narrows the required mixed physical theorem without weakening the ultimate capacity statement.

## 3. Exact finite certificates, no new optimization

Use the existing cone_block.json, SHA-256 9bad43f5609a465f6b6491a4235f280b2dda50d3860aa073fc6b3e2426f60710. For each archived row its certified rational R is mass_lower/scale (outward target normalization included in the earlier proof). The new checker verifies precisely

    (100*mass_lower)^k > T*(101*scale)^k.

No floating point, score search, new digit or new matrix entry. Both integer pow and explicit repeated squaring agree. At the selected power-of-two k, the previous smaller power of two fails the sufficient inequality. Controls also reject k=1 and R=1. All 16 archived rows, including alternative packed enclosures, pass: 32 positive evaluations and 32 mutation controls. These are same-actor checks, not independent external verification. The six source/seed routes, using the largest k across their evaluations, are:

| route / target | original n | sufficient k | enlarged block dimension |
|---|---:|---:|---:|
| original 2.2296877 | 16384 | 1024 | 16676552704 |
| original 2.2296884 | 32768 | 256 | 8338276352 |
| alternate 2.2293447 | 32768 | 1024 | 33353105408 |
| alternate 2.2296859 | 32768 | 256 | 8338276352 |
| alternate 2.2296864 (seed 2.2296859) | 65536 | 128 | 8338276352 |
| alternate 2.2296864 (source seed) | 65536 | 256 | 16676552704 |

These are dimensions of a combinatorial return-block class, **not dimensions of a constructed explicit finite cap witness**. No physical cap was enumerated. The exact tiling checker separately verifies 12,728 small cone/length scenarios, 127,280 bounded divisibility checks, 27 giant exact boundary/interior cases and 5 negative controls. The universal algebra and divisibility proof, not the sample tests, establish the tiling identity.

## 4. Reproduction and human-review route

- Source and mathematical context: [original PROOF.md](https://github.com/zpsparks2026/optimizationproblems/blob/aa382557e13a2f48d23f58506f32b92a5095700b/falsifai-research/c4a-cap-set/ab-two-hole/PROOF.md), [return-block transfer](https://github.com/zpsparks2026/optimizationproblems/blob/aa382557e13a2f48d23f58506f32b92a5095700b/falsifai-research/c4a-cap-set/ab-two-hole/CONE_BLOCK_TRANSFER.md), [explicit forest wiring](https://github.com/zpsparks2026/optimizationproblems/blob/aa382557e13a2f48d23f58506f32b92a5095700b/falsifai-research/c4a-cap-set/ab-two-hole/EXPLICIT_MIXED_RAY_WIRING.md), and Lu [arXiv:2611.30110v1](https://arxiv.org/html/2611.30110v1), Proposition 2.3(1), Lemma 5.1, Table 2, Proposition 5.2 and Theorem 1.1.
- The archived cone_block.json is an output of our own prior cone_block.py. To reconstruct it, follow that note and INTEGER_GRID_TRANSFER.md: recreate alternating_exact.json and alternate_node.json from their pinned source checkers, then run cone_block.py. The initial GitHub contents lookup for cone_block.json returned 404. This sprint used the archived JSON from the earlier reproducibility ZIP and verified its exact SHA-256; the own archived output has now been restored byte-identically on this public branch (Git blob 7a1f770f8296b293a1df142130a31d52100d2050), so the two new checkers can be run directly with it. The two output JSON files are also archived; a second BigInt implementation regenerated the homogeneous output byte-identically. Run python3 homogeneous_block.py and python3 ray_multiple.py with assertions enabled. No third-party code or data is redistributed.
- Executed checker SHA-256: homogeneous_block.py 988b95380eadecb4c8deff4c5723ec1469f5a55abd6e4c5e084dd2c2ab7b6cd9; ray_multiple.py 100d29cbd2ebb26dd389582a9074079bbd9e9e645c7c2727e23b9442999e7129. Output JSON SHA-256: homogeneous_block.json dce9cb9ebfe694ec65b78253c2f5062bbd1fe2458d7de47acab9734bdd21f351; ray_multiple.json cd634376eb7de396c3d7974c27fe2857a1eeea78dae52745b0f23793e4473450. Both standalone Python checkers executed successfully (about 1 second each).
- Human review should focus on the original primary first-round source-relative proof, which already exceeds the current starred catalogue comparator 2.22967738323. The first seed 2.229206468135 is strictly below Lu's Theorem 1.1. Verify the local row witness and complementary deletion proof, exact integer price and transfer inequalities, citation applicability, and source credits; the second round then uses the strict intermediate seed 2.229673076 below the first output. The direct ordinary route can rely on Lu's stated results as Qian's accepted contribution did, while independently compiling those results remains a higher-assurance task. The alternate route additionally depends on the reconstructed competing node law. Source credit: Linge, LaVerdi, DEGKM, deletfsi, Lu. 
- The original old 2.2296496060029718 candidate is overtaken; no new endpoint claimed. The current Tao catalogue still lists 2.22967738323* and verified 2.229671139787 (checked December 13 Central). Upstream [AI-use policy](https://github.com/teorth/optimizationproblems/blob/main/CONTRIBUTING.md#ai-use-policy) requires human verification of AI-provided references and information, not just authorization. No human verification was obtained or claimed. This supplement is a scoped public research note, not a catalogue submission, accepted record, asterisk removal or NSF record increment. Native source-matched independent admission and actual kernel execution still outstanding. No new spending or change to other workers' branches.
