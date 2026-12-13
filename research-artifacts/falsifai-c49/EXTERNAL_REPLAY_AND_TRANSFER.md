# C49 — external replay and short chain-to-capacity supplement
Zach Sparks, falsIF.ai. December 12, 2026 (Central). GPT-6.2 assisted author-side mathematical review and exact arithmetic. This supplements the already catalogued historical bound in PR #680; it does not claim a new record or a new independent reviewer.

## External evidence and exact scope

Arhan Canli's [December 11 independent replay](https://github.com/teorth/optimizationproblems/pull/680#issuecomment-7636072179) and [pinned result and runnable code](https://github.com/arhancanli/quantavane-replays/tree/ebbc8f7b955e5d0c7fef34d8a4b701cca9161113/c49p680) verify the 458-product finite family, all 105,111 product pairs with repetition and all 16,117,020 product triples with repetition, with zero violations. Two separately written programs agree on the four port counts (a,b,c,d)=(4397947596,7212127346,7211954490,11504691990) in order 00,01,10,11. The total is 30,326,721,422; three mutations were refused by both. His team did not read or run our original verifier; Claude assistance is disclosed. The two programs are one external reviewer's evidence, not two independent external parties. His exact arithmetic also confirms the Perron growth rate is strictly above 1.5678684781350837082. The review explicitly excludes computational verification of the gluing-to-capacity step.

## Short complete ordinary transfer argument

For a family F write P(F) for the conjunction of antichain and absence of three distinct sets with equal pairwise intersections (IE). If an IE triple has exactly two equal sets X,X,Y, then X intersect Y=X, so X is contained in Y. By the antichain assumption X=Y. Consequently P(F) implies that every IE triple in F is constant.

Take two such families F,G on disjoint finite ground sets X,Y with distinguished ports p,q respectively. Form a join J by retaining pairs (A,B) for which 1_{p in A}+1_{q in B}=1 and projecting out p,q. For two retained pairs whose projections satisfy inclusion, the two left port bits are ordered in at least one direction consistent with projected inclusion: either the first left bit is at most the second, or the first right bit is at most the second. Restore that port. Full inclusion on its side forces equality by the antichain property. The other side's port bits then agree, so its projected inclusion implies full inclusion and equality. Hence J is an antichain and the projection is injective on retained pairs.

For three projected pairs with IE, in a single coordinate IE is exactly the condition that the triple of bits does not have Hamming weight two. The two port triples are coordinatewise complements. At least one has weight other than two (the weights sum to three). Restore that port: the three original sets on its side satisfy IE, so all three equal by the preceding observation. The three port bits on the other side now all agree. Restore that port too, obtaining IE on the other side and hence three equal original sets. The projected triple is constant. This proves P(J). It also shows why dropping the opposite-bit requirement is not a valid replacement.

With disjoint 54-point copies, repeat this construction using the surviving outer ports. Let v_k give counts according to the remaining left port bit, in order 0,1, for a k-block chain. For one block v_1=(a+b,c+d)^T. Prepend a block: when its left bit is 0, right bit 1 joins the old left bit 0 in b ways, and right bit 0 joins old left bit 1 in a ways. For left bit 1 the counts are d and c. Hence v_{k+1}=M v_k with M=[[b,a],[d,c]]. Injectivity proves exact count 1^T M^(k-1)v_1. Every added block loses two ports, so the ground size is 52k+2. This is an ordinary derivation of the standard opposite-port gluing method of Deuber–Erdős–Gunderson–Kostochka–Meyer (1997, DOI 10.1006/jcta.1997.2778), not a novelty claim.

Cartesian products of P-families on disjoint ground sets again have P: inclusion and IE restrict to each coordinate block, forcing equality there. For every finite chain of size N on m points, its r-fold products have N^r sets on rm points. The definition C49=limsup f(n)^(1/n) thus implies C49 >= N^(1/m), without needing an assumption about a finite cutoff or the existence of the full limit.

## Exact finite-depth arithmetic

Let Q=15678684781350837082/10^19 and S=10^90. Set H=floor(S M/Q^52) entrywise, then replace H by floor(H^2/S) 59 times. Since all matrices are entrywise nonnegative, induction proves H/S <= (M/Q^52)^(2^59) entrywise. For the exact port counts above the supplied short checker verifies
(1^T H v_1) (10^19)^54 > S (15678684781350837082)^54.
Multiplying by Q^(52*2^59) gives N>Q^(52k+2) for k=2^59+1. Together with the product argument this proves C49>Q. Separately the characteristic polynomial gives the original strict Perron bracket Q<rho(M)^(1/52)<Q+10^-19. No step requires enumerating the giant chain.

The supplement's finite arithmetic and port truth-table checks are author-side only. They neither rerun Canli's full family checker nor certify a Lean theorem, a native receipt, Governor release or new external confirmation. Retain the asterisk until the maintainer determines qualifying scope. The existing catalogue lead has been superseded; this is verification of a historical contribution.

Run node transfer-review.cjs (Node.js BigInt, no dependencies). All inputs are the externally reported port counts; the complete external data-based replay is separately linked above.
