# Direct finite cap construction: two-hole trace with Gu's printed prices

15 December 2026. Zach Sparks / falsIF.ai; mathematical derivation, exact computation and manuscript assistance by GPT-6.2. **Public research proof candidate, not a catalogue submission, human verification, independent native admission, kernel certificate, or Governor release.** The frozen targets are unchanged: 2.2297185 and 2.2297192. This new route does not use the mixed-ray forest, cone restriction, tilted tails, composition-class bound, or previous six-round conditional physical amplification premises. It uses the actual seven-dimensional geometry, the finite simultaneous node law and the actual two-hole synchronizer. Those source-bound dependencies must be verified as part of the whole proof. All source credits below apply.

## 1. Exact finite block recursion

Let a cap be a set of words in F3^d such that a zero-sum triple must consist of three equal words, including repeated triples. Let D be a genuine seed cap of dimension m with |D|>=z^m, 2<=z<3. Let W_l(x) be the maximum total product weight of a cap in F3^l when each nonzero symbol has weight 1/2 and zero has weight x>0.

Use the pinned simultaneous Gu/Wu law, as independently reconstructed (model review, not human review) in [FINITE_NODE_LAW.md](https://github.com/zpsparks2026/optimizationproblems/blob/12f91683cf08714dbda9419e30bda6e844b022bc/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/finite-node-law/FINITE_NODE_LAW.md). For any block length b>=131, its finite distribution of partial three-colour maps accepts one-zero words with probability >=eta=10661655/33554432, and accepts nozero words at average rate >=B=320731/1000000. The former receive nonzero colours and the latter zero. On an admitted zero-sum triple with equal coordinate sums the colours sum to zero; equal colours imply equality of the words. The law uses independent uniform row matrices with the finite cutoff 2b+11, and fixed signs as needed. Its actual table and both endpoint readers are indispensable, not replaced by a numerical rate.

A useful explicit source-law detail for independent review: if K is contained in V,W and all three have the same projection onto the rows before a block I, then L_I(V+W)=L_I(V)+L_I(W). For a sum v+w with zero prefix, clear the common prefix of v and w using the same k in K; both residuals have zero prefix and their sum is unchanged. If the two local images also agree, the projections through I agree by the same clearing argument. This is the step in the two-identical-lower-profile case of Section C of the node-law proof: before the new-pivot block their projections agree with K, and equality of their local images makes their projections through that block equal; hence their mutual selected extension can only occur later, contradicting the common-block successor rule and the opposed arcs to the third profile. It is false without the common clearing premise (e.g. V=span(01), W=span(11), K=0 with the lowest bit as prefix). The all-identical-profile case instead uses the quotient-map argument. This is an explicit explanation of Gu's original clearing step, not a new source-law claim.

For any positive integer l divisible by m, use D^(l/m) as a cap in F3^l. Choose an optimal cap for W_l(y), where y=B/(eta*b*x). Split a length-bl word into l blocks of length b, independently choose the finite node maps, independently swap the two nonzero output colours with probability 1/2, and require the colour string to be in this fixed optimal cap. Require the vector of block sums to belong to a common independent uniform translate of D^(l/m). If three admitted words sum to zero, their block-sum strings are a zero-sum triple in the translated cap and therefore equal. The node law gives a zero-sum triple of colour strings; the colour cap makes the strings equal, and the node recovery law then makes the original words equal. Thus the admitted set is a genuine cap for every fixed choice, not just in expectation.

The total input weight of all one-zero words is b*x; by symmetry of the optional output swap the expected weight of each nonzero colour is >=eta*b*x/2. The expected zero-colour mass is >=B. Independence across blocks gives the lower product weight of each fixed colour string; the independent translate accepts each block-sum string with probability |D|^(l/m)/3^l >=(z/3)^l. Linearity of expectation over strings and input words therefore gives

    W_(bl)(x) >= a^l W_l(y),   a=z*eta*b*x/3.

This is an exact finite inequality. It has no uniformity claim about different words' survival events. The finite lists of maps, swaps and translations can be enumerated and the lexicographically first maximum-weight output cap chosen. No practical enumeration of the resulting huge cap is claimed. This construction and the basic recursion are due to Alex Gu, with the finite cutoff/explicit-height treatment here.

## 2. Eliminate the infinite recursion using three finite cycles

Put c=131, e=c^2-1, y'=B/(eta*c*y)=b*x/c, w=z*c*B/(3*b*x), and L=a*w^c. Applying the finite recursion at y with length c*l, and at y' with length l, gives

    W_(c^2*l)(y) >= w^(c*l) W_(c*l)(y') >= L^l W_l(y).

Both lengths are multiples of m whenever l is. The all-nonzero cap has total mass 1, so W_m(y)>=1. Iterate the two-level cycle exactly H=3 times. With S=1+c^2+c^4=294517083,

    W_(m*c^6)(y) >= L^(m*S),
    W_(b*m*c^6)(x) >= a^(m*c^6) L^(m*S).

This is a genuine finite weighted cap, not a limit argument. To prove the last expression strictly exceeds R^(b*m*c^6), choose the integer u=ceil(10^22*R^b/a), Q=10^22, r=u/Q. The checker verifies r>1, r>=R^b/a, and

    P=L/r^e > 1,
    1+S*(P-1) > r.

The second inequality is checked by clearing positive denominators, not by floating-point logs or by evaluating a power with exponent c^6. Bernoulli gives P^S>=1+S(P-1)>r. Since e*S=c^6-1, we obtain L^S=r^(c^6-1)P^S>r^(c^6). Thus the desired finite weight lower bound follows. These are the new exact finite-height certificates; Gu's asymptotic weighted-capacity inequality is not being substituted for a finite witness.

Use Gu's three *unchanged printed price rows* (Section 7 of the pinned [original proof](https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/f31ea166ae713a28124b59b8f9ae6d27719db3e9/cap-set-constant/PROOF.md)). With D0=12+44s and N=48+2D0*v, the four price instances (R,x,b) are:

    (s,1/22,249), (v,1/D0,637), (p,(4+4z)/N,141), (q,1/16,181).

All four arities and c meet the source threshold. All twelve instances across the three rows pass both the exact ordinary rate and the stronger finite-height test. Let L_s=249*m*c^6, L_v=637*m*c^6, L_p=141*m*c^6, L_q=181*m*c^6. Each of the four finite weighted caps can be constructed by the block recursion above. For any k>=0, repeat copies of its finite cap and fill the fewer-than-L_R remaining coordinates with the binary nonzero cap of mass one. Since 1<R<2, the weighted cap obtained has mass >=2^(-L_R)R^k. The same padding applied to the actual seed gives an ordinary cap of length k and size >=2^(-m)z^k. These constants are independent of k, including k=0.

## 3. Direct independent physical alphabets (no mixed cone)

Use the exact alphabets M and U from Lu, Table 4, with the finite properties reconstructed in the pinned [geometry and forest proof, Section 3](https://github.com/zpsparks2026/optimizationproblems/blob/afd29cf4b5cb7eed8ae15129e2dbfe56f8503c33/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/forest-transfer/FOREST_TRANSFER_AND_REVIEW.md). M contains 182 points, U contains 200; (-M-M) and U are disjoint, including coincident marked points. In every use of a three-colour projection, it preserves zero sums on the stated parent alphabet. Given a scalar cap of colour strings, choose a cap independently in the product of each fixed string's physical fibres. A zero-sum triple projects to a zero-sum triple of colour strings and therefore the same string, and then equality follows from the fibre caps. Distinct strings have disjoint preimages. Within a parent alphabet, isolated points lie on no proper line of that alphabet. Fixing their positions and labels gives disjoint records, no cross-record lines and an exact binomial sum; the following constants are uniform across all choices of these positions.

* Ordinary U: 64 isolated points; active fibres have sizes (64,8,64), all caps. Use the q-weighted scalar cap in k active coordinates, multiply its mass by 128^k, and sum over the isolated positions. This gives a genuine cap in U^k of size >=2^(-L_q)(64+128q)^k.
* Marked M zero fibre: four isolated points and a 12-point active set projecting to three four-point cap fibres. Pull back the padded seed cap, then sum over isolated positions. This gives >=2^(-m)(4+4z)^k.
* Each 29-point fibre in a marked sign class: six isolated points and a star with one central zero and two 11-point nonzero fibres. The s-weighted cap in active positions, times 22^k, then the isolated sum, gives >=2^(-L_s)(6+22s)^k.
* Each 59-point part of a marked sign class has two such 29-point fibres and a singleton zero. Use the v-weighted cap with x=1/D0, pool its two sign positions separately, and use their uniform constants. The count is >=2^(-2L_s-L_v)(D0*v)^k. Add the 24 isolated points of each full 83-point sign class: >=2^(-2L_s-L_v)(24+D0*v)^k.
* On M itself use the p-weighted cap with x=(4+4z)/N, two independently pooled sign classes and the independently pooled zero class. The count is >=2^(-4L_s-2L_v-m-L_p)(N*p)^k.

Each inequality is a direct finite cap bound via a product or disjoint union, not an assertion about a capacity that still needs amplification. The checker verifies X<N*p and O<64+128q using Gu's printed rational X,O. Therefore for every pair of counts A,B>=0 there is a genuine product cap on A marked and B ordinary slots with size >=2^(-E)X^A O^B, where

    E=4L_s+2L_v+L_p+L_q+m=m*(2592*c^6+1).

The order of these slots does not matter; coordinate permutations preserve caps. No cone condition or mixed-ray fill is used. For each actual path, all its marked positions are grouped once, all its ordinary positions grouped once. This is the simpler alternative to the earlier mixed-price physical construction.

## 4. Actual two-hole paths and exact finite count

Use the actual 27-row A/B macro and admission rule (14 A steps followed by 14 B steps), with the two erased binary ports (row 14, bit 2 and row 27, bit 5, using zero-based row indices). See the public pinned [local synchronization proof and exact score rules](https://github.com/zpsparks2026/optimizationproblems/blob/ff8bffd07ca0f8b5a731f3cb2a5ca042d814fb99/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/REVIEW.md), and [finite forest proof, Section 4](https://github.com/zpsparks2026/optimizationproblems/blob/afd29cf4b5cb7eed8ae15129e2dbfe56f8503c33/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/forest-transfer/FOREST_TRANSFER_AND_REVIEW.md). For finite source geometry use the public [source reconstruction and exact checker](https://github.com/zpsparks2026/optimizationproblems/tree/a03730853d8cf874d1eb2aa5e9794b3c19f5248d/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/source-geometry), with canonical Table 4 transcription SHA256 01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44. The finite source-row compatibility and score bounds prove that a triple of admitted closed macros with no exactly-two-ones witness on its six real bits at each row is identical. Matching an inlet to the complemented outlet of the preceding macro, with external state zero, implies that if a nonidentical triple of paths has no witness on retained sites then each differing macro points to a differing neighbour at a deleted witness. A finite path would have a directed two-cycle, which is impossible because complementary deleted bits cannot both contain exactly two ones. Hence the retained labels uniquely synchronize the three paths, and also distinguish different paths even when the physical points coincide.

Use M for a retained marked seven-slot, U for an ordinary seven-slot, {0} for a marked scalar and {+1,-1} for an ordinary scalar. Any zero-sum triple of physical points cannot have exactly two marked labels at any retained coordinate (by the checked alphabet exclusion, or the elementary scalar property). Thus the synchronization forces all three paths equal. Within a single path the product of the two grouped physical caps and the scalar cap is a cap. Distinct path sets are disjoint: a repeated physical point would give a compatible triple of paths by taking it three times. Each macro contains exactly 138 seven-dimensional slots and 28 scalar slots, total dimension 994, with no auxiliary coordinates. Each path cap may use independently chosen product fillings.

Let C_ij[A] be the coefficient counting actual admitted macros with inlet i, outlet j, A marked seven-slots, and with multiplicity 2 for each ordinary scalar. The four polynomials were independently derived by the actual [record-cardinality package](https://github.com/zpsparks2026/optimizationproblems/tree/192066f7c9949b9b32c74d562f22a08a13009715/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/record-cardinality). For completeness, a forward DP stores current internal port, cumulative two scores and marked count, with an absorbing flag for occurrence of blocking row 236. Each admissible row contributes one to the marked count for each retained marked seven-slot and multiplicity 2 iff its scalar is ordinary; the two omitted bits constrain external i,j and do not contribute marked count. Start and end internal ports agree; retain all blocked walks and the others only if both score thresholds are met. This counts each admitted macro once, by induction over rows. The exact integer packed polynomial implementation uses radix 2^192, greater than 54^28, so there is no coefficient carry. The source inputs and coefficient checksum are pinned below.

Define K_ij=sum_(A=0..138) C_ij[A] X^A O^(138-A). For a length-n path from external state 0 to 0 multiply these macro weights, then sum over all paths. This is (K^n)_00. Each path's cap count has **one common** loss factor 2^(-E), not a separate loss per macro or per marked count. Therefore the disjoint union of actual path caps has cardinality >=2^(-E)(K^n)_00 in F3^(994n). No subtraction of tails or other excluded compositions occurs.

## 5. Exact positive matrix certificate and finite strict witness

For target t let G=10^12 and J=floor(G*K/t^994) entrywise. Let J=[[a,b],[c',d]], and r=G+10^7. The exact checker verifies positive entries, r>a,d, and

    b*c'>(r-a)(r-d),  2a>=r,  2b*c'>=r(r-a).

Set v=(1,(r-a)/b); then Jv>=rv and Je0>=(r/2)v. By induction on the number of nonnegative matrix factors, (J^n)_00>=r^n/2 for every n>=1. Since K>=t^994 J/G entrywise, the actual finite cap has

    |C_n| >= 2^(-E) t^(994n) (1+1/100000)^n / 2.

Choose n=100000(E+2), an explicit integer. The strict binomial inequality (1+1/k)^k>2 for integer k>1 gives |C_n|>t^(994n). Taking direct products of this finite genuine cap proves the strict capacity bound. This does not infer an asymptotic record from a sampled or abstract finite witness. It is an explicit mathematical construction of an enormous cap, not an executed enumeration of its points.

The three exact stages start with the binary nonzero cap of width 1 and z=2; the first output supplies seed z=2.229, the second supplies seed z=2.229709 (strictly below 2.2297185). The direct checker gives:

| z | t | J entries row-major | determinant slack at r |
|---|---|---|---|
|2|2.229|612492839736,380011523885,916254825643,568695263478|181045530682560597021247|
|2.229|2.2297185|518686534612,321898529998,775477272549,481448960372|29397471428544029238|
|2.229709|2.2297192|518760312771,321944576194,775586250432,481517004765|171194909952652061993|

The second row alone suffices from Lu's strict published seed or Qian's independently replayed stronger seed, because both exceed 2.229. The binary bootstrap avoids those numerical seed citations altogether. The explicit sufficient finite widths in the binary route are respectively 1302114441275649687000000, 1695502018178597098415291758344040193400198800000, and 2207737663082360062520247000140237186352044508581864616998254160198800000. They are existence bounds, not practical point enumerations.

## 6. Reproduction and scope

Use Python 3 assertions enabled. The new [direct_capacity.py](direct_capacity.py) is independently authored, exact integer/rational arithmetic, and contains no foreign code or original third-party source table. It uses the exact derived coefficient JSON (SHA256 37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840). To reconstruct:
1. Retrieve the prior [alternate_standalone.py](https://github.com/zpsparks2026/optimizationproblems/blob/8e361dfc6896ddfbefcf2c4627e0a6d675da811d/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/alternate-standalone/alternate_standalone.py) with SHA256 ab5b197715bed54ed58ad65565af1e43a4c905fbb43eadd89638ea6673e17cb0.
2. Retrieve [record_poly.cpp](https://github.com/zpsparks2026/optimizationproblems/blob/192066f7c9949b9b32c74d562f22a08a13009715/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/record-cardinality/record_poly.cpp) (Git blob 7633a37e064e496e77acbdb9b708ebf5e649efc5). Use Python ast.literal_eval on the ROWS assignment, print the 27 integers to rows.txt. Compile with g++ -O3 -std=c++17 record_poly.cpp -o record_poly (Boost multiprecision headers). Run ./record_poly < rows.txt > coefficients.json.
3. Run python3 direct_capacity.py coefficients.json > replay.json. Expected SHA256 of code 85271495727a9f101891b9d044bb41fc1bf8962c422cd153e1d4f4a35a49b2a6; expected SHA256 of output fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807. Both final local executions matched byte-for-byte. The code checks twelve ordinary rate inequalities, twelve strengthened finite-height inequalities, twelve exact matrix entries via both direct homogeneous power sum and Horner, three exact determinant and finite slack certificates, six initial-vector inequalities, and fifteen deliberate overstatement controls (twelve prices, three targets). The earlier one-cycle test failed for all twelve prices; two cycles were insufficient for nine. The exact three-cycle solution avoids those invalid shortcuts. No numerical price re-optimization occurred. The original coefficient DP was not re-executed here; its already reproduced output was recovered and matched by SHA256.

Credit Alex Gu for simultaneous node recovery, weighted recursion and all printed prices; Wu/deletfsi for the original flag table and alternating scores; ZeHua Lu for the seven-dimensional alphabets and two-colour gluing; Linge/LaVerdi/DEGKM for the gadget; Qian for the optional prior seed. The two-hole construction, finite-height proof, exact finite witness transfer, and independent computations here are Zach Sparks/falsIF.ai research with GPT-6.2 assistance. Original third-party source data must be obtained from lawful pinned locations, including Wu FlagTable.lean at 39a732e2b70092dc748e480d9ffdb79ef74fb9a7 (blob 57f231d7846da6195f0bce23b5779efb80757313), Gu original proof blob c14a271c6da6bcf23fc3562569209aa025161328, and Lu arXiv:2611.30110v1 Table 4. No raw third-party table redistributed here.

As of 15 December 2026 the catalogue comparator is 2.229710563* and unstarred 2.229671139787. Both frozen targets pass the shorter direct route, and the old mixed forest is no longer a mathematical dependency of this route. Whole-proof human contributor verification of all AI-provided information under the [current contribution policy](https://github.com/teorth/optimizationproblems/blob/main/CONTRIBUTING.md#ai-use-policy) is not attested. The source-law, geometry, macro synchronization, trace count and finite proof must be reviewed. Native source-matched admission, execution and Governor disposition are separate; this is not a native receipt or full Lean certification. No upstream PR, accepted record or qualifying NSF record increment is claimed.
