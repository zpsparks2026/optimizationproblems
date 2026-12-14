# Signed-sum forest interface and exact mixed-ray counterexample to the unsigned-sum mutant

Zach Sparks / falsIF.ai; derivation and exact computation by GPT-6.2. December 14, 2026 UTC (December 13 Central). Scoped ordinary mathematical supplement to PHYSICAL_FOREST_TRANSFER.md and ALTERNATE_NODE_RECOVERY.md. The existing alternate candidate Lambda > 2.2296864 and primary candidate Lambda > 2.2296884 are unchanged. This is a necessary implementation contract and negative control, not an additional capacity result, a native receipt, an independent human verification, or an accusation that the existing published proof uses the mutant.

## 1. Exact source adapter

The competing v2 grouped-node law at deletfsi/cap-set-growth-constant, commit 31f13067357a8e237af064b931f5fd94bdba61dc, versions/v2/CapSetLowerBound/SignedFlipAndType1.lean (blob a53892b263a5e3529d75a7ecf3f3be71757fd429) uses a configuration consisting of a common invertible binary matrix V and a common per-input sign vector sigma. The partial color is nodeColor(V, sigma*w). Its recovery theorem requires equal sums of the **signed** words. Define the node's translate coordinate by

    q_v(w) = sum_i sigma_(v,i) w_i in F_3.

This is the precise meaning of the input-sum vector in the forest transfer. The signs in q_v must be the very signs applied before evaluating nodeColor, not fresh random signs and not the unsigned sums. Do not interpret the unsigned input-sum wording in a generic node description as a different adapter.

Fix the entire forest, its node matrices and edge signs, and for each depth l one translate t_l of a cap C_l in F_3^(g_l), where g_l is the number of nodes at that depth. For every surviving leaf assignment all nodes accept and the vector (q_v)_v at that depth belongs to C_l+t_l. The translates do not participate in the computation of the partial colors. Every root color is required to be nonzero.

**Deterministic cap proof.** Take three surviving leaf assignments with coordinatewise sum zero. At each depth in increasing topological order, incoming wire triples sum to zero by induction (this includes common fixed symbols, because characteristic is 3). Their q vectors therefore sum to zero, since all signs are common across assignments. Membership in the same translated cap forces the three q vectors to coincide. Apply the cited signed-node recovery theorem at every node, obtaining zero-sum output triples. This induction does not require every edge to connect consecutive depths: earlier outputs remain available. At each root the three nonzero colors with sum zero coincide. Descend through the forest: at any visited node equal output colors, equal q, and coordinatewise zero-sum inputs force equal complete raw input words by the source recovery theorem. The downward traversal recovers all actual leaf symbols, with fixed and unused leaves already equal. The surviving scalar family is a cap. The argument covers repeated assignments.

**Uniform loss proof.** Choose every node configuration independently from the exact common source distribution. For a fixed child assignment the uniform sign vector is uniform on all signings of its nonzero inputs; the one-zero and all-nonzero pointwise rates apply to this same draw. Sum over assignments with their nonnegative weights, using disjoint subtrees to factor expectations *before* imposing shared translates. Independently sample t_l uniformly in F_3^(g_l) after the node configurations have been fixed. For each assignment whose nodes all accepted, the signed q vectors are deterministic. The number of translates containing any fixed q vector is exactly |C_l| (the map c -> q-c is a bijection). Thus the probability of passing all translate constraints is the product over l of |C_l|/3^(g_l), independent of the assignment and the chosen node colors. If |C_l| >= z^(g_l)/L_z, it is at least (z/3)^(sum g_l) L_z^(-H), where H is the number of nonempty depths. Taking the expectation of the total nonnegative weight, then taking a maximizing realization, proves the same joint recurrence and single height loss as PHYSICAL_FOREST_TRANSFER.md, with no extra sign-conditioning cost. The proof applies in particular to the 183-input children of the 182-input parent at every stage of the ray (9,718). The source pointwise rates, geometry and path recovery are separate obligations; this adapter does not certify them.

## 2. Concrete counterexample at all actual arities

The distinction is substantive, not merely a notational preference. In dimension b=7 take an invertible binary matrix with columns encoded least-significant bit first by the integers

    94,37,64,31,114,41,116.

All 128 binary coefficient masks give distinct vectors. Take these raw words:

    (1,1,2,1,2,1,2)
    (0,1,2,1,2,2,2)
    (2,1,2,1,2,0,2)

All three raw sums are 1 modulo 3 and their coordinatewise sum is zero. Flip only coordinate 5 (zero-indexed). Their signed sums are (2,0,1). With the pinned v2 matching and reader law, all three signed words are accepted, with colors (0,2,2), whose sum is 1, not zero. This uses only the primal orientation. Direct binary coefficient-mask enumeration gives the first word's pivot profile (0,1,2). The second word uses lower profile (0,1,2), upper profile (0,1,2,3), added pivot 3 and reader bits (0,1). The third uses lower (0,1), upper (0,1,2), added pivot 2 and reader bits (1,0).

For any b>=7, extend the matrix by the identity on the extra coordinates, extend all three words by the same nonzero value 2, and leave their extra signs unchanged. The extended matrix is invertible; the selected positive and zero column sets are unchanged, as are their column spans and leading pivot profiles within the first seven coordinates. The matching's two windows and reader indices for the selected profiles are unchanged, and the primal orientation and all-nonzero size tests still pass. The colors remain (0,2,2). The raw sums remain equal and the signed sums remain pairwise distinct. This is an exact extension proof, not an inference from samples. The checker nevertheless verifies the actual five arities 144,182,183,252,641 explicitly.

## 3. End-to-end failure of the unsigned mutant on one actual mixed-ray stage

Use the b=183 extension above independently in three child nodes, cyclically permuting the three assignments between children so their output vectors are permutations of (0,2,2) with distinct zero positions. Each child has three marked and 180 ordinary positions; the raw scalar words need only use allowed symbols. Append 178 ordinary inputs and one fixed prior symbol, all equal to 1 in the three assignments, to the 182-input root. Flip these 179 inputs to 2 and do not flip the three child outputs. Take the identity binary matrix at the root.

Each root signed word has one zero and all its nonzero values equal to 2, hence is accepted by the source endpoint rule with output 1. The three bottom unsigned input-sum vectors are all (2,2,2). The root unsigned sums are all 0. Therefore a common translate at each depth containing those unsigned vectors admits the three assignments (a singleton cap would already suffice). Yet the 727 actual leaf positions (3*183+178, excluding the fixed prior input) contain three distinct coordinatewise-zero-sum words. The roots are all nonzero. Thus the unsigned-sum mutant fails the required scalar cap property even on the actual arity pattern of one mixed ray stage. This is not a claim that the mutant's scalar line necessarily lifts to a physical seven-dimensional line. It disproves the scalar-cap lemma needed by the mutant's claimed physical proof.

With the correct signed adapter, the bottom vectors are (0,2,1), (1,0,2), (2,1,0). They are distinct and sum to zero coordinatewise, so no translated cap contains them all. The repaired adapter rejects this precise counterexample.

## 4. Reproduction and scope

Retrieve WindowDPAndMatching.lean at https://github.com/deletfsi/cap-set-growth-constant/blob/31f13067357a8e237af064b931f5fd94bdba61dc/versions/v2/CapSetLowerBound/WindowDPAndMatching.lean . Its Git blob SHA-1 is 52d0b9b3399b6233ea815dc6f5838473f2ce62cf. Run:

    node signed_sum_control.js WindowDPAndMatching.lean

The script uses the pinned source only for matching lookup, enumerates small coefficient masks to compute the pivot profiles and normalized representatives, constructs identity extensions, and checks the whole mixed-ray counterexample. No source matching table is redistributed. The exact function body executed successfully against the fetched source text. Independently recomputed its raw UTF-8 Git blob hash using an independent SHA-1 implementation (52,257 bytes, exact match). The standalone filesystem/Node wrapper has not run locally because network DNS failed. The executed function and full result are preserved in signed_sum_control.js/json. Their public blobs match the private checkpoint copies: 0c00ff267551e02bb22d1d29ea805f095b948ce0 and 764c98e7446cde6d0b6555d296f43551dfadb401. Source reader definitions were checked in NodeColorAndMixed.lean, blob 51626cfdd918fd0d50ca0f4a7a8eec463d0fa13c. Credit Lu (arXiv:2611.30110v1) for grouped-node forest construction and deletfsi for the alternate node law. No competing source code/tables included.

This closes the signed-sum adapter and establishes a targeted falsification control for its formal implementation. It does not complete the separate physical geometry and individual-walk verification, certify either capacity endpoint, produce a native receipt or claim Governor release. The current catalogue still lists 2.22967738323*; the shorter 2.2296864 alternate candidate is numerically competitive but must not be submitted as an established bound until the complete actual proof and contributor review are in place. No new record count, catalogue submission, or new digits.

## 5. Linear adapter equivalence and minimal-rank criterion

This elementary linear-algebra criterion can be used directly in the formal interface, independently of the finite counterexample. Let A be any linear map from the raw input space E over F_3 to the translate-coordinate space, and let S be the vector of actual signed sum functionals required by the recovery theorem. The assertion

    A x = A y  implies  S x = S y  for every x,y in E

is equivalent to ker(A) being contained in ker(S), and equivalent to the existence of a linear B with S=B A. For the last equivalence, define B on im(A) by B(Ax)=Sx; the kernel inclusion makes this well-defined, and extend linearly to a complement. Conversely a factorization gives the implication. The same equivalence holds if one restricts to triples summing to zero: for h in ker(A), use (0,h,-h), whose A-values agree.

For a single node, A(w)=sum_i a_i w_i and S(w)=sum_i sigma_i w_i, where every coefficient in each vector is nonzero. The implication holds exactly when a and sigma are proportional by a common nonzero field scalar. If their ratios differ at i,j, take h=a_j e_i-a_i e_j; A(h)=0 but S(h) is nonzero. In particular, the unsigned-sum adapter can be valid on unrestricted words only if all edge signs are equal. An arbitrary per-node global sign on the correct signed sum is harmless. An affine offset in the check map is also harmless in characteristic three: it cancels in the triple sum and in equality comparisons.

At a depth containing g nodes with disjoint incoming wire coordinate sets, the g required signed-sum functionals have disjoint nonempty supports and are linearly independent. Any linear check map guaranteeing all required equalities on unrestricted raw wire words therefore has rank at least g; fewer than g translate coordinates cannot provide a universal recovery guarantee by this argument. This does not exclude compression on a separately proved restricted support. It establishes precisely why independent sign changes on a wire may not be detached from the cap-translate adapter, and why an unsupported reduction of its dimension would invalidate the universal proof obligation. The actual signed adapter realizes the criterion with A=S.
