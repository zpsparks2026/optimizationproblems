# Exact strict-endpoint feasibility census for Tao #29

Zach Sparks, falsIF.ai; GPT-6.2 generated the proof and executed the exact local computations. 2026-12-21 Central (2026-12-22 UTC). Independent native admission, execution and Governor disposition pending. Scoped implementation theorem, not a new unrestricted upper bound, catalogue entry or novelty claim.

## Result

For the same 462 masks and 33,771,172 active Cartesian containing-box tuples as the pinned closed-price census, the complete all-nondegenerate-endpoints-open test yields 16,400,998 active infeasible tuples and 17,370,174 active feasible tuples in this relaxation (28 inactive boxes pass). Exactly 22 closed-feasible tuples are lost on opening endpoints. All 22 are four-marked-edge masks. In each the unique PSD matrix in the closed box is the upper corner U; an exact strictly positive integer vector c has Uc=0. Consequently opening ANY upper endpoint excludes that box, whereas opening only lower endpoints does not. In particular the original strict negative membership masks require every marked edge to be strictly below its marked upper endpoint, so these 22 tuples are genuinely impossible in the original coefficient-domain model. Conversely any closed-feasible tuple that passes all-open feasibility passes any weaker endpoint pattern; this does not imply realization of the original non-Cartesian coefficient strata.

Counts (mask active count, total, closed excluded, fixed inward shift passes, smaller shift only passes, strict excluded after closed pass):
0: 28, 0, 28, 0, 0
1: 1501, 0, 1484, 17, 0
2: 2920292, 1841870, 1066531, 11869, 22
3: 30849379, 14559106, 16262868, 27405, 0.

The fixed inward shift is 1/20000 in Gram units. It is NOT a necessary feasibility test: 39291 active tuples need a smaller shift. The shifted triangle prerequisite also fails in 825 local combinations (counted per triangle and mask, not global distinct tuples), so the earlier closed triangle result must not be reused for shifted boxes.

## Proof

Use Q=10000 and the earlier closed census and strict-cycle-margin theorem. The latter proves all cycle projections pass after contraction by 1/20000; by inclusion they pass for any smaller shift and any subset of open endpoints. The rank-one plus cycle theorem then reduces PSD feasibility to eight copositivity tests. A sign orthant support matrix has diagonal Q and off-diagonal upper endpoint when signs agree or minus lower endpoint otherwise; inward shifting both endpoints by t in integer units subtracts t from each off-diagonal support entry (except singleton entries, unchanged). For t in (0,1/2], all order-two principal submatrices are copositive since their entries are in [-Q,Q]. Test every order-three principal submatrix first using the classical Cottle-Habetler-Lemke (CHL) determinant/adjugate criterion, then test order four with the same criterion. Noncopositivity is exactly det<0 and adjugate entrywise nonnegative when the proper principal submatrices are copositive. Disconnected negative-edge graph gives a safe shortcut by splitting into proper copositive supports and nonnegative cross terms.

For finitely many open endpoints, simultaneous strict feasibility iff some positive inward shift of the selected endpoints has a feasible closed box: a witness has a positive minimum slack. Monotonicity permits the eventual t->0+ test. The determinants and cofactors are integer polynomials of degree <=4 in t; their eventual signs are the first nonzero coefficients, zero if identically zero. Every coefficient absolute-sum is at most 24*(Q+1)^4 < 10^18. Thus evaluating at t=10^-18 also reproduces every eventual sign: the absolute sum of the nonleading terms after extracting the leading power is <1, while the nonzero leading coefficient has absolute value >=1. The independent Bareiss integer implementation uses this latter rule and 10^18 scaling instead of polynomial expansion. All 39313 exceptions to the fixed-shift test among closed-feasible tuples agree.

For each of the 22 strict failures, the exact integer upper-corner matrix A=Q U has all principal minors nonnegative, determinant zero, and a strictly positive null vector c obtained from one adjugate column. For any G in the closed box, c^T G c <= c^T U c =0, with strict inequality if ANY off-diagonal is smaller than its upper endpoint because every coefficient 2c_i c_j is positive. Hence a PSD G must equal U. All four marked edges have strict original upper endpoints by the prior compiler's membership comparisons. This proves exclusion without relying on any numeric tolerance or the independent endpoint classifier. Remaining boxes are feasible only in the Cartesian relaxation; no global gluing or objective improvement follows.

## Reproduce

Reconstruct TABLES.json using the pinned owner-authored algebraic partition note 0ab72a92846d65c947a5616ae91ea6dbeb283296, SHA256 48aa85a0b2910fa7115737e6c832bd062cd58880353b6bebb1b3058eac3cdee5. Copy verify.py from all-cycle-closure ba29103e1251b674a2d3a882f1ff13af7c7a6600, closed_oracle.py from strict-box 591e0295b505858dab0d1b06a797c5d7b1cf0916, and replay the inherited closed-triangle and strict-cycle proofs at 33c04c3b9d66230f385064335a2f57ad526864d5 and 98597eab83fea930fda1237168e89c724d33209a. With assertions enabled run:
    python tri_shift.py TABLES.json
    g++ -O3 -std=c++17 census.cpp -o census
    ./census < BOXES.txt > COUNTS.txt 2> CONTROLS.txt
    g++ -O3 -std=c++17 independent_strict.cpp -o independent_strict
    ./independent_strict < EXCEPTIONS.txt > FORCED.txt 2> INDEPENDENT.txt
    python kernel_check.py > KERNEL.txt

Expected SHA256: BOXES.txt ac8142f43b83684bf4222292031d169705d5d7973f6d442f876871d312d96d10; COUNTS.txt 2bf0f70597e91c45f0d6d52c0240295bce4509d2901b0c12adf09dabe5e6797f; EXCEPTIONS.txt 2775c3891f917006b224c1ceb8f68d1ef3b0a878c6927b9a66d3ce91f341ee99; FORCED.txt 54a7f6589263ec528d1a21ddd5217d5c76be4e0b6ccfc70911bab81580dff794; KERNEL.txt 6d78b80c6b3a915ea14347f5c35a69b5242a55a9c6a4b30045b9295832518108. Source hashes checked against executed bytes. Fixed-shift integer arithmetic bound 24*(20000)^4=3840000000000000000 < 2^63-1. Polynomial arithmetic bound 24*(10001)^4 also fits. No unlicensed raw inputs redistributed.

Attribution: classical CHL, Cottle, Habetler and Lemke, Linear Algebra Appl. 3 (1970), 295-310; Hiriart-Urruty and Seeger, SIAM Review 52 (2010), Theorem 3.3. Prior compiler and geometric completion proofs at the pinned commits above. The new application and exact boundary census are the scope of this note; no claim of novelty of CHL or convex separation. Full joint optimization and universal separation remain open.
