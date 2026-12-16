# Transfer of the sharp K3,4 exclusion to exact four-point rows

Zach Sparks, falsIF.ai; GPT-6.2, December 16, 2026 UTC. Companion to README.md. These are necessary graph moment inequalities, not a proof of the unrestricted kissing-number bound. Native admission/execution and external verification pending.

Let C be any five-dimensional kissing configuration of N points. Choose a negative threshold h>=1/sqrt(3), and let H be the simple graph joining pairs whose dots are strictly below -h. The preceding theorem implies H is K3,4-free (as a subgraph, not merely induced). It is triangle-free, since three mutually adjacent unit vectors would have squared sum less than 3-6h<0. Denote the number of edges by E, centered unordered wedges by W=sum_x binom(d_x,2), centered 3-stars by S3=sum_x binom(d_x,3), and unoriented 4-cycles by Q4. Write c_xy=|N(x) intersect N(y)| for distinct vertices.

## Family A: all integer k>=2, any N

For fixed x, each triple in N(x) has at most two other common anchors (otherwise together with x they would form a forbidden K3,4, with the three neighbors on the opposite side). Thus

sum_{y != x} binom(c_xy,3) <= 2 binom(d_x,3).

For every integer c>=0 and integer k>=2,

6 binom(c,3)+k(k-1)c-4(k-1)binom(c,2) = c(c-k)(c-k-1) >=0.

Sum the identity over all ordered distinct x,y, and use the triple incidence bound. The exact counting identities are sum c_xy=2W and sum binom(c_xy,2)=4Q4. Therefore

**8(k-1)Q4 <= 6 S3 + k(k-1) W.**

For example k=3 gives **8 Q4 <= 3(W+S3)**. The proof uses integer cardinalities, not a continuous relaxation of c. This family holds even for general K3,4-free simple graphs; the geometric theorem supplies the hypothesis.

For N=43, W>=0 and S3<=40W/3. The upper bound on Q4/W supplied by k is 3(S3/W)/(4(k-1))+k/8 when W>0, so k>=11 cannot strengthen k=10: the successive difference is 1/8-3(S3/W)/(4k(k-1))>=0 for k>=10. If W=0 then Q4=S3=0. We retain k=2,...,10.

## Family B: additional 43-vertex cut

For fixed x, each four-subset of N(x) occurs in at most one other anchor's neighborhood, by the same forbidden biclique. Thus sum_{y != x} binom(c_xy,4)<=binom(d_x,4). Since H is triangle-free, c_xy=0 for y adjacent to x; only m=42-d_x other vertices can contribute.

Write d=d_x, v(c)=binom(c,2)-c and P(d)=d(d-3)(4d-13)/6. We claim sum_{y != x} v(c_xy)<=P(d). For d<=3, v(c)<=0<=P(d). For 4<=d<=42, use a nonnegative pair (lambda,beta) satisfying v(c)<=lambda binom(c,4)+beta for all integers 0<=c<=d, and lambda binom(d,4)+beta(42-d)<=P(d):

- d=4,...,7: lambda=2, beta=0.
- d=8: lambda=3/4, beta=5/4.
- d=9,...,19: lambda=1/4, beta=21/4.
- d=20,...,42: lambda=0, beta=v(d).

All of these are finite rational inequalities, checked by the accompanying exact verifier over their complete integer ranges. The last case also follows from 7d>=139 and monotonicity of v above c=2. For omitted adjacent vertices v(0)=0; applying the bound to the m nonneighbors gives the claimed cubic upper bound. Expand P(d)=4 binom(d,3)-(13/3)binom(d,2)+3d. Sum over x to obtain 4Q4-2W<=4S3-(13/3)W+6E, or

**12 Q4+7 W <=12 S3+18 E.**

## Exact four-point transfer, no SDP solve claimed

For an unordered four-set A, let e_A,w_A,s_A,q_A count edges, wedges, 3-stars and 4-cycles entirely in A. Each edge occurs in binom(N-2,2) quartets, each wedge in N-3, and stars and cycles in one. For N=43, the following integer row values sum to nonnegative quantities over all quartets:

- Family A, k=2,...,10: 40[6 s_A-8(k-1)q_A]+k(k-1)w_A.
- Family B: 36 e_A-287 w_A+19680(s_A-q_A).

The second formula multiplies the aggregate inequality by 1640. For the optimizer's existing five strict thresholds (.60,.65,.70,.72,.73), apply all ten rows separately to each threshold graph, producing 50 exact scalar rows. Threshold equality is not counted as an edge. These are exact coefficients for any physical quartet; the continuous Gram variables enter only through strict categories. They do not establish continuous SDP separation.

Nonredundancy relative to local category coverage alone: the abstract K3,4 plus 36 isolated vertices has E=12,W=30,S3=16,Q4=18, giving k=3 slack 3(W+S3)-8Q4=-6 and Family B slack -18. Every four-vertex induced graph is triangle-free, so its local threshold patterns alone would not detect this seven-point obstruction. This is not a physical 43-point code and is not evidence of nonredundancy relative to the complete prior optimizer.

Independent local C++ enumeration of all 2,097,152 labelled graphs on seven vertices, each padded to 43 with isolates, found 2,083,760 K3,4-free graphs (no Family A failure); 133,466 triangle- and K3,4-free graphs (no Family B failure); all 35 triangle-free graphs containing K3,4 were detected by each row family. This is a finite adversarial control, not the proof of the N=43 statements. Separate Python exact arithmetic verified all degree cases, 50 rows on 266 prior canonical threshold categories (13,300 entries), and 319,200 permutation invariance comparisons. The earlier category generator can be reconstructed from the campaign's pinned public threshold-support note; no third-party matrices or data are redistributed here.

Run node verify_cut.js for exact finite polynomial and degree inequalities, and the exact quartet coefficients. It generates 266 canonical five-threshold categories directly by enumerating the six edge categories in {0,...,5}, retaining triangle-free support and quotienting by S4. This uses the prior campaign's complete-support theorem only to interpret these category representatives; validity of the rows does not depend on completeness of a grid. No new unrestricted record, kernel certificate, external independent verification, native receipt, or Governor release.
