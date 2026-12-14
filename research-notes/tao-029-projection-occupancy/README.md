# A sharp local occupancy refinement and continuous triple-anchor cuts

Zach Sparks — falsIF.ai, 2026-12-14. GPT-assisted mathematical derivation and computational exploration. Conventional scoped theorem, not a new unrestricted kissing-number bound, novelty claim, independent verification or native/Governor release.

## Theorem 1 (strengthening of Case I)
Let X be a finite set of distinct unit vectors in R^5 with pairwise inner products at most 1/2. For an ordered triple of distinct anchors a,b,c assume each off-diagonal Gram entry is within e=1/11000 of the corresponding entry of

    G = [[1,-7/8,-1/4],[-7/8,1,1/8],[-1/4,1/8,1]].

For non-anchor points define A by correlations within e of (-3/8,1/2,-3/4), and B by correlations t1<=-9/20, t2>=9/20, t3<=-9/20. Then **3 n_A+n_B <= 3**. The B occupancy bound is attained locally.

Proof. G is positive definite by leading minors 1,15/64,27/128. Its inverse is
    J = [[14/3,4,2/3],[4,40/9,4/9],[2/3,4/9,10/9]].
Let t0=(-9/20,9/20,-9/20). Every B correlation vector is t=t0+(-u,v,-w), u,w>=0 and 0<=v<=1/20. J t0=(-3/5,0,-3/5). For two B vectors t,t', expand the bilinear product. The only negative quadratic terms are -4(uv'+u'v) and -(4/9)(wv'+w'v); using v,v'<=1/20 leaves the linear coefficients 2/5 on u+u' and 26/45 on w+w'. All remaining quadratic terms are nonnegative. Hence t^T J t'>=27/50.

Let H be the actual Gram. With spectral operator norm, ||H-G||<=2e (symmetric row-sum bound) and ||J||<=L=28/3. As 2eL<1, H is invertible and ||H^-1-J||<=2eL^2/(1-2eL) by the inverse perturbation identity and geometric series bound. Each B vector has squared correlation norm <=1+1/4+1=9/4. Thus
    t^T H^-1 t' >= 27/50 - (9/4)*2eL^2/(1-2eL)
                  = 1/2 + 443/102950 > 1/2.
The projection of a point onto the anchor span has cross inner product t^T H^-1 t'. Consequently the residual vectors of any two distinct B points have strictly negative inner product in the two-dimensional orthogonal complement. At most three such vectors exist: four vectors in R^2 are affinely dependent, and splitting a nonzero affine dependence into positive and negative parts gives equal positive weighted sums of disjoint groups, whose common squared norm would be strictly negative. Hence n_B<=3.

For completeness the earlier A and mutual exclusion estimates are repeated. With w_A=(-9,14,-31), M_A=369821/11000, U_A=6658589/5500, every A point has w_A-weighted correlation at least M_A and the squared anchor-weighted sum is at most U_A. Since 4M_A^2-3U_A=26900853541/30250000>0, two A points contradict the squared norm bound 3 on their sum. For a putative A and B together, order anchors (a,b,A,c). Use weights (-120,98,-252,-274). The lower correlation with B is M=477/5, using its signed thresholds and the upper kissing bound 1/2 on A·B. The upper squared weighted norm is U=12510494/1375 from the template off-diagonals (-7/8,-3/8,-1/4,1/2,1/8,-3/4) and radius e. M^2-U=3601/1375>0, impossible by Cauchy-Schwarz. The two categories are disjoint. This proves the inequality.

Sharpness for B alone: realize G in R^3, take the unique projection with correlations t0, squared norm 27/50, and add three residual vectors forming a centered equilateral triangle of squared radius 23/50 in R^2. Each resulting point is unit, each cross inner product is 27/50-23/100=31/100, and all anchor correlations satisfy the kissing constraint. The three anchors also satisfy it. Thus n_B=3 is possible, although this six-point example does not establish extendibility to N=43. The bound is sharp locally.

## Theorem 2 (general linear-cap cuts)
For any symmetric unit-diagonal three-anchor template G, radius e>=0, actual H within e off-diagonal, vector w, and threshold M>0, set U=w^T G w+e sum_{i!=j}|w_i w_j|. Let B consist of other points with w^T t>=M. If U=0 then B is empty; if U<0 no eligible triple exists. For U>0 and 1<=K<=4, 2(K+1)M^2>(K+2)U implies n_B<=K. For K=5 the sufficient condition is 2M^2>U.

Proof: the normalized axis of the anchor-weighted sum gives height at least M/sqrt(U). For K+1 points their squared sum norm is at most (K+1)(K+2)/2, whereas its squared axial projection is at least (K+1)^2 M^2/U, a contradiction. For K=5 strict negative residual inner products in dimension four give at most five, by the affine-dependence argument above. Strict inequalities are essential.

## Theorem 3 (robust unions of projection boxes)
Assume additionally that G is invertible, L bounds ||G^-1||, 2eL<1, and C is a finite subset of [-1,1]^3 of template correlations. Define B as the union of closed componentwise radius-e boxes around the members of C, restricted to actual correlation vectors. If for every ordered pair p,q in C (including p=q),
    p^T G^-1 q > 1/2 + 6eL^2/(1-2eL) + 6eL,
then n_B<=3.

Proof: all actual and template correlation norms are at most sqrt(3). The inverse perturbation error in the projected product is at most 6eL^2/(1-2eL). The template replacement error is at most 6eL by replacing each factor in turn, since the difference norm is at most sqrt(3)e. The actual projected product exceeds 1/2. Apply Theorem 1's residual argument; counting the union rather than adding box multiplicities is necessary.

## Transfer to aggregate four-point constraints
For ordered distinct quadruples (a,b,c,y), with T the eligibility indicator, take R_N=T[K-(N-3)I_B] in Theorems 2 and 3 (K=3 in Theorem 3), or T[3-(N-3)(3I_A+I_B)] in Theorem 1. For each eligible triple, summing over y gives (N-3) times the respective nonnegative occupancy slack. The sum over all ordered distinct quadruples is nonnegative. These kernels are not claimed nonnegative pointwise. They apply to continuous Gram domains, not only grid points.

## Checks and limits
Run python3 verify.py for the rational arithmetic in Theorem 1; the arguments above prove the universal claims. In private S48 grid tests of 4,933 atoms, no B indicator was present in the old Case I row; its normalized grid coefficients are unchanged by K=3. The generalized cap family instead supplied 31,045 distinct within-family sampled rows, and robust residual unions supplied 9,871 further within-family distinct sampled rows. Internal exact certificate arithmetic and numerical fixed-direction repricing found positive residual margins on all five historical branches. Thus these are useful constraints, not a proof of tau_5<=42. The original owner archive is not redistributed. No independent external acceptance, full Lean/kernel verification, new native admission or Governor release is claimed.

Prior work and attribution: Sparks, [Two local occupancy inequalities](https://github.com/zpsparks2026/optimizationproblems/blob/5ced5a3e4c232c341fa054fae612cac55fe6cb5c/research-notes/tao-029-critical-anchor-occupancy/README.md) (2026-12-14); classical spherical-cap methods, Barg and Musin, [Codes in spherical caps](https://doi.org/10.3934/amc.2007.1.131); Bachoc and Vallentin, [three-point SDP bounds](https://doi.org/10.1090/S0894-0347-07-00589-9). This is a scoped refinement/application, not a claim that the underlying cap or projection methods are new. The [catalogue](https://teorth.github.io/optimizationproblems/constants/29a.html) lists 40–44 and Tomar has reported 43; no stronger unrestricted result is established here.
