# Constant-radius projected commuting-circuit relaxation — 2026-12-12

Zach Sparks, falsIF.ai; GPT-6.2 author-side derivation. Same proposed universal 62569/100000 theorem. This applies to the new implicit all-subset *commuting-circuit* relaxation, not the older matching-polytope algorithm. No new bound, native execution or practical runtime benchmark.

## Project out all auxiliary y

For each vertex a the original conditions y_ab>=0, y_ab>=h(s_ab)-1, sum_b y_ab<=1 are equivalent to sum_b max(0,h(s_ab)-1)<=1 after projection onto s: necessity by termwise domination; sufficiency by choosing y_ab=z_ab, symmetric by construction. This is a convex inequality admitting exact rational separation by the positive-index subset, returning sum_{b in K}(h(s_ab)-1)<=1 on violation. Thus use only d=n(n-1)/2 off-diagonal s coordinates. Keep Gram PSD, pair bounds, triangles, and the all-subset pair inequalities in the companion proof. Both star and pair families are separated by simple positive-part scans; exact rational affine scans are O(n^3) arithmetic operations for all pairs and triangles combined, besides rational PSD separation. Every physical state's s is feasible. No auxiliary dimension or odd-set matching constraints.

## A sharp centered radius independent of n

For every n>=2, the closed Euclidean ball ||s||_2<=1/3 centered at the origin lies in this projected convex body. Indeed:

1. Each |s_ab|<=1/3, hence the pair bounds hold and all z_ab=0, so star constraints hold.
2. The Gram matrix S=I+Delta has ||Delta||_op<=||Delta||_F=sqrt(2)||s||_2<=sqrt(2)/3<1. It is positive definite.
3. Each triangle sum is at least -sqrt(3)||s||_2>=-sqrt(3)/3>-1.
4. For the implicit pair constraint, every q_k=-3/4-(3/2)(s_ak+s_bk)-(3/4)s_ab. Its coefficient vector on three distinct s coordinates has Euclidean norm sqrt(9/4+9/4+9/16)=9/4. By Cauchy-Schwarz q_k<=-3/4+(9/4)(1/3)=0. The positive-part sum vanishes and RHS 2-2p>=1 since h<=1. All implicit rows hold.

No larger ball *centered at zero* fits, since any radius >1/3 includes a point with one coordinate s_ab>1/3. No claim about the global maximum inradius. At n=1 the graph has zero energy and is handled separately. All rational separation and bit bounds in the original theorem apply directly in these coordinates. The objective at zero is 1/2 and its Euclidean Lipschitz bound is 3/2. Outer box is [-1,1]^d.

## Quadratic cut-update bound

Use the elementary threshold search and rational Euclidean normalization from the previous proof, here restated. For a threshold b let K_b be projected feasible s with L(s)>=b. For epsilon in (0,1), t=epsilon/16 and r=1/3, a maximizer mixed with t times the origin has a closed ball of radius R=t r=epsilon/48 in K. Every point of this ball has objective >=L*-(3/2)t-(3/2)R>L*-epsilon/4, as 0<=L<=2 and L(0)=1/2. Thus any b<=L*-epsilon/4 admits such an R-ball.

If a rational x outside K_b has separator a!=0 with a dot(k-x)>=0 for all k in K_b, divide by ||a||_infty and then the smallest power of two M with M^2 at least the squared Euclidean norm of that normalized vector. The resulting rational bvec satisfies 1/2<||bvec||_2<=1. If an R-ball with center c exists, bvec dot(c-x)>=R||bvec|| by using its extreme point in the opposite direction. Thus u=x+R bvec decreases squared distance to c by at least 3R^2/4. Clip to box and round each coordinate down on dyadic mesh q<=R^2/(20d), increasing squared distance by at most 4dq+dq^2<=R^2/4. The full update decreases squared distance by at least R^2/2. Starting distance squared <=4d, so N=floor(8d/R^2)+1 updates plus final membership check suffice if an R-ball exists. Failure means only absence of that ball, not infeasibility. This is the same elementary rational proof as the earlier auxiliary-coordinate supplement, not an ellipsoid runtime assertion.

Initialize lo=1/2, hi=2 and save the origin. On a successful midpoint threshold query set lo=b and save the feasible point; on FAIL set hi=min(hi,b+epsilon/4), valid by the preceding ball theorem. The width contracts by at least 3/4 whenever width>epsilon. On termination the saved rational feasible s has L>=OPT-epsilon. Each query's sufficient cut cap is now exactly floor(18432*d/epsilon^2)+1=O(n^2/epsilon^2), versus O(n^4/epsilon^2) for the earlier normalized-cut auxiliary-coordinate proof. O(log(1/epsilon)) queries; fixed dyadic precision O(log(d/epsilon)), rational PSD and separation normals polynomial bit complexity. This is an iteration bound, not total arithmetic complexity or measured runtime. Original Gram factorization, Gaussian sampling, frame compilation and energy transfer unchanged. The coarse ideal alpha 125139/200000 still gives normalized energy margin 7/5000000 over frozen 62569/100000.

## Diagnostics

Exact rational generated points inside the radius ball, every pair/triangle/star inequality, explicit squared Gram perturbation bound, positive-part star separation versus all subsets, exact cap identities, q=0 tight control at (s_ab,s_ak,s_bk)=(-1/9,-2/9,-2/9), and larger centered radius rejected by a positive pair coordinate. Tests are author-side V8 and not an actual QMC optimization benchmark or full solver validation; analytic universal arguments supply the proof. No new native receipts, independent review, or change to approximation endpoint. Existing human-contributor review and independently admitted native execution still needed.

Read with [implicit pair separation](PROOF.md), [original mathematical manuscript](https://github.com/zpsparks2026/optimizationproblems/blob/aa55de27443cece02055c1c319b74a828cb6213d/falsifai-research/c50a-quantum-max-cut/PROOF.md) and [coarse scalar proof](../coarse-certificate/PROOF.md). Run `node verify_projected.cjs` and compare stdout with `PROJECTED_RESULT.json`. Local author-side V8 only; standalone Node not yet executed.
