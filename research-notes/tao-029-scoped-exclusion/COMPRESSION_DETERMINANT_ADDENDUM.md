# Sharp trace-variance compression and anchored Gram-minor inequalities
Zach Sparks — falsIF.ai. December 11, 2026. GPT mathematical derivation and exact local replay. Inherited frame-variance cap: Claude S07 harmonic construction, GPT SOS and exact-minimum refinement, pinned at https://github.com/zpsparks2026/optimizationproblems/blob/3bc2aadfa18ade81a97cab90f58a7e71ec1ca345/research-notes/tao-029-scoped-exclusion/EXACT_MINIMUM_ADDENDUM.md . Standard matrix compression, elementary symmetric polynomials, Maclaurin's inequality, and Cauchy–Binet are used; no literature-priority claim. This is a necessary-condition theorem, not an improved kissing-number upper bound.

## Statement
Let F be a real symmetric 5 by 5 matrix, tr F=43, and tr((F-mI)^2)<=U, where m=43/5 and 0<=U<13. For any r-dimensional subspace W, 1<=r<=4, let B be the compression of F to W and d_r=sqrt(U(5-r)/(5r)). For every 1<=k<=r,
    binom(r,k)(m-d_r)^k <= e_k(B) <= binom(r,k)(m+d_r)^k.
Here e_k is the k-th elementary symmetric polynomial of the eigenvalues. Both endpoints are sharp over this trace-variance class of matrices (not necessarily over kissing frames).

For U=9649499849332599/800000000000000, the sharp full determinant lower endpoint is
    (m-sqrt(4U/5))(m+sqrt(U/20))^4,
strictly between 42465.84 and 42465.85. The upper endpoint is m^5.

## Proof of the compression theorem
Write F=mI+H, tr H=0. For every unit direction, the corresponding eigenvalue deviation is bounded by sqrt(4U/5): a centered five-spectrum with one coordinate h has sum of squares at least h^2+h^2/4 by Cauchy–Schwarz. Thus all eigenvalues of F, and all its compressions, exceed 5, since U<13 and m-sqrt(4*13/5)>5.

Write the compressed eigenvalues as m-d+z_i with sum z_i=0, w=sum z_i^2, and K=5r/(5-r). In a basis respecting W, the complementary block has trace rd, so its squared Frobenius norm is at least (rd)^2/(5-r). Dropping the nonnegative off-diagonal block energy gives w+K d^2<=U. Conversely any real d,z satisfying this constraint and sum z_i=0 is realized by the block diagonal matrix with complementary deviation rd/(5-r) times the identity. Its trace is 43 and its total variance is <=U. In particular its eigenvalues exceed 5. If d<0, replacing d by |d| with z fixed preserves feasibility and weakly decreases each compressed eigenvalue. For the minimum it therefore suffices to use 0<=d<=d_r. For U=0 all statements are immediate.

Put a=m-d and a0=m-d_r. For any z with a+z>=5 and a>=5, integrating the identity (1/(a+t)-1/a)=-t/(a(a+t)) along the segment from 0 to z gives
    log(a+z) >= log(a)+z/a-z^2/(10a).
Consequently log det B >= r log a-w/(10a). Also log(a/a0)>= (a-a0)/a=(d_r-d)/a, by integrating 1/t over [a0,a]. Since w<=K(d_r-d)(d_r+d), we get
    log det B-r log a0 >= (d_r-d)/a * (r-K(d_r+d)/10) >=0.
The last step follows from K*d_r/r=sqrt(5U/(r(5-r)))<=sqrt(65/4)<5. Hence det B>=a0^r. The arithmetic mean of the positive products of k eigenvalues is at least their geometric mean (each eigenvalue appears binom(r-1,k-1) times), so e_k(B)/binom(r,k)>=(det B)^(k/r)>=(m-d_r)^k. For the upper bound use Maclaurin, e_k(B)/binom(r,k)<=(tr B/r)^k<=(m+d_r)^k. Alternatively, pair averaging at fixed sum weakly increases e_k. Both equalities are attained in the matrix class by taking z=0 and d=+d_r or -d_r, with complementary block chosen as above.

## Full determinant at the inherited cap
The feasible centered eigenvalue ball is compact and all eigenvalues exceed 5. Any interior stationary point of the sum of logs with fixed sum has equal eigenvalues; that is the strict maximum for U>0. Thus the minimum occurs on the variance boundary. Gradients of the trace and variance equalities are independent there. Lagrange multipliers give 1/lambda_i=alpha+beta lambda_i, so there are at most two distinct eigenvalues, and there must be two. With k lower eigenvalues and 5-k higher ones, the only possibility is a=m-sqrt(U(5-k)/(5k)), b=m+sqrt(U k/(5(5-k))). The exact integer square-root brackets in the adjacent replay compare a^k b^(5-k) for k=1,2,3,4; the k=1 upper bracket is strictly below the other three lower brackets. This proves the stated minimum and exact decimal enclosure. AM–GM gives the upper bound.

## Transfer to anchored spherical-code Gram minors
Assume C is a hypothetical 43-point kissing code in R^5 and F=sum_x xx^T. In addition to the kissing conditions assume the inherited variance cap U above (the compression theorem itself holds for every matrix with that cap, regardless of its derivation). For an anchor index set A of s<=4 points, write g_A=det Gram(A), with empty determinant one. For s independent anchors let W=span(A)^perp, dimension r=5-s. For T a k-subset of the other points, Schur complementation gives g_{A union T}=g_A det Gram(P_W T). Summing over T and using Cauchy–Binet on the k-th elementary symmetric coefficient of the projected frame operator gives
    sum_{T: |T|=k, T intersect A empty} g_{A union T}=g_A e_k(F|_W).
If A is dependent both sides of the resulting inequalities are zero. Therefore for 1<=s<=4 and 1<=k<=5-s,
    binom(5-s,k)(m-d_{5-s})^k g_A <= sum_T g_{A union T}
       <= binom(5-s,k)(m+d_{5-s})^k g_A.
These are linear Gram-minor inequalities on anchored subset marginals, not merely a nonlinear constraint on aggregate averaged moments. For s=2,k=2, the exact rational weakened localizer is
    (8063/50) g_A <= sum_{|T|=2} g_{A union T} <= (5843/20) g_A.
For s=1,k=3, the analogous rational endpoints are 191534/100 and 329758/100. These already apply to four-point marginals; terms must use consistent unordered subset multiplicities, or be multiplied appropriately in ordered formulations. For s=0,k=5, Cauchy–Binet gives sum_{|T|=5} g_T=det F>42465.84, and Hadamard gives each g_T<=1; thus at least 42466 independent five-subsets. For a fixed independent anchor set of size s=1,2,3,4, the number of independent five-point completions is at least 3747,395,45,6 respectively, because each projected Gram determinant is at most one. Sharpness asserted only for the trace-variance matrix relaxation; no assertion of sharpness among spherical codes or of strict improvement on the full BV/Lasserre hierarchy.

## Reproducibility and status
Run node compression_replay.js. Directed rational square-root brackets and integer products prove all quoted numerical bounds; no floating-point decisions. Bareiss integer determinants replay the anchored identities on a fixed rational 12-vector frame (not a kissing-code witness), including dependent anchors. The separately executed Python Fraction/Gaussian-elimination replay agrees on 98 independent and 39 dependent anchor identities and 11509 Gram terms; D5 construction independently reproduces 780 pair checks. Three overstrong rounded endpoint mutations are rejected by the exact extremizer intervals. Rational spectrum controls are finite tests, not the proof. The analytic argument above provides universal transfer, and the inherited cap proof is linked rather than represented as independently kernel-certified. No actual new native execution, Governor release, independent external verification, catalogue entry or unrestricted record. Local work is provisional with respect to mandatory native integration. Independent native admission and existing measured S192/full-project host execution remain outstanding.
