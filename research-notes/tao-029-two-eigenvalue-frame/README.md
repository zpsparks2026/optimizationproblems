# Two-smallest-eigenvalue frame exclusion and typed energy cut (scoped)
Zach Sparks — falsIF.ai; GPT-6.2 mathematical derivation and exact regression checks. December 15, 2026. No external independent verification, native execution or unrestricted record claimed.

## Theorem and proof
Let C be a finite kissing configuration of unit vectors in R^5, and remove ten distinct anchors. Suppose every residual point x obeys |(Tx)_i| <= 1 for i=1,...,5, for a real linear map T. Let A=T^t T and suppose its two smallest eigenvalues are bounded below by L and M respectively, with 0<L<=M. If
    min{(3/2)(L+M), 6L} > 10,
then |C| <= 42.

Partition the residuals by their 32 coordinate sign patterns under T, assigning zero to the positive sign. If distinct x,y occupy one cell, put c=x.y <= 1/2. Since L>0, T is injective and c=-1 is impossible in the same sign cell: Tx=-Ty and matching signs force Tx=0. Also c<1. Let r=1-c, so 1/2<=r<2. The normalized vectors e+=(x+y)/sqrt(2(1+c)) and e-=(x-y)/sqrt(2(1-c)) are orthonormal. Put p=e+^t A e+, q=e-^t A e-. Both are at least L, and p+q >= L+M: in an orthonormal eigenbasis, the sum of squared projections of e+,e- on each basis vector is in [0,1], and these weights total two, so their weighted eigenvalue sum is at least the sum of the two smallest eigenvalues.

Write a_i=|(Tx)_i|, b_i=|(Ty)_i|, both in [0,1]. The coordinate inequality a_i^2+b_i^2-a_i b_i <= max(a_i,b_i)^2 <= 1 follows by considering a_i>=b_i and the reverse. Hence
    S+D := ||Tx||^2+||Ty||^2+||T(x-y)||^2
         = 2 sum_i(a_i^2+b_i^2-a_i b_i) <= 10.
But from the orthonormal sum/difference variables,
    S+D = (2-r)p+3r q
        = (2-r)(p+q)+(4r-2)q
        >= (2-r)(L+M)+(4r-2)L
        = (2-r)M+3rL
        >= min{(3/2)(L+M),6L}.
All coefficients used in the inequality are nonnegative because 1/2<=r<=2. Contradiction. At most one residual per sign cell, hence 32 residuals and ten anchors, proving the result. This is a continuous proof, not a grid argument.

## Five exact antipodal pairs
For anchors ±u_i with unit u_i, choose (Tx)_i=2u_i.x. Let G=(u_i.u_j), with ordered eigenvalues lambda_1<=...<=lambda_5. A and 4G have equal spectra (square map, including singular cases); trace G=5. If lambda_1+lambda_2>5/3 then 5>=lambda_1+4lambda_2>20/3-3lambda_1, giving lambda_1>5/9. With L=4lambda_1, M=4lambda_2 both conditions of the theorem hold. Therefore every 43-point code containing five antipodal pairs must satisfy
    lambda_1(G)+lambda_2(G) <= 5/3.

This is strictly additional to the preceding smallest-eigenvalue deficit criterion. Example G=(11I-J)/10 has diagonal 1 and off-diagonal -1/10, spectrum (3/5,11/10,11/10,11/10,11/10). It is positive definite and realized by five unit vectors in R^5 (spectral square root); all ten signed anchors obey the kissing constraint. The new sum 17/10 exceeds 5/3, but the previous minimum threshold (5-2sqrt(3))/2 is larger than 3/5. This example also fails the older elementary weighted-frame criterion: for weights w_i>0, the unit physical eigenvector associated with the all-ones Gram eigenvector has squared inner product 3/25 with each u_i. Thus the weighted frame minimum is <=(3/25)sum w_i, and (3/2)lambda <= (9/50)sum w_i < (1/4)sum w_i, so that criterion cannot hold for any such weights. This demonstrates improvement over these specific prior elementary criteria only, not a novelty claim relative to all literature.

## Stronger aggregate energy and typed moment
Combine the sum constraint with the earlier proven minimum criterion lambda_1 <= (5-2sqrt(3))/2; proof and exact source at https://github.com/zpsparks2026/optimizationproblems/blob/a0f589c5492c16cd0145b70a43aba5d53927f1ea/research-notes/tao-029-deficit-frame/README.md . Write d=1-lambda_1, s=2-lambda_1-lambda_2. Then d>=d0=sqrt(3)-3/2 and s>=s0=1/3. The remaining three eigenvalue deviations sum to s; Cauchy-Schwarz gives
    E := sum_{i<j} G_ij^2 = tr((G-I)^2)/2 >= F(d,s)
    F(d,s) = [d^2+(s-d)^2+s^2/3]/2.
At (d0,s0) both partial derivatives 2d0-s0 and 4s0/3-d0 are positive (5/3<sqrt(3)<7/4 suffices for the second, sqrt(3)>5/3 for the first). F is a convex quadratic; expanding about (d0,s0), the remaining quadratic is F(d-d0,s-s0)>=0. Therefore F(d,s)>=F(d0,s0)=629/108-10sqrt(3)/3 > 1/20. The strict final comparison follows from (1559/270)^2 - 100/3 = 481/72900 > 0. A rational proof using d>=23/100 (sqrt(3)>173/100) gives F>=13583/270000>1/20 independently of radical arithmetic.

For P the ten signed anchors, sum_{x,y in P} (x.y)^2=20+8E (ordered, including diagonals; each pair of lines contributes eight terms). Thus for a 43-point code with five antipodal pairs,
    sum_{x,y in P} (x.y)^2 > 102/5.
Equivalently, with the standard normalized degree-2 Gegenbauer polynomial in dimension five, Q_2(t)=(5t^2-1)/4,
    sum_{x,y in P} Q_2(x.y) > 1/2.
A typed fixed-N relaxation can impose the closed necessary inequality >=1/2 on this paired/paired moment (or the corresponding >=102/5 second moment), if its paired type is exactly the ten signed anchors and its normalization includes all ordered terms. With diagonals excluded, subtract 10 from the moment, giving >=52/5. This is not a new SDP infeasibility certificate; no claim that these cuts already exclude the remaining branch or are independent of every existing SDP constraint. Zero through four exact antipodal pairs remain untouched.

## Reproducibility and comparisons
Run node verify.js; compare OBSERVED.json. The exact integer regressions check the scalar bound/equality, two cases of the Rayleigh lower-bound identity, a negative equicorrelation Gram spectrum and exact energy comparisons; they are not the universal proof. Negative controls include a spectrum insufficient for the sum criterion, the strict boundary, and the sum-only energy bound 5/108 below 1/20. The explicit example is a ten-anchor witness, NOT a 43-point code.

External comparisons as read 15 December 2026: Tao catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44; Tomar October 27 2026 preprint https://www.mefyi.com/papers/kissing-numbers-five-seven/ reports unrestricted <=43; Nyam-Osor November 2026 https://aixiv.online/abs/2611.02115 reports exclusion of six exact pairs but not five. No stricter Feng same-scope result located in targeted search, not exhaustive. No third-party data republished. Native substantive independent admission, execution, external verification and kernel proof remain outstanding. No claim of Governor release.
