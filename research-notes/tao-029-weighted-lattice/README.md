# Weighted joint lattice obstruction for residual kissing configurations in dimension five

Zach Sparks — falsIF.ai, 20 December 2026. Research assisted by GPT-6.2. This is a conventional scoped necessary condition, not an unrestricted kissing-number improvement, priority claim, full kernel proof, independent external review, or Governor release. It extends our prior weighted harmonic and ternary rounding arguments (L28 and the L27 aggregate proof), including the shared budget, to arbitrary numbers of representatives below 21 and correlated integer contrasts. Standard spherical harmonic positivity is inherited; no third-party data are redistributed.

## Theorem

Let 1 <= m < 21, with unit vectors x_i in R^5 satisfying |x_i dot x_k| <= 1/2 for distinct i,k. Let unit residual vectors r_j have |x_i dot r_j| <= 1/2. No restriction on residual-residual inner products is required for the necessary condition. In a kissing configuration with m antipodal pairs these signed constraints hold for their representatives and any remaining points. Set G_jk=r_j dot r_k, f(t)=t^4-t^2/4, beta=5/12, and take any nonnegative weights w_j with sum w=21-m=s. Define

 E = sum_jk w_j w_k f(G_jk) - 3s/4,
 d_j = 21/5 - sum_k w_k G_jk^2.

Necessarily E>=0 (the previous weighted energy constraint). For any nonzero integer vector l supported on positive weights, put k=gcd(|l_j|), W=max_{l_j !=0}|l_j|/w_j and C=sum_jk l_j l_k (G_jk^2-1/5)>=0. Then

 dist(sum_j l_j d_j, (k/4) Z) <= B(E,C,W),

where

 B = 4 W E + 3C/(20 W)   if C <= (80/3) W^2 E,
 B = sqrt(12 C E/5)        otherwise.

This holds for every such l, including signed combinations. No signed weights are used in the nonnegative energy discarding step. With rational G and w the squared distance and squared bound are rational, so strict failure can be certified without evaluating radicals.

## Proof

Use the standard normalized degree-two and degree-four harmonic positive kernels on S^4, in the equivalent unnormalized form k2(t)=t^2-1/5 and k4(t)=t^4-(2/3)t^2+1/21. They satisfy f(t)-1/28=beta*k2(t)+k4(t). For explicit tensor realization, A(v)=vv^T-I/5 and H(v)=v^tensor4-(1/9)sym6(delta tensor v tensor v)+(1/63)sym3(delta tensor delta); the respective traces of the three unscaled terms are vv^T, 9vv^T+delta, and 7delta. Thus H is traceless and <H(v),H(u)>=k4(v dot u), while <A(v),A(u)>=k2(v dot u). Credit Delsarte–Goethals–Seidel (1977), and our preceding scoped harmonic proofs.

Give every x_i weight one, and every r_j weight w_j. Total mass is 21. Let F=sum_i x_i x_i^T + sum_j w_j r_j r_j^T, A=F-(21/5)I, K=sum_i H(x_i)+sum_j w_j H(r_j), and g(t)=-f(t)=t^2(1/4-t^2). The exact expansion of the two positive kernels gives

 E = beta ||A||_F^2 + ||K||^2 + 2 sum_{i<k} g(x_i dot x_k) + 2 sum_{i,j} w_j g(x_i dot r_j).

The diagonal representative contribution is 3m/4, while the constant term is 21^2/28=63/4, explaining the subtraction 3s/4 in E. All displayed terms are nonnegative by the signed constraints. In particular E>=0 and beta||A||^2<=E.

Let D_j=sum_i (x_i dot r_j)^2 = d_j+<A,r_j r_j^T-I/5>, since trace A=0. For each squared inner product u in [0,1/4], round to the nearer of 0 and 1/4 (either at a tie). The absolute rounding error is min(u,1/4-u)<=8u(1/4-u): the larger of u and 1/4-u is at least 1/8. Therefore for some integers n_j in [0,m],

 sum_j w_j |D_j-n_j/4| <= 8 sum_ij w_j g(x_i dot r_j) <= 4(E-beta||A||^2).

This is the same error budget as the frame error, not an additional independent allowance. For the signed contrast l, set T=sum_j l_j (r_j r_j^T-I/5). Then ||T||^2=C. By Cauchy–Schwarz and the weighted triangle inequality,

 |sum_j l_j (n_j/4-d_j)| <= sqrt(C) a + 4W(E-beta a^2),  a=||A||, 0<=a<=sqrt(E/beta).

The left side is at least the distance to (k/4)Z, because sum l_j n_j is a multiple of k. Maximize the concave quadratic in a on the displayed interval. Its stationary point is sqrt(C)/(8W beta). If it lies inside, equivalently C<=64W^2 beta E=(80/3)W^2 E, its value is 4WE+C/(16W beta)=4WE+3C/(20W). Otherwise the maximum is at sqrt(E/beta) and equals sqrt(12CE/5). This proves the stated necessary condition, including endpoints and C=0 or E=0.

## Exact full-rank example and robust box

The five residuals have unit-diagonal Gram matrix equal to the following integer matrix divided by 10^6:

    1000000   479920  -717209  -898000   140387
     479920  1000000   253815  -810863  -797862
    -717209   253815  1000000   338901  -775386
    -898000  -810863   338901  1000000   305223
     140387  -797862  -775386   305223  1000000

All offdiagonal entries are <=1/2 and G-(1/10^6)I is positive definite (all 31 nonempty principal minors checked exactly); hence these are valid rank-five residual Gram data. For m=18, take w=(3/5,...,3/5) and l=(1,0,-1,0,1). The checker gives E=39205523323485369342459/6250000000000000000000000>0, C=76024077773/125000000000, W=5/3, and distance=124032119189/1000000000000. The positive squared gap D^2-B^2 is 6081713610721671595224465401308579/976562500000000000000000000000000000. Each of the five single-coordinate lattice tests passes (does not exclude this center), while six of the 121 nonzero sign-reduced ternary contrasts exclude it.

Every unit-diagonal physical residual Gram within entrywise epsilon=1/10000 of the displayed center is also excluded. On [-1,1], |f'|<=7/2 and |(t^2)'|<=2. Keeping the same weights and contrast gives E<=E_center+(126/5)epsilon, C<=C_center+12epsilon, and distance>=D_center-(72/5)epsilon. B is nondecreasing in E,C for nonnegative arguments directly from its maximizing representation. If E<0 the earlier energy inequality already fails; otherwise evaluate B at the upper endpoints. The exact remaining squared gap is 210412218037697253976252733941416385331092591/97656250000000000000000000000000000000000000000>0. This is a continuous box proof, not sampling. The center lies outside frozen L27's .043 vector neighborhood: its dot -0.898 differs from every regular-template dot by more than 2*.043 (the template minimum is >-0.81). All eigenvalues exceed 10^-6, so the prior near-planar spectral cutoff alone does not exclude it.

Important overlap: the earlier L28 copositivity condition also excludes this particular center, with normalized weights (207,224,244,134,191)/1000 and exact negative value -1573452820490601293809959041/500000000000000000000000000000. Thus the example demonstrates strict gain over uniform energy and individual lattice contrasts, NOT expanded coverage beyond the union of previous cuts. The general theorem extends to m other than 18, but no closure of any full residual stratum is claimed.

## Reproduction and limits

Run node replay.js (standard BigInt only). It uses rational Gaussian elimination to verify all 31 shifted principal minors, enumerates 121 sign-reduced ternary contrasts and replays the exact robust box. It checks the overlap with L28 and 624 nonzero signed integer contrasts on a genuine D5 40-point control with 18 selected antipodal lines and four remaining points. The local Python Fraction implementation separately used permutation determinants and 1001 exact quantizer grid controls; the analytic inequality above, not the grid, proves the continuum. Candidate discovery used floating-point perturbations of planar configurations, but no numeric sample is a proof. No third-party input files or code are required. All claims are about necessary conditions for signed-separated representatives, not arbitrary 43-point codes or an actual 41-point witness.

Tao's catalogue https://teorth.github.io/optimizationproblems/constants/29a.html still lists 40–44; Tomar's October 2026 preprint https://www.mefyi.com/papers/kissing-numbers-five-seven/ reports the stronger unrestricted upper bound 43. Nyam-Osor's November 2026 exact structural bound reports at most five exact antipodal pairs for 43 points (https://aixiv.online/abs/2611.01607). No stronger unrestricted bound or catalogue submission is made. Native independent admission, actual falsIF.ai execution and full universal theorem formalization remain pending.
