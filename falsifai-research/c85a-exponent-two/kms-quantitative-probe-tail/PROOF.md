# Dimension-uniform quantitative orthogonal-probe tail for the actual penultimate source

Zach Sparks (falsIF.ai), analytical derivation and same-agent exact controls by GPT-6.2, 21 December 2026. Amendment C scoped companion; not a new universal exponent, independent verification, native execution, kernel certification or Governor release. Inherits the pinned [C030 fixed point](../PROOF.md), [terminal law and orthogonal norms](../kms-terminal-evaluation/PROOF.md), [interval calculus](../kms-interval-calculus/PROOF.md) and [all-n penultimate correction](../kms-all-n-penultimate-probe/PROOF.md) at parent db07fafe99ac6ec947655842e4db0ed860019ebf. Uses standard Bernstein approximation, Markov inequality, orthogonal projection and cylinder estimates. No novelty claim for those tools.

## 1. Normalize the actual source

For n>=4 set a'=(3n-2)/(4n), c'=1-a', T(z)=(8n/3)(z+1/2), F(T)=(3/4)T[(n-1)-T/4], and c=1/4. The prior exact corrected operator identity gives
    h(J2 P)=n^2 integral f_n(z) P(z) dmu(z),
    f_n(z)=F(T(z))/n^2 + 1_[0,c](z)[a'(n-2)T(4z)/4-c'F(T(4z))]/n^2.
The normalized terminal measure mu has the two cylinder maps U(z)=1/4+3z/4 and V(z)=z/4 with respective weights t and t^2, t=(sqrt(5)-1)/2; it has no atoms. The choice of endpoint convention for the density does not affect integrals. We use the displayed left-limit convention in Bernstein sampling.

Write F0(z)=2(z+1/2)[1-1/n-(2/3)(z+1/2)]. On [0,1], |F0|<=3 and |F0'|<=5/2, because T/n lies in [4/3,4] and F0'=2(1-1/n-(4/3)(z+1/2)). On the left interval the added term has absolute value at most 3/4+9/8 and derivative at most 2+15/4; the right interval has no added term. Thus ||f_n||_infty<=5 and each branch has Lipschitz constant <=9, uniformly in n. The actual left-minus-right jump is
    J_n=a'(1-2/n)+3c'/n = a'+(3-5a')/n,
    5/16 <= J_n <= 3/4.
The lower bound uses a'>=5/8 and 1-2/n>=1/2; the upper uses 3-5a'<0. In particular |f_n(y)-f_n(z)|<=9|y-z|+(3/4)1_{cross}, where cross means y,z lie on different branches (endpoint convention as above).

## 2. Lower bound on the entire orthogonal tail

Let p_j be the monic orthogonal polynomials of mu, H_j=integral p_j^2 dmu, e_j=p_j/sqrt(H_j). Define q_j(n)=integral f_n e_j dmu and
    E_m(n)=inf_(deg P<=m)||f_n-P||_L2(mu)=(sum_(j>m)|q_j(n)|^2)^(1/2).
Parseval holds by full support and density of polynomials. For m>=1 let P be the real orthogonal projection of f_n onto degree <=m. Then ||P||_2<=||f_n||_2<=5. The inherited interval mass and Markov argument yields ||P||_[0,1]<=64 m^2||P||_2<=320 m^2, hence ||P'||_infty<=640 m^4.

Put eta=1/(8192 m^4). At c at least one of the two one-sided f_n values differs from P(c) by >=5/32. Throughout the corresponding adjacent interval of length eta, the discrepancy remains >=1/16, since (640m^4+9)eta<=649/8192<3/32.

Each such adjacent interval has mu-mass >=eta^2/16. Indeed the left contains the cylinder V U^k([0,1]) where k is the first integer with length <=eta, so its length is >3eta/4; the right contains U V^k([0,1]) with length >eta/4. Each cylinder has mass at least length squared since both symbol probabilities exceed their contraction lengths squared. This proves
    E_m(n) >= eta/64 = 2^(-19) m^(-4)   (n>=4,m>=1).
This is uniform in n, unlike the earlier fixed-dimension limsup. It is a bound on an entire normalized L2 tail, not on each individual coefficient.

## 3. Explicit upper approximation and finite window detection

For 0<s<=1, mu([0,s])<=2 sqrt(s) and mu([1-s,1])<=2 sqrt(s). For the first, choose k>=0 with 4^(-k-1)<s<=4^(-k), so the containing endpoint cylinder has mass (t^2)^k<=2^(-k)<2sqrt(s). For the second use (3/4)^(k+1)<s<=(3/4)^k and mass t^k<=(3/4)^(k/2)<2sqrt(s). Nonatomic endpoints handle equality at the cylinder boundaries. Pulling these two estimates back through V and U gives
    mu({|z-c|<=r})<=4 sqrt(r)
for 0<r<=1/4, and trivially for larger r.

For N>=1 let B_N f_n(z)=E[f_n(Y/N)] where Y is binomial(N,z); this is a degree <=N polynomial using the values on the uniform grid. Write d=|z-c|, r=N^(-1/2), and P_cross(z) for the probability of crossing the discontinuity from z to Y/N. The single-point z=c is mu-null. Variance gives E|Y/N-z|<=1/(2sqrt(N)) and P_cross<=min(1,1/(4N d^2)). Hence
    |B_N f_n-f_n|<=9/(2sqrt(N))+(3/4)P_cross.
The central interval d<=r contributes at most 4sqrt(r) to integral P_cross^2 dmu. On dyadic annulus 2^k r<d<=2^(k+1)r, k>=0, use probability <=1/(4*4^k) and mass <=4*sqrt(2^(k+1)r). The sum of these annulus bounds is <=sqrt(r) times (sqrt(2)/4)/(1-2^(-7/2))<sqrt(r); for the last inequality sqrt(2)<3/2 and 2^(-7/2)<1/8 suffice. Thus ||P_cross||_2<=sqrt(5) N^(-1/8). In particular
    E_N(n) <= 7 N^(-1/8).
Take the explicit integer N=2^184 m^32, so E_N<2^(-20)m^(-4). Subtracting the squared tails shows
    sum_(m<j<=N)|q_j(n)|^2 >= (3/4)2^(-38)m^(-8).
Consequently some j in (m,N] satisfies |q_j(n)|>=2^(-20)m^(-4) N^(-1/2). The inherited monic norm lower bound sqrt(H_j)>=4^(-j)/(32j^2) now gives the actual operator probe estimate
    |h(J2 p_j)| >= n^2 2^(-25) m^(-4) N^(-1/2) j^(-2) 4^(-j).
All constants, including the enormous conservative polynomial window, are dimension-independent. This proves explicit finite-window noncancellation for the actual normalized penultimate functional, not merely pointwise-in-n asymptotic nonvanishing. It does not establish noncancellation for the full outer residual, a practical low-degree witness, or a universal exponent improvement. The degree window is very coarse; no claim of sharpness.

## 4. Reproduction, comparison, and native boundary

Run node check.js (standard BigInt, no dependencies). The sampled dimensions and interval grids test the exact density, derivative and jump formulas and the scalar constants; these checks do not replace the universal derivation. Source C030 reaudited at its original 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9: weighted TL=I-E, 32n invariant ball, nonlinear Lipschitz 1040/4096, residual and arbitrary infinite-H transfer consistent. The catalogue lists 2* (PR681 merged 2026-12-11); unstarred upper 4; PR803 open, claims exponent one by fixed K, not the exact log endpoint. Targeted Feng query empty, nonexhaustive. No new amendment A bound. Native exact C039 five-target and C048 controls still require independent admission and measured authorized full-project host with confirmed included allowance. No new dispatch, certification, Governor release or spend.
