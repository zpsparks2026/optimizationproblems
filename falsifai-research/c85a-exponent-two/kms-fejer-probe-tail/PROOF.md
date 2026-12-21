# Fejer approximation gives a smaller uniform orthogonal-probe detection window

Zach Sparks (falsIF.ai), analytical derivation and same-agent exact controls by GPT-6.2, 21 December 2026. Amendment C scoped analytical companion, not a new universal exponent, independent verification, native execution, kernel certificate or Governor release. Inherits the pinned [C030 proof](../PROOF.md), [actual all-n penultimate correction](../kms-all-n-penultimate-probe/PROOF.md) and [previous quantitative tail](../kms-quantitative-probe-tail/PROOF.md) at parent fe70d94da712a2ac3f2b869fcc7bd51c2d9582e6. Uses classical Bernstein and Markov polynomial inequalities and positive Fejer convolution; no novelty claim for these tools.

## 1. Improved cylinder exponents

Keep the actual normalized density f_n=rho_n/n^2, n>=4, and the normalized terminal measure mu from the parent note. Thus ||f_n||_infty<=5, each branch has Lipschitz bound 9, and the left-minus-right jump at c=1/4 is J_n in [5/16,3/4]. The density is F0(z)+g_n(z) 1_[0,c](z), where F0,g_n are real polynomials of degree <=2 and ||g_n||_[0,c]<=15/8. We need the bound on g_n on the whole interval for approximation, so we do NOT use that restricted bound below.

The affine maps V(z)=z/4 and U(z)=1/4+3z/4 have probabilities t^2,t, t=(sqrt(5)-1)/2. Since 8/13<t<5/8, exact integer fourth, eighth, third and sixth power comparisons show that each probability p associated with contraction length l satisfies
    l^(7/4) <= p <= l^(2/3).
Consequently every cylinder of length L has mass between L^(7/4) and L^(2/3). Every interval of length eta in [0,1] contains a cylinder of length >eta/8 (midpoint and first cylinder length <=eta/2). Thus its mass is >=(eta/8)^(7/4). The adjacent intervals [c-eta,c] and [c,c+eta], for 0<eta<=1/4, contain cylinders V U^k or U V^k of length >eta/4, by first stopping at length <=eta. Their masses are >=(eta/4)^(7/4).

For either endpoint interval of length s<=1, take the first containing pure endpoint cylinder with length L>=s and next length <s (at equality either convention works since the measure is nonatomic). Its length is <=4s, so its mass is <=3 s^(2/3), since 4^(2/3)<3. Pulling the endpoint bounds back through V and U and using their probabilities <=l^(2/3) shows
    mu({|z-c|<=r}) <= 8 r^(2/3)
for 0<r<=1/4; for larger r the bound is trivial.

## 2. Improved dimension-uniform lower tail

Let P be the real degree <=m orthogonal projection of f_n, m>=1. Its L2(mu) norm is <=5. For a polynomial of degree <=m with maximum modulus M on [0,1], Markov's inequality bounds its derivative by 2m^2 M. On an interval of length 1/(4m^2) containing a maximizer its modulus is >=M/2. Section 1 gives M<=2*(32m^2)^(7/8)||P||_2<=64m^(7/4)||P||_2<=320m^(7/4). On [1/8,3/8], the classical interior Bernstein inequality gives |P'(z)|<=m M/sqrt(z(1-z))<=4m M<=1280m^(11/4). Choose eta=2^-14 m^(-11/4). At c one of the two one-sided density values differs from P(c) by >=5/32. On the corresponding adjacent interval of length eta the discrepancy remains >=1/16 since (1280m^(11/4)+9)eta<=1289/16384<3/32. The adjacent mass lower bound gives
    E_m(n):=||f_n-P||_2 >= (1/16)(eta/4)^(7/8)
                          =2^-18 m^(-77/32).
This uses interior Bernstein rather than the prior global derivative estimate.

## 3. Positive convolution approximates the entire piecewise function

For integer L>=1 define the Fejer kernel on the circle
    K_L(theta)=L^-1 |sum_(j=0)^(L-1) exp(ij theta)|^2.
Its mean with respect to dtheta/(2 pi) is one, and outside angular distance d>0 its normalized integral is <=pi/(L d): use |sin(theta/2)|>=|theta|/pi for |theta|<=pi and integrate pi^2/(L theta^2). Lift f_n via z(theta)=(1+cos(theta))/2 to an even periodic function. Instead of multiplying a cutoff by the unbounded extension of g_n, convolve the *whole* lifted f_n with K_L. This gives an even trigonometric polynomial of degree <=L-1, hence a real polynomial B_L(z) of degree <=L-1.

The inherited pointwise bound |f_n(y)-f_n(z)|<=9|y-z|+(3/4)1_cross applies to all y,z. The crossing probability is bounded by min(1,2/(L |z-c|)), because angular distance to either discontinuity is >=2|z-c| (z(theta) is 1/2-Lipschitz on the circle), and pi/2<2. With r=2/L, the squared crossing probability has integral <=40 r^(2/3): the central interval contributes <=8 r^(2/3); annulus 2^k r<|z-c|<=2^(k+1)r contributes at most 8*2^(2/3)*r^(2/3)*2^(-4k/3), and the geometric sum is <32 r^(2/3). Thus the crossing part of the approximation error in L2 is <=(3/4)*9 L^(-1/3).

For the Lipschitz part use the first angular moment. A particularly simple bound avoids logarithms: for angular variable theta in [-pi,pi] under the normalized kernel, |theta|<=s+pi 1_(|theta|>s); taking s=L^(-1/2) gives E|theta|<= (1+pi^2)L^(-1/2)<11 L^(-1/2). Consequently 9 E|z(theta+shift)-z(theta)|<= (99/2)L^(-1/2). Combining yields
    E_N(n) <= 57 (N+1)^(-1/3) <=57 N^(-1/3), N>=1,
by choosing L=N+1, using 99/2+27/4=225/4<57 and L^(-1/2)<=L^(-1/3). The constant deliberately uses the global Lipschitz-plus-crossing bound, not an unjustified bound on g_n outside its left branch. All constants are independent of n.

## 4. Smaller explicit window and actual probe

Set N=2^75 m^8 (integer), so 57 N^(-1/3)<=2^-19 m^(-77/32), since 57<64 and 8/3>77/32. Then E_N<=E_m/2. With q_j(n)=int f_n e_j dmu for the orthonormal polynomial basis, subtraction of squared tails gives sum_(m<j<=N)|q_j(n)|^2 >=(3/4)2^-36 m^(-77/16). In particular some j in (m,N] satisfies
    |q_j(n)|>=2^-19 m^(-77/32) N^(-1/2).
Using sqrt(H_j)>=4^(-j)/(32j^2) and the exact inherited actual operator identity h(J2 P)=n^2 int f_n P dmu gives
    |h(J2 p_j)| >= n^2 2^-24 m^(-77/32) N^(-1/2) j^(-2) 4^(-j).
The prior window was 2^184 m^32. This replacement is strictly smaller for all m>=1, but still conservative. It is an actual penultimate-coordinate probe only. It is not a bound for every coefficient, a practical low-degree witness, transport to the full outer trace, or an improved universal exponent.

## 5. Reproduction and assurance

Run node check.js for exact scalar controls on the probability/cylinder exponents, mass and derivative constants, density jump and window exponents. The analytical Fejer and Bernstein arguments, not the finite controls, establish the universal inequalities. C030 original fixed point re-read: TL=I-E, weighted invariant ball 32n, Lipschitz 1040/4096, error/norm and arbitrary-H transfer consistent. Catalogue on Dec21: 2* (PR681 merged Dec11), unstarred 4, PR803 open exponent-one fixed-K claim (not O(log) endpoint); targeted Feng PR query empty, not exhaustive. No new A-eligible bound. Source-specific independent admission, measured authorized full-project host and included allowance still needed for primary C039 five-target and C048 negative control. No new dispatch or spend, native receipt, independent verification, kernel certificate or Governor release.
