# Finite-prefix inverse recurrence: sharp scalar transfer and a robust radius gate

Zach Sparks (falsIF.ai); GPT-6.2 derivation and same-agent exact tests, 19 December 2026 Central / 20 December UTC. Scoped conventional analysis for review; not an independently verified result, new catalogue exponent, native execution or Governor release. This follows our [full Gevrey note](https://github.com/zpsparks2026/optimizationproblems/tree/d498e937d89aadbed647f093db148c2373cf7872/falsifai-research/c85a-exponent-two/gevrey-full/) and the differential matching equation of [André Röhrig, PR803](https://github.com/teorth/optimizationproblems/pull/803). No third-party source code redistributed or priority claim.

## 1. Truncated normed algebra

Let A be a nonzero normalized unital complex Banach algebra. Let n>=2, tau=1/n, r>0, and use A[z]/(z^(n+1)), with central z and norm ||Y||_r=sum_(k=0)^n r^k ||Y_k||. This norm is submultiplicative. The derivation delta=tau z^3 d/dz descends to the quotient since the discarded ideal is invariant. For F0=I, H=F^-1 exists in the quotient by finite geometric inversion. Let

 R=(u+zv+z^2 I)F-delta F-F(u+zw).

The reverse defect is exactly

 S=(u+zw)H-delta H-H(u+zv+z^2 I)=-H R H,

by the product rule; hence ||S||_r <= ||H||_r^2 ||R||_r. No commutativity of u,v,w,F,H assumed. If ||F-I||_r<=theta<1 then ||H||_r<=1/(1-theta); otherwise use an actual bound on H.

Write a=||ad_u||, b=||v||+||w||, and choose nonnegative A0>=a/r^2, B0>=b/r with A0+B0>0. Set x_k=r^k||H_k||, s_k=r^(k+2)||S_(k+2)||. Comparing coefficient k+2 in S gives, for 0<=k<=n-2,

 (1+k/n) x_k <= B0 x_(k+1)+A0 x_(k+2)+s_k/r^2.

The inverse has 1+k/n, while the forward F has |1-k/n|. Put d_k=1+k/n, M_k=[[B0/d_k,A0/d_k],[1,0]], t_k=s_k/(r^2 d_k). Thus (x_k,x_(k+1))^T <= M_k (x_(k+1),x_(k+2))^T+t_k e1 componentwise.

## 2. Exact Perron transfer and scalar-sharp rate

Let q_k>0 be any nonincreasing sequence for k=0,...,n-2 with d_k q_k^2 >= B0 q_k+A0. Write w_k=(q_k,1)^T, P_j=prod_(k=0)^(j-1) q_k, P_0=1, K=max(1,q_0) max(1,1/q_(n-2)). Since M_k w_k<=q_k w_k and w_(k+1)<=w_k, ordered products M_0...M_(j-1) take w_(j-1) to at most P_j w_0. Any nonnegative vector bounded by C in each coordinate is <=C max(1,1/q_(n-2)) w_(j-1). Its image has first coordinate <=K C P_j, including j=0. Iteration yields, with C=max(x_(n-1),x_n),

 1=x_0 <= K [ C P_(n-1) + sum_(j=0)^(n-2) t_j P_j ]
 <= K [ C P_(n-1) + r^(-2) (max_(0<=j<=n-2) P_j) ||H||_r^2 ||R||_r ]. (T)

This is a universal finite-prefix necessary condition, not sufficient for operator existence.

Use exact positive root q_k=lambda(k/n), where

 lambda(t)=(B0+sqrt(B0^2+4A0(1+t)))/(2(1+t)).

It is positive and decreasing, including A0=0 or B0=0 but not both. Now M_k w_k=q_k w_k and w_(k+1)>=(q_(k+1)/q_k) w_k. Hence for j>=1,

 (q_(j-1)/q_0) P_j w_0 <= M_0...M_(j-1) w_(j-1) <= P_j w_0.

The rate is sharp for the nonnegative scalar envelope up to fixed constants, not necessarily realized by noncommutative coefficients. Set L=lambda(0), l=lambda(1)>0, I=integral_0^1 log lambda(t) dt. By monotonicity, left Riemann sums differ from the integral by at most (log L-log l)/n; deletion of final interval costs at most max(|log L|,|log l|)/n. Thus P_(n-1)=exp(n I+O(1)). Also max_j P_j <= (L/l) exp(n J), where J=max_(0<=t<=1) integral_0^t log lambda(s) ds>=0. Constants independent of n. Changing variables 1+t=B0/lambda+A0/lambda^2 and integrating by parts gives

 I=2 log l-log L+B0/l+A0/(2 l^2)-B0/L-A0/(2 L^2).

For fixed r and majorants, I<0 excludes uniformly bounded inverse radius norms with exact prefixes for arbitrarily large n; more generally (T) excludes defects o(exp(-n J)) with uniformly bounded ||H||_r. This can exclude cases with lambda(0)>1, so initial row contraction is not required.

## 3. Rational concrete certificate

For n=4m and A0<=1/4, B0<=1, choose q_k successively 5/4, 1, 7/8, 4/5 on consecutive length-m blocks (last block has m-1 used rows). For m>=2, the lower endpoints t=0,1/4,1/2,3/4 verify d q^2>=q+1/4 exactly; monotonicity verifies every row. With K=25/16, P_(n-1)=(5/4)(7/8)^m, and max prefix P<= (5/4)^m, equation (T) implies

 1 <= (125/64) C (7/8)^m + (25/(16 r^2)) ||H||_r^2 (5/4)^m ||R||_r.

For m=1 the same constant K is a valid upper bound even though the last block is unused. A family with a/r^2<=1/4, b/r<=1, uniform ||H||_r and defects o((4/5)^m) is impossible, including exact truncations, despite A0+B0=5/4>1. A negative control for proposed uniform-radius inner geometry, complementary to fixed-tau full-series divergence. It does not exclude arbitrary smaller radii or imply an m_H lower bound from norm product alone. Scalar feasibility is not operator existence. No new A-eligible catalogue bound.

## 4. Reproduction and review

Run node check.js. Exact rational tests verify supersolution rows, ordered product row bound, inhomogeneous recurrence, and two-sided scalar Perron comparison in a rational root subcase. Wrong flat q and omitted-residual controls reject. Modular 2x2 coefficient rings with seeded noncommuting F and genuine nonzero defects check S=-HRH and reject the wrong sign. These are same-agent supplemental finite checks, not independent mathematical or native verification. Universal proof is the normed quotient and ordered-positive-product argument. Scope requires no full formal solution and does not infer an endpoint obstruction outside its radius hypotheses.
