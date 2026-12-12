# Shifted-Gaussian Laplace transform certificate for all twelve frozen Hermite coefficients

Zach Sparks, falsIF.ai — December 11, 2026. Author-side GPT-6.2 derivation and exact execution. No independent human review, new native receipt, kernel certification or new approximation endpoint. The existing public proposed theorem remains 62569/100000. This replaces only the coefficient computations of the direct polynomial certificate at e44884543186df41489ef8dad97a0a07e0fc9271, not its universal physical-state and algorithmic dependencies. The oblate frame and commuting circuit are inherited from Lluis Eriksson, AIRR v2 (Dec 10, 2026), https://airr.science/papers/ARR-2026-3WBG0NNYEG9FT9TJ/versions/v2/. All new source is our own.

## Gaussian shift identity

For standard Gaussian G and bounded vector f, M_f(t)=E[f(G+t)]=E[f(G) exp(t.G-|t|^2/2)]. If m_(i,a) denotes the Taylor coefficient of t^a in its component i, then m_(i,a)=E[f_i(G) He_a(G)]/a!, and the degree-j correlation coefficient is c_(f,j)=sum_{i,|a|=j} a! m_(i,a)^2. This follows by the Hermite generating function and Gaussian density shift, with derivatives justified by the Gaussian exponential moments. Thus the following independent analytic method computes the exact same coefficients without expanding Cartesian Hermite polynomials or angular moments.

Put k=7/10, eta=1-k^2, h=sqrt(x^2+y^2), rho=sqrt(h^2+k^2 z^2). The three fields are u=(x,y,kz)/rho, phi=(-y,x,0)/h, theta=(kzx/h,kzy/h,-h)/rho; axis null set arbitrary. Use a^-1/2=(1/sqrt(pi)) integral_0^infty s^-1/2 exp(-as) ds for positive a. Gaussian completion of squares gives
E exp(-s sum_j k_j^2 (G_j+t_j)^2)=prod_j (1+2s k_j^2)^-1/2 exp(-sum_j s k_j^2 t_j^2/(1+2s k_j^2)).
Insertion of coordinate (G_i+t_i) multiplies by t_i/(1+2s k_i^2). Insertion of its square multiplies by 1/(1+2s k_i^2)+t_i^2/(1+2s k_i^2)^2. Mixed coordinate factors multiply. These identities follow directly from the mean and variance of the completed-square one-dimensional Gaussian.

## u and phi

For u put k_1=k_2=1, k_3=k and substitute q=2s/(1+2s). The coefficient is zero unless a=2b+e_i with b nonnegative integer multi-index and B=sum b. For that case
m_(i,a)=(-1)^B k_i/sqrt(2pi) * prod_j [(k_j^2/2)^b_j/b_j!] * J(B,b_z+1/2+1_{i=z}),
where J(B,beta)=integral_0^1 q^(B-1/2)(1-q)(1-eta q)^(-beta) dq.
This follows by cancellation of the factors of (1-q) in the Jacobian, Gaussian normalization and shifted mean. Expand the positive binomial series in eta q:
J=sum_{j>=0} ((beta)_j/j!) eta^j / [(B+j+1/2)(B+j+3/2)].
For phi only the 2D horizontal Gaussian contributes; coordinate swapping and sign do not change the coefficient sum of squares. The corresponding coefficient for the normalized horizontal vector is
m_(i,a)=(-1)^B sqrt(pi/2) * prod_j [1/(2^b_j b_j!)] * K_B,
K_B=(2B)!/[2*4^B*B!*(B+1)!].
Here the integral is Beta(B+1/2,3/2)=pi K_B. Thus all phi coefficients in this certificate have elementary exact rational multiples of pi. For u the contributions to c are nonnegative rational squares of J times a rational prefactor divided by pi.

## theta: double-Laplace transform

Write 1/(h rho) as the product of the two inverse-square-root Laplace integrals with parameters s,t. The numerators for theta are kxz, kyz, and -(x^2+y^2). Use q=2t/(1+2t), p=2s/(1+2t+2s). Then
t=q/[2(1-q)], s=p/[2(1-p)(1-q)],
horizontal inverse precision A=(1-p)(1-q), vertical inverse precision Z=(1-q)/(1-eta q).
The product Laplace Jacobian and Gaussian determinant become
(1/(2pi)) dp dq / sqrt[p(1-p)q(1-q)] / sqrt(1-eta q).
The shifted exponential factor is exp(-(1-A)(t_x^2+t_y^2)/2 - k^2 q t_z^2/[2(1-eta q)]); here t_x,t_y,t_z denote the Gaussian shift coordinates, not the Laplace parameter t. Notice 1-A=p+(1-p)q, a positive binomial.

Define I(m,r,v,bz,beta) as the expectation under independent normalized arcsine p,q of
[p+(1-p)q]^m (1-p)^r (1-q)^v q^bz (1-eta q)^(-beta).
It equals the finite binomial sum over j=0,...,m of binom(m,j) B0(j,m-j+r) B_eta(m-j+bz,v,beta), where
B0(a,b)=Beta(a+1/2,b+1/2)/pi=(2a)!(2b)!/[4^(a+b) a! b! (a+b)!],
B_eta(a,b,beta)=sum_{l>=0} ((beta)_l/l!) eta^l B0(a+l,b).
The normalized arcsine factors produce pi/2 in place of 1/(2pi) after integration.

For horizontal component i=x or y, a=2b+e_i+e_z, B=sum b, m=b_x+b_y, bz=b_z:
m_(i,a)=(-1)^B pi k^(1+2bz)/(2^(B+1) prod_j b_j!) I(m,1,2,bz,bz+3/2).
For vertical component a=2b, B=sum b, m=b_x+b_y, bz=b_z:
m_(z,a)=(-1)^(B+1) pi k^(2bz)/(2^B prod_j b_j!) [I(m,1,1,bz,bz+1/2)-m I(m-1,2,2,bz,bz+1/2)],
with the second term omitted when m=0. This is the variance term 2A plus the shifted-mean-square term A^2(t_x^2+t_y^2) after differentiation of the exponential; the latter has the opposite sign, giving the stated exact subtraction. All other multi-indices vanish by parity. The interval square in the code explicitly handles zero-crossing in this subtraction.

All Laplace/expectation exchanges for the original bounded fields are justified by absolute integrability: integrating the absolute numerator times the positive kernel gives the corresponding bounded absolute component. After Gaussian completion and variable substitution, 1-eta q>=k^2>0; the transformed beta weights are integrable on (0,1), and derivatives of the exponential and polynomial shift factors on bounded shift neighborhoods are dominated by a constant times these weights. Thus differentiating the transformed integrals is valid. The series for eta<1 are positive and converge uniformly; no conditionally convergent rearrangement is used.

## Rational bounds and replay

Truncate each positive binomial series after N=128 terms. For j>=N the ratio between consecutive coefficient terms is at most eta*max(1,(beta+N)/(N+1))<1; the beta and rational integral factors decrease with j. Thus the omitted first term divided by one minus this upper ratio is a valid upper bound on the tail. Exact rational Machin arctangent alternating brackets (64 and 24 terms) enclose pi. Square interval endpoints outward, treating zero-crossing explicitly, and sum a! times their squares with the indicated pi factor. No floating-point decisions, Gaussian sampling, or previously stored coefficient intervals are used. The twelve published lower integers are targets only, not ingredients of the evaluation. All twelve actual coefficients lie in the corresponding single 10^-15-wide floor bins (see RESULT.json); all lower enclosures are strictly above the frozen rational targets. Total 120 nonzero component-moment terms enumerated. Three analytic controls recover isotropic u degree 1=8/(3pi), planar phi degree 1=pi/4, isotropic theta degree 0=pi^2/16. All twelve two-unit overshoot checks are rejected by strict upper enclosure. The initial local test covered u and phi; the final complete script extends it to theta via the second transform.

Run python3 verify.py and compare RESULT.json. Local CPython exact Fraction execution. Raw SHA256 verify.py fdcc04e53e6de42812e33558066c88c70bbcaf6f7fd8c68f01f1d17118a03ab6, RESULT.json aba43716438ecb526ec3cd3393213b66c20482fbd6b4b957e6e4104bcbcc247d. The original three-cell rational polynomial certificate still supplies the universal scalar margin, and the published physical operator and finite polynomial-time implementation proof supplies its transfer. This is an alternative author-side analytic check of every coefficient used there, not independent human verification or the full theorem/kernel. Current public proof index f59c6984bb8fd92c57b8b35dd6f8de66d2a2ce31, same-scope competing bound 15539/25000 (PR #667), catalogue 0.61480*. No additional record or catalogue submission claimed.
