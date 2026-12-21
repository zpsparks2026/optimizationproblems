# Uniform all-n penultimate-coordinate correction and a discontinuous terminal source

Zach Sparks (falsIF.ai), mathematical derivation and same-agent exact controls by GPT-6.2, December 21, 2026. Amendment C scoped analytical companion; not a universal exponent improvement, independent verification, full native execution, kernel certificate or Governor release. Inherits the actual [C030 fixed point](../PROOF.md), [terminal spectrum and law](../kms-first-wrap/PROOF.md), [natural-coordinate transfer](../kms-terminal-power-growth/PROOF.md), [interval calculus](../kms-interval-calculus/PROOF.md) and [reachable-pair correction](../kms-reachable-supnorm/PROOF.md) at pinned parent 0fc4f8388d2f3019175132da1e7872ec4e52678a. No novelty claim; standard KMS cyclicity, polynomial algebra and approximation.

## 1. Exact penultimate-row identities for all n

Let n>=3, T=x_n, x=x_(n-1), W=x_(n-2) (x_1=0), a=a_(n-1)=3/4-1/(4n), a'=a_(n-2)=a-1/(4n), c=1-a, c'=1-a', b=3/4, d=1/4, t=(sqrt(5)-1)/2. Let delta be the actual C030 fixed point parameter. The weighted KMS state phi is the one in the inherited proof; v,u have degrees 1,2 and x,W,T have degrees -1,-2,0. Set Z=(3T-4nI)/(8n), R=8n/3, U(z)=1/4+3z/4, V(z)=z/4. Thus T=R(Z+1/2). Put A=xv, B=xu, F(T)=b T[(n-1)-dT]. The actual equations, not a formal truncation, are
    A=a v x+a' u W+delta F(T), B=d v T+c u x,
    T v=v(n+bT)+a u x, T u=u(n+dT).
These follow by multiplying the row n-1 and terminal equations on the right by v,u, using b_n u=[u,b_n]u=0. In n=3 the W term vanishes. For n>=4 the row n-2 u-column also gives
    W u=c v x+c' u W+delta (n-2)d T.
Indeed N_(n-2)(b)u=-(n-2)b_(n-1)u=(n-2)dT; all other terms are the two u-column entries of E. There is no x_(n-3) in this column.

For a polynomial P write h(P)=delta^(-1)phi(A P(Z)), f(P)=phi(F(T)P(Z)), H(P)=delta^(-1)phi(u W P(Z)), j(P)=delta^(-1)phi(v x P(Z)), and M(P)=phi(TP(Z)). Thus h=a j+a'H+f. Define g(P tensor Q)=delta^(-1)/R phi(B P(Z)x Q(Z)). The same triangular polynomial identities as the pinned coupled-probe proof give
    h=f+a'H+at h C+a^2 t g S, g=dt h K+g E,
where C P=P composed with U, S P(y,z)=[P(U(z))-P(V(y))]/[U(z)-V(y)], K G(z)=(z+1/2)G(z,U(z)), and on tensors
    E=dta N+ct Wop,
    N(P tensor z^j)=sum_(i=0)^(j-1) V(y)^i (z+1/2)P(z) U(z)^(j-1-i),
    Wop(P tensor Q)=P(z)Q(V(y)).
For clarity the first identity uses phi(v x P)=t phi(x P v), and P(Z)v=vP(U(Z))+(a/R)u S P evaluated as sum of left and right polynomial factors on x. The second uses B=d v T+c u x, the same triangular identity, KMS on v,u, and cyclic transport of x (degree -1) past B (degree 1), converting ct^2 to ct. The new W source does not occur in the B or T equations, so there are no additional g terms.

## 2. Uniform norm control for the mixed transfer

For coefficient l1 norms on each finite total-degree polynomial space, ||S||<=4/3, ||K||<=3/2, ||N||<=2, ||Wop||,||C||<=1. Hence ||E||<=t(1-a/2)<=2t/3<5/12 since 2/3<=a<3/4 and t<5/8. Degree is preserved by E; S lowers by one and K raises by at most one. Neumann inversion gives
    J=I-at C-a^2 d t^2 K(I-E)^(-1)S,   h J=f+a'H.
In l1, ||J-I||<=15/32+(9/32)(25/64)/(7/12)=2355/3584<2/3.

For the interval sup norm, reuse the invariant compact set Omega of the preceding note, the union of {(s,U(s)):0<=s<=1}, {(U(s),V(s)):0<=s<=1}, and [0,1/4]^2. Both maps Aop(y,z)=(z,U(z)), Bop(y,z)=(z,V(y)) preserve Omega, with D0=U(z)-V(y)>=3/16 and (z+1/2)/D0<=4 there. The exact signed divided-difference representation is E G=alpha G(Aop)+(ct-alpha)G(Bop), alpha=dta(z+1/2)/D0. As 0<=alpha<=at and a>=c, the row absolute sum is at most t max(c,2a-c)=t(3a-1)<=5t/4<25/32. The same finite-dimensional Neumann inverse is thus bounded on the restriction seminorm, with no assumption that g itself is bounded there. Since ||S||_Omega<=32/3, ||K||<=3/2, ||C||<=1,
    ||J||_sup <=1+15/32+ (9/4)(25/64)/(7/32)=1+15/32+225/56<11/2.
All constants are independent of n and polynomial degree.

## 3. Eliminate the extra source exactly

Write Dv P=P composed with V. For n>=4, KMS and P(Z)u=u P(V(Z)) imply H=t^2[c j+c'H+(n-2)d M] Dv. Substitute j=(h-a'H-f)/a, then use a'H=h J-f. With kappa=t^2(1-a'/a)=t^2/(4na), beta=t^2 a' c/a, one obtains the exact equality
    h J2 = f - t^2 c' f Dv + t^2 a'(n-2)d M Dv,
    J2=J(I-kappa Dv)-beta Dv.
Here kappa+beta=t^2 c'. For n=3 set J2=J and use h J=f (no row n-2 equation). For n>=4, kappa<1/24, beta<1/6, kappa+beta<=75/512 by a>=2/3, a'>=5/8, t<5/8. Since ||Dv||<=1 in either norm,
    ||J2-I||_1 < 2/3+75/512+(2/3)/24 < 7/8,
    ||J2||_sup < (11/2)(1+1/24)+1/6 < 6.
These also hold at n=3. Hence J2 preserves degree, has a coefficient-l1 inverse bounded by 8 on each finite degree space, and its leading coefficient multiplier has absolute value >1/8. Sup-norm invertibility is not asserted.

Let mu be the inherited terminal measure, invariant under U,V with weights t,t^2; the disjoint interiors and absence of atoms imply t^2 integral G(z) P(V(z)) dmu=integral_[0,1/4] G(4z)P(z)dmu. Thus for n>=4 the right side of the exact corrected identity is integral rho_n(z)P(z)dmu, where
    T(z)=R(z+1/2),
    rho_n(z)=F(T(z))+1_[0,1/4](z)[a'(n-2)d T(4z)-c' F(T(4z))].
This is a genuine piecewise quadratic source density for an actual penultimate-coordinate insertion, not a formal replacement of the full outer residual. For n=3 use rho_3=F(T(z)). No operator functional is assumed bounded in the interval sup norm; the exact polynomial identity holds and the norm estimate is for the polynomial transform.

## 4. Actual orthogonal probes detect a nonpolynomial source for every n>=4

The two one-sided limits of rho_n at 1/4 differ by
    jump=a' (n-2)n+3n c' >0,
because T(1)=4n, F(4n)=-3n. Full support of mu means rho_n has no continuous representative in L2(mu). It is therefore not a polynomial. Let p_m be the monic degree-m orthogonal polynomials, H_m=integral p_m^2 dmu, e_m=p_m/sqrt(H_m). The inherited estimates are ||e_m||_[0,1]<=64 m^2 (m>=1), H_m^(1/(2m))->1/4, and the e_m form an orthonormal basis of L2(mu) by polynomial density. Let q_m=integral rho_n e_m dmu. If limsup |q_m|^(1/m)<1, the series sum q_m e_m converges uniformly to a continuous representative by the polynomial sup bound, and also converges in L2 to rho_n. This contradicts the jump. Cauchy-Schwarz bounds |q_m|<=||rho_n||_2, so limsup |q_m|^(1/m)=1. For every fixed n>=4,
    limsup_m |h(J2 p_m)|^(1/m)=1/4.
This is an exact nonvanishing exponential-scale statement for the actual normalized penultimate-coordinate functional; n=3 instead has zero coefficients above degree two. No uniform rate of approach in n or lower bound for every m is asserted.

The inherited uniform operator interval calculus ||P(Z)||<=C0(m+1)^900||P||_[0,1] and monic estimates give for every n>=3,
    (1/4)4^(-m) <= ||(J2 p_m)(Z)|| <= 768 C0 m^2(m+1)^900 4^(-m) (m>=1).
For the lower bound use the leading coefficient >1/8, Chebyshev monic minimax 2*4^(-m) (also valid for complex leading coefficient by taking the real part after normalization), and spectrum Z=[0,1]. Hence the m-th-root limit of the actual insertion norm is 1/4 uniformly in n. This does not transport the result to the outer trace, prove a growing outer spectral radius, or establish C85<=1.

## 5. Reproduction and limits

Run node check.js. Exact BigInt rational scalar checks at the strict upper envelope t=5/8 supplement the analytic estimates, validate the elimination coefficient identities and jump, and reject false full-square and zero-jump controls. No independent or native replay is claimed. C030 conventional proof re-read: weighted right inverse, 32n invariant ball and Lipschitz 1040/4096, arbitrary infinite-H transfer. Catalogue on Dec21 still 2*, unstarred 4; PR681 merged Dec11; PR803 open fixed-K exponent one claim, not the O(log) endpoint; targeted Feng PR query empty, nonexhaustive. No new amendment A bound. C100 local 3-target compilation is not exact C039 five-target native replay; source-specific independent admission, measured full-project host and included allowance remain required. No new spend or Governor release.
