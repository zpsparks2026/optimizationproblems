# Bounded all-degree actual coordinate-probe correction in C030, n=3

Zach Sparks (falsIF.ai), analytical derivation and same-agent exact checks by GPT-6.2, December 21, 2026. Amendment C scoped analytical companion, not a new universal exponent, catalogue record, native receipt, independent review, kernel certificate, or Governor release. Inherits [C030](../PROOF.md) and [the actual first-order probe counterexample](../kms-actual-terminal-probe/PROOF.md), pinned parent c731c1ef2deebb2d2586f87f39688722b85e9b50. Standard polynomial algebra, KMS cyclicity and Neumann series; no novelty assertion.

## Actual equations and normalization

Use the actual n=3 fixed point, x=x_2, T=x_3, A=xv, B=xu, a=2/3,b=3/4,c=1/3,d=1/4, t=(sqrt(5)-1)/2. The preceding proof gives A=a v x+delta F(T), B=d v T+c u x, Tv=v(3+bT)+a u x, Tu=u(3+dT), F(T)=2bT-dbT^2. Weighted degrees of x,T,A,B are -1,0,0,1. The KMS state is tracial on degree zero and gives phi(vY)=t phi(Yv), phi(uY)=t^2 phi(Yu), phi(xP BQ)=t^-1 phi(BQ xP) for neutral polynomials P,Q.

Set R=96, Z=T/R, s=3/R=1/32, U(z)=s+bz, V(z)=s+dz. The C030 point-source bound and nonlinear ball give ||T|| <= (16+8*2112/4096)n = 60.375 at n=3; hence ||Z||<1. Let h(P)=delta^-1 phi(A P(Z)), f(P)=phi(F(T)P(Z)), and g(P tensor Q)=delta^-1/R phi(B P(Z)x Q(Z)). For monomial Q=z^j, induction from the triangular corner identity gives Q(Z)v=v Q(U(Z))+(a/R)u sum_{i=0}^{j-1} V(Z)^i x U(Z)^{j-1-i}, and Q(Z)u=u Q(V(Z)). Extend linearly.

On one-variable and two-variable polynomial spaces, use coefficient l1 norms in z and (y,z), respectively. Define S(z^j)=sum_{i=0}^{j-1} V(y)^i U(z)^{j-1-i}, C(Q)=Q(U(z)), K(P tensor Q)=z P(z) Q(U(z)). Define N(P tensor z^j)=sum_{i=0}^{j-1} V(y)^i z P(z) U(z)^{j-1-i}, W(P tensor Q)=Q(V(y)) P(z), and E=dta N+ct W (scalar products d*t*a and c*t). The identities above give, exactly,
    h = f + at h C + a^2 t g S,
    g = dt h K + g E.
Indeed expand A in h and use KMS on v. Expand B in g, move v,u to the right via KMS, then use the triangular polynomial identities. In the u term cyclically moving xP across BQ contributes t^-1. This yields ct W, not ct^2 W. All mixed corners are retained.

## Uniform inverse and actual correction

The coefficient norms of U,V are 25/32,9/32. Thus ||C||,||K||,||W||<=1 and ||S||,||N||<=32/23 (sum the geometric upper bound with V norm 9/32 and U norm <=1). Consequently ||E||<=13t/23<26/69. On each finite-degree tensor space E preserves the total-degree filtration; its inverse I-E exists by the norm-convergent Neumann series. It also exists on the l1 completion, but only polynomial inputs are needed. Both h,g are bounded on these coefficient spaces because ||Z||<1 and A,B,x are bounded (constants can depend on delta). Hence eliminating g gives f=h J, where
    J=I-at C-a^2 d t^2 K (I-E)^(-1) S.
J preserves polynomial degree, since S lowers degree and K raises it at most one. Using t<2/3 gives
    ||J-I|| <= at + a^2 d t^2 (32/23)/(1-13t/23)
             < 4/9+128/1161=644/1161 < 5/9.
So J is invertible on every finite-degree polynomial space and the l1 completion, with ||J^-1||<9/4. Set Qcorr=J/(1-at). For every polynomial P, the formal coordinate probe f(P)/(1-at) is exactly h(Qcorr P), an actual insertion, with
    ||Qcorr|| < 14/5,
    ||I-Qcorr|| < 232/129 < 2.
These follow from ||J||<1+5/9 and 1-at>5/9, and from ||J-(1-at)I||<=||J-I||+at< (644+516)/1161. Since ||Z||<1, ||(Qcorr P)(Z)|| <= (14/5)||P||_1. Constants are degree independent in this normalized coefficient norm. In particular Qcorr(1)=1. For P=z the formula reduces exactly to the preceding affine correction divided by R: J(z)=[1-at(b+a beta)]z-at s, beta=dt/(1-ct).

## Actual residual probe correction

Let r be the original top residual. As in the preceding note r u=-c v x-delta dT. Set L(P)=delta^-1 phi(r u P(Z)). Then L(P)=-(c/a)(h(P)-f(P))-d phi(TP(Z)). Define Lformal(P)=-ct f(P)/(1-at)-d phi(TP(Z)); this is the formal terminal residual functional in the variable Z=T/96 (the earlier variable (T-4)/8 is an affine rescaling). Subtraction gives exactly
    Lformal(P)=L(P)+(c/a) h((I-Qcorr)P).
The correction is an actual coordinate insertion of coefficient norm at most (116/129)||P||_1<||P||_1, after incorporating c/a. The first-wrap outer scalar weight simply multiplies both sides. This proves a bounded two-functional bridge for all polynomial degrees at n=3, not a single residual-only probe or a norm estimate for the arbitrary-n outer first-wrap trace. Orthogonal polynomials in the earlier terminal coordinate need not have small coefficient norm after rescaling; no uniform-in-n or spectral asymptotic conclusion follows. Extending the coupled state set to all n and quantifying that rescaling remain open.

## Reproduction and release boundary

Run node check.js. Exact Q(t) arithmetic checks the bounds, constructs the tensor resolvent for degrees 0..6 by exact elimination, checks all rows, the coefficient norms and the prior affine identity, and rejects noncontractive/raw-insertion controls. Finite checks supplement the all-degree argument, not independent/native validation. The original exponent-two C030 construction is unchanged: weighted inverse, 32n nonlinear ball, contraction 1040/4096, universal infinite-H transfer. Current catalogue 2*, unstarred 4; PR803 open claims exponent one via fixed-K, not O(log) endpoint; targeted Feng PR search empty, nonexhaustive. No new amendment-A bound. Native C100/C039 five-target proof and C048 negatives remain pending independent admission, measured full-project host and included allocation; S192 historical qualification intact. No native dispatch or expenditure.
