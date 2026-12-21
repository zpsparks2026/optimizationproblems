# Exact projected outer trace bridge for C030
Zach Sparks (falsIF.ai); analytical derivation and same-agent exact controls by GPT-6.2, 2026-12-21. Amendment C scoped analytical companion, not a new catalogue record, independent verification, native execution or Governor release. Inherits the actual [C030 proof](../PROOF.md), [all-n corrected penultimate probe](../kms-all-n-penultimate-probe/PROOF.md), [interval calculus](../kms-interval-calculus/PROOF.md) and [Fejer tail](../kms-fejer-probe-tail/PROOF.md), pinned parent 1d3ed55c4e67dade4763aceefdb6dfbb42fb7d42. No novelty claim.

## 1. Four actual outer blocks
Use the actual C030 fixed point b_i=-a_i x_i v* - c_i x_(i+1) u*, x_1=x_(n+1)=0, T=x_n, x=x_(n-1), d=1/4, delta=(4096 n^2)^(-1). The Cuntz relations give b_i v=-a_i x_i, b_i u=-c_i x_(i+1), b_n u=0. The C030 norm-convergent fixed point and its norm bounds are inherited without approximation; the original proof's weighted inverse, invariant ball and Lipschitz 1040/4096<1 were re-read.

Set A=X0 D0, where X0=J+delta C_b and D0=delta^(-1)(J_u+V)+U+C_(bu) as in the original construction. Let E=E_(n-1,n-1), F=E_(n,n) (identity operator blocks). Direct block multiplication for every n>=3 gives
    A_(n-1,n-1)=(n-2)I-dT,
    A_(n-1,n)=b_(n-2)u+b_(n-1)v=-x,
    A_(n,n-1)=delta^(-1)v+b_n u=delta^(-1)v,
    A_(n,n)=(n-1)I+b_(n-1)u+b_n v=(n-1)I-T.
The last-column products delta b_i b_n u vanish. Here c_(n-2)+a_(n-1)=1 and c_(n-1)+a_n=1. In the E corner define
    Z_E=(1-3/n)E-(3/(2n)) E A E.
This is the copy of Z=(3T-4nI)/(8n), recovered entirely from the projected outer product. Polynomial evaluation in this corner uses E as unit, including the constant term. For Q a polynomial write Q_E=Q(Z_E) in the corner, extended by zero to H^n. Then the actual marked outer word
    B(Q)=-E A F A Q_E
has sole nonzero block B(Q)_(n-1,n-1)=delta^(-1) x v Q(Z).
Consequently the outer KMS state tau of the inherited gauge construction satisfies
    tau(B(Q))=w_(n-1) h(Q),
where h(Q)=delta^(-1) phi(x v Q(Z)) and w_i=t^(n-i)/sum_(k=0)^(n-1)t^k, t=(sqrt(5)-1)/2. This is an exact projected outer trace, not an unmarked D0,X0 word. The normalized trace on the E corner of the fixed C*-algebra is phi. All factors are neutral in the combined gauge, and the corner is unital with unit E.

## 2. Spectral bridge, all fixed dimensions n>=4
The inherited correction J2 preserves degree and satisfies h(J2 P)=integral rho_n P dmu, where rho_n has a strictly positive jump for n>=4. Let p_m be the monic orthogonal polynomials for mu and Q_m=J2 p_m. The prior theorem gives
    limsup_m |h(Q_m)|^(1/m)=1/4, 
    ||Q_m(Z)|| <=768 C0 m^2(m+1)^900 4^(-m) (m>=1)
with C0 the inherited interval-calculus constant, independent of n and m. Since the corner trace is tracial, |h(Q)|<=spr(B(Q)): for any R>spr(B(Q)), the positive norm-convergent Lyapunov series in the corner gives a similarity of norm <=R, preserving its trace. The spectrum of the extension by zero differs at most by zero. Also spr(B(Q_m))<=delta^(-1)||x|| ||Q_m(Z)||. The two bounds imply
    limsup_(m->infty) spr(B(Q_m))^(1/m)=1/4    (each fixed n>=4).
This transports the exact exponential scale to an actual outer operator polynomial with marked projections. It is invariant under simultaneous arbitrary bounded invertible similarity of A,E,F. Neither the trace equality nor the limsup is asserted for the unmarked word in A alone.

## 3. Exact cost of the marked bridge
Let S be any bounded invertible operator on H^n, A'=SAS^(-1), E'=SES^(-1), F'=SFS^(-1), Q'_E=S Q_E S^(-1), M=||S X0 S^(-1)|| ||S D0 S^(-1)||, kappa=||S||||S^(-1)||. Reciprocal scalar rescaling of X0,D0 leaves A and M unchanged. The nonzero spectra of E' A' F' A' Q'_E and A' F' A' Q'_E coincide by cyclic AB/BA spectral transfer and Q'_E E'=Q'_E. Thus
    |h(Q)|<=spr(B(Q))<=M^2 ||F'|| ||Q'_E||
        <= M^2 ||F'|| kappa ||Q(Z)||.
A second estimate not involving kappa uses the Banach space ran E' with inherited norm: for Q(z)=sum q_j z^j and R=|1-3/n|+(3/(2n))||E'|| M,
    ||Q'_E|| <= ||E'|| sum_j |q_j| R^j.
Indeed the restriction of E' A' E' to ran E' has norm <=||E'|| M, the restricted unit has norm one, and extension is composition with E'. No unjustified sup-norm functional calculus for arbitrary distorted similarities is used.

The previous Fejer theorem guarantees, for each m>=1, some m<j<=N=2^75 m^8 with |h(Q_j)|>=n^2 2^(-24)m^(-77/32)N^(-1/2) j^(-2)4^(-j). Combining with the norm bound yields the explicit marked similarity constraint
    M^2 ||F'|| kappa >= n^2 2^(-24)/(768 C0) * m^(-77/32) N^(-1/2) j^(-4)(j+1)^(-900).
In particular one may replace j by N on the RHS. It is a weak dimension-uniform constraint, not a superlinear lower bound, and kappa and projection norms may depend on n. For block-diagonal S, ||E'||=||F'||=1; even then the kappa-free coefficient estimate can be very costly. No assumption of dimension-independent distortion is legitimate for the unrestricted endpoint.

## 4. Negative controls and next exact obligation
A finite-dimensional algebraic control (not a commutator witness) shows why marks cannot be silently erased. Let A0=[[0,1,1],[1,0,0],[-1,0,0]], E0=diag(1,0,0), F0=diag(0,1,0). Then A0^3=0 but E0 A0 F0 A0 E0=E0. All unmarked positive trace moments and the spectral radius of A0 vanish, whereas this marked cycle has spectral radius one. The omitted third-corner cycle cancels it in E0 A0^2 E0. Also a shear S=I+k e12 gives ||S F0 S^(-1)||>=k, so projections under arbitrary similarity cannot be assumed norm one. The controls reject two invalid extrapolations, not the actual C030 identities.

Reproduce exact formal block algebra (only Cuntz adjoint/positive reductions used) and integer negative controls with node check.js. The checks are same-agent, not native or independent verification; they supplement the analytical proof, not finite-dimensional approximations to Cuntz operators. The unresolved next proposition is a representation of these marked probes by unmarked words in D0,X0 or a uniform cost bound on simultaneous extraction under arbitrary similarity; alternatively use a different geometry. No inference of superlinear growth or universal exponent. Catalogue remains 2* (PR681 merged Dec11); established unstarred upper 4; PR803 open fixed-K exponent one, not exact O(log). No additional A-eligible bound. Source-specific independent admission, measured full-project host and included allowance remain unconfirmed for C039/C048. No new spend, dispatch or Governor release.
