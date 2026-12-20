# Directional numerical-range finite-prefix gate

Zach Sparks (falsIF.ai); GPT-6.2 derivation and same-agent exact controls; 20 December 2026 UTC. Scoped conventional analytical note for review (amendment C), not an additional catalogue bound, NSF record, kernel certificate, native execution or Governor release. Builds on our [forward radial estimate](https://github.com/zpsparks2026/optimizationproblems/tree/83010aaed8a7b12a34baca1dafe4147399af6a32/falsifai-research/c85a-exponent-two/forward-radius/) and the differential matching template of [Röhrig PR803](https://github.com/teorth/optimizationproblems/pull/803). No third-party code redistributed; no novelty priority asserted.

## 1. Exact setting and directional transport

In a nonzero unital complex C*-algebra A, let n>=2, F(z)=sum_{k=0}^n F_k z^k, F_0=I. For R>0 set C=sum R^k||F_k||>=1. Write E for the degree <=n truncation of
E_full=(u+zv+z²I)F-(z³/n)F'-F(u+zw),
eta=sum R^k||E_k||, B=||v||+||w||. The exact full tail is E_full=E+z^(n+1)T, T=F_(n-1)/n+vF_n-F_n w, because degree n+2 cancels. Therefore ||T||<= (C-1)R^(-n)max(R/n,B). B here is the ORIGINAL norm sum, not a directional numerical-range bound.

For a self-adjoint h denote the extremal spectral values by M(h), m(h). For angle theta define
a_theta=M(Re(e^(-2i theta)u))-m(Re(e^(-2i theta)u)),
b_theta=max(0,M(Re(e^(-i theta)w))-m(Re(e^(-i theta)v))).
They are continuous and nonnegative. They can be much smaller than the undirected norm bounds; b_theta<=B.

Let f(x)=F(x e^(i theta)). The exact radial equation is
f'= (n/x)f+n x^(-3)e^(-2i theta)[u,f]+n x^(-2)e^(-i theta)(vf-fw)
    -n x^(-3)e^(-2i theta) E_full.
To estimate backward evolution from x to s, remove scalar n/x, and use reversed time t=x-r on the remaining homogeneous equation. At radius r=x-t its generator is L_P+R_Q with
P=-n(r^(-3)e^(-2i theta)u+r^(-2)e^(-i theta)v),
Q= n(r^(-3)e^(-2i theta)u+r^(-2)e^(-i theta)w).
The evolution is multiplication on the left and right by solutions of A'=P A, B'=B Q, respectively, initialized at I (here B' denotes a propagator, not the norm sum above). Product differentiation proves the factorization without any commutation assumptions. Represent the C*-algebra faithfully on a Hilbert space, or use its C*-norm identity. From the derivative of ||A(t)xi||², ||A||<=exp(integral M(Re P)); the same estimate for the right propagator follows by applying the left argument to its adjoint. These estimates apply even when the upper bounds on the individual spectral maxima are negative. Subadditivity of M and superadditivity of m give
M(Re P)+M(Re Q)<= n(a_theta/r³+b_theta/r²).
Restoring the scalar factor yields the norm bound for backward evolution
K_theta(s,x)=(s/x)^n exp(n[(a_theta/2)(s^(-2)-x^(-2))+b_theta(s^(-1)-x^(-1))]).
In particular imaginary self-adjoint components do not contribute a spurious exponential cost. No inverse of F or positive-definiteness of F is assumed.

Suppose a closed measurable set J of angles of normalized length f=|J|/(2pi)>0 satisfies a_theta<=a and b_theta<=b for all theta in J, with a,b>=0. For 0<s<R set
c=1-a/s²-b/s>0, gamma=log(R/s)-(a/2)(s^(-2)-R^(-2))-b(s^(-1)-R^(-1)).
Then gamma>=c log(R/s)>0. Variation of constants, using the same tail bound and the exact integrals in the linked forward-radius proof (or integrate K<= (s/x)^(nc) and bound the tail exponential by its value at R), implies uniformly on J
||F(s e^(i theta))|| <= exp(-n gamma)[C+(C-1)max(R,nB)(1/s-1/R)] + n eta/((nc+2)s²).   (U)

## 2. Jensen arc transfer (the missing lower bound on a favorable ray)

Choose a state phi on A (a norm-one functional with phi(I)=1 is enough). The scalar polynomial g(z)=phi(F(z)) has g(0)=1 and |g(s e^(i theta))|<=C. Jensen's formula gives mean_theta log|g(s e^(i theta))|>=0, including zeros on the circle by the integrable logarithmic singularity (also follows by factoring g and applying the scalar mean-value formula for each factor). If M_J=max_(theta in J)||F(s e^(i theta))||, then
0<=f log M_J+(1-f)log C.
Here M_J>0 because a nonzero polynomial cannot vanish on a positive-measure arc. Thus M_J>=C^(-(1-f)/f). Combining with (U) yields the exact necessary gate
**C^(-(1-f)/f) <= exp(-n gamma)[C+(C-1)max(R,nB)(1/s-1/R)] + n eta/((nc+2)s²).** (J)
This step is essential: the circle-average lower bound from the undirected estimate cannot simply be assumed on a chosen favorable ray.

Uniform-family consequence: if J has a uniform positive lower bound on normalized length, c and gamma have uniform positive lower bounds, s/R has a fixed positive lower bound, B/R is uniformly bounded, C is uniformly bounded and eta/R² -> 0, (J) excludes such a family as n -> infinity. More generally C=exp(o(n)) is excluded if eta/R² decays exponentially at a fixed positive rate. For fixed parameters, continuity provides a favorable arc and s<R whenever some angle theta has a_theta/R²+b_theta/R<1.

## 3. Explicit rational improvement for self-adjoint u

If u=u*, write A0=M(u)-m(u), so a_theta=A0 |cos(2theta)|. Assume A0/R²<=4, B/R<=1/4. Let J={theta: |cos(2theta)|<=1/64}, a closed union of four arcs; f=2 arcsin(1/64)/pi>=1/128 by arcsin t>=t and pi<4. On J a_theta/R²<=1/16 and b_theta/R<=1/4. Choose s=R/2. Then c>=1/4 and log(R/s)-gamma<=11/32. The exact rational exponential bound from the prior forward proof follows by summing the Taylor series and using k!>=2*3^(k-2) for k>=2:
exp(11/32)/2 <=7673/10880<71/100.
Since C>=1, (J) gives
**C^(-127) <= C [1+max(1,n/4)] (71/100)^n + 16 eta/R².** (Q)
In the exact-prefix case eta=0 this forces C^128 >= (100/71)^n/[1+max(1,n/4)] and liminf C^(1/n)>=(100/71)^(1/128), uniformly in all parameters satisfying these bounds. For bounded C, even merely vanishing normalized defect is impossible. This allows spectral diameter as large as 4R² rather than the earlier undirected sufficient 1/16 radius regime (and compares only on the stated self-adjoint subclass; it does not cover arbitrary u).

If v,w are also self-adjoint then b_theta<=B|cos theta|. With A=A0/R² and D=B/R, the minimum over angles of the upper envelope A|cos(2theta)|+D|cos theta| is exactly min(A,D/sqrt(2)). Proof: let t=|cos theta|. For 0<=t<=1/sqrt(2), A(1-2t²)+Dt is concave, so its minimum is at an endpoint. For 1/sqrt(2)<=t<=1, A(2t²-1)+Dt is increasing. Thus for fixed all-self-adjoint parameters a favorable arc exists if A<1 OR D<sqrt(2), even when A+D>=1. This is a sufficient screening condition, not a classification of all possible favorable angles; b_theta can be smaller than the upper envelope.

## 4. Falsification, scope and next obligation

Run node check.js. Exact BigInt controls cover the minimization inequality on rational t and integer A,D, rational phase decomposition for Gaussian-integer matrices, exact Hermitian quadratic-form identity, the rational normalization and negative controls. Explicit counterexamples to invalid simplifications: if u=i diag(1,-1) then at theta=pi/4 Re(e^(-2i theta)u)=diag(1,-1), so one cannot use the self-adjoint cosine formula for arbitrary u. At theta=0 with v=iI,w=-iI,F_n=I the directional b_theta is zero but vF_n-F_nw=2iI, so directional b_theta cannot replace B in the top-tail term. The analytical proof, not the finite checker, proves the C*-algebra statement. Same-agent controls are not independent replay or native evidence.

No improvement to the universal exponent or exact O(log) endpoint is claimed. This gate excludes some enlarged-radius designs but not small radii or the non-self-adjoint general construction. No A-eligible new universal bound; preserve C030 exponent-two and formal C100/C039/C048 priority. For endpoint work, genuinely new inner geometry must pass all-row coefficient and norm transfer, not just this necessary screen.
