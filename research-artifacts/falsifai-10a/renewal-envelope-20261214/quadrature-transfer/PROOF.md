# Projected quadrature error: conventional analytic transfer for the Du P181 profile

2026-12-15 UTC — Zach Sparks / falsIF.ai research, GPT-6.2.
Category C supporting derivation, not a new record or a full independent/native certificate.

## Scope and provenance

This derives the analytic approximation allowance used by the pinned Du finite-head construction, rather than repeating the expensive coefficient computation. It independently adapts the method in Bo Peng, *Certified Fourier rounding for the real Grothendieck inequality*, Appendix A, https://arxiv.org/html/2610.24417v1. Source: https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245 (Du). No third-party source files are redistributed. The independently authored source-anchor and exact-rational guard checker is check.mjs. Prior independent scalar evaluation: https://github.com/zpsparks2026/optimizationproblems/tree/c8fff01af1920684313957dc3ab014fce0ab2d11/research-artifacts/falsifai-10a/renewal-envelope-20261214/analytic-head-check . The separate normalized Fourier assembly proof is in the directed-source supplement. The actual stored/recomputed physical coefficient head and repaired derivative certificate are NOT certified by this note.

Let h_j=He_j/sqrt(j!), the normalized probabilists' Hermite polynomials. Let S=sum_{i=1}^4 B(X_i), B(x)=ell x+sum b_r sin(nu_r x) for independent standard normal X_i; let A(s) be the outer finite odd sine profile. Write c=sqrt(2/pi), a=1+t, 0<t<1. The finite projection keeps j and the four Hermite indices in the range 0,...,N. All bounds below are for orthogonal projections, not pointwise approximations of a sign function.

## 1. Outer phase truncation

For q_j(s)=E[sgn(W-s) h_j(W)], integration by parts gives q_j(s)=c exp(-s^2/2) He_{j-1}(s)/sqrt(j!) for j>=1 and q'_0(s)=-c exp(-s^2/2). Thus the phase Taylor approximation is
q_j^[M](s)=sum_{m=0}^M A(s)^m q_j^(m)(s)/m!.
The Fourier integral for the Gaussian and its derivatives, and for q_0 the integrated Gaussian Fourier integral, give the remainder bound on the real line
|q_j(s+A(s))-q_j^[M](s)| <= c A_*^(M+1) E|Z|^(j+M)/((M+1)! sqrt(j!)),
where A_*=sum |outer sine amplitudes| and Z is standard normal. For j=0 use the integrated Fourier representation; the apparent 1/u singularity is canceled by the order M+1 remainder. Indeed for real v the integral form of Taylor's theorem for exp(iv) has remainder at most |v|^(M+1)/(M+1)!, without an exponential factor. Bessel's inequality in the four other variables gives the square-sum over j of these errors as the projected phase allowance, with no multiplicity of Hermite indices.

## 2. Mehler bounds and complex strips

The diagonal complex Mehler identity (obtained by substituting z=x+iy, conjugate z into the Gaussian generating kernel) gives
|He_k(x+iy)| exp(-Re((x+iy)^2)/2)/sqrt(k!)
 <= (1-t^2)^(-1/4) t^(-k/2) exp(-x^2/(2(1+t))+y^2/(2(1-t))).
Write C_t=(1-t^2)^(-1/4), and A_y=sum |outer amplitudes| cosh(|outer frequencies|y), A'_y=sum |outer amplitudes * outer frequencies| cosh(|outer frequencies|y). These bound the modulus of A and its derivative because |sin(x+iy)| and |cos(x+iy)| are at most cosh(y).

For j>=1, the finite Taylor sum is bounded by K_j(t,y) exp(-x^2/(2a)+y^2/(2(1-t))), with
K_j(t,y)=c C_t sum_{m=0}^M A_y^m sqrt((j+m-1)!/j!) t^(-(j+m-1)/2)/m!.
For q'_0^[M], differentiation and the product rule give the analogous K'_0:
c C_t [sum_{m=0}^M A_y^m sqrt(m!) t^(-m/2)/m! + A'_y sum_{m=1}^M A_y^(m-1) sqrt((m-1)!) t^(-(m-1)/2)/(m-1)!].
These are exactly the two types of majorants in the linked scalar calculation. The derivative q'_0^[M] and all positive-j functions decay in real directions on fixed strips. q_0^[M] is odd with limits +1 at minus infinity and -1 at plus infinity, so its derivative has integral -2. (The opposite sign convention reverses these signs without changing any error bound.)

## 3. Periodization, including dependence of the oscillatory displacement

Write S=G+R where G=ell sum X_i is Gaussian with variance sigma^2=4 ell^2 and |R|<=D=4 sum |b_r|. Independence of G and R is neither true in general nor needed. For 0<beta<1,
(|x|-D)_+^2 >= beta x^2-beta D^2/(1-beta).
For |x|>=D this follows by completing the square (1-beta)(|x|-D/(1-beta))^2; for |x|<=D the right side is nonpositive. Thus for v in [0,1] and d=mL,
exp(-(vS+d)^2/a) <= exp(2C) exp(-lambda(vG+d)^2),
where C=beta D^2/(2a(1-beta)), lambda=beta/a.

Under the tilted Gaussian density proportional to exp(-lambda(vG+d)^2), completing the square yields mass A_v^(-1/2) exp(-lambda d^2/A_v), variance sigma^2/A_v and mean -2 lambda v sigma^2 d/A_v, with A_v=1+2lambda v^2 sigma^2. The mass is at most exp(-2c_L m^2), c_L=beta L^2/(2(a+2beta sigma^2)); the absolute mean is at most mu |d|, mu=sqrt(beta sigma^2/(2a)), by 2z/(1+z^2)<=1. Under this tilt the L2 norm of S is at most D+sigma+mu|d| by the triangle inequality, including the dependent bounded R. Consequently the ordinary aliases at v=1 have L2 sum at most
alpha_j=2 K_j(t,0) exp(C-c_L)/(1-exp(-3c_L)).
For the zero index, first periodize the derivative, then integrate from 0 to S, using oddness and the constant derivative Fourier mode -2/L. The alias error equals, up to the irrelevant global sign, S times the integral over v in [0,1] of sum_{m!=0} q'_0^[M](vS+mL). Minkowski and the tilted norm give
alpha_0=2 K'_0(t,0)(D+sigma+mu L) exp(C-c_L)/(1-2exp(-3c_L)).
The geometric bounds follow since (m+1)^2-m^2>=3 and m+1<=2m for m>=1. Exact rational evaluation on the actual profile proves 3c_L>1, hence the denominator is positive. Absolute summability in L2 justifies summing the aliases and integrating the derivative. Pointwise on each compact interval the Gaussian bounds also justify periodization and integration. The linear term from the constant derivative mode is evaluated exactly through the zero-node vector in the pinned assembly; positive-j zero Fourier modes are exact likewise.

## 4. Frequency truncation

Put Delta=2pi/L. For j>=1 define V_j(u)=(2pi c)^(-1) integral q_j^[M](s) exp(-ius) ds. For j=0 at nonzero u use the Fourier transform of q'_0^[M] divided by iu, with the same normalization. Shift the contour a distance y>0 in the decaying direction; vertical edges tend to zero by the strip majorant. Integration of the resulting real Gaussian gives
|V_j(u)| <= (sqrt(a)/2) K_j(t,y) exp(y^2/(2(1-t))-y|u|).
For j=0 use K'_0 and an additional factor 1/|u|. The factor sqrt(a)/2 follows from sqrt(2pi a)/(2pi c). Positive and negative nonzero Fourier modes contribute at most
rho_j = c Delta sqrt(a) K_j(t,y) exp(y^2/(2(1-t))) exp(-y(F+1)Delta)/(1-exp(-y Delta)),
and for j=0 divide the analogous expression by (F+1)Delta. Each j can use any valid pair (t,y); choosing a separate pair per j preserves the bound. For the real projected factors the inner Hermite vector has norm at most one by Bessel, so Fourier tail bounds in the scalar calculation need no extra dimension multiplier. The Fourier normalizations and signs agree with the independently derived finite assembly; in particular the zero derivative mode carries 2/L and is not silently dropped.

## 5. Spatial quadrature and exact full endpoints

For the inner feature E[exp(iuB(X))h_k(X)], fix y>0. Hermite translation and orthogonality give
E|h_k(X+iy)|^2 = D_k(y) = sum_{r=0}^k binom(k,r)y^(2r)/r!.
In particular D_k(y)<=D_N(y) for k<=N. On the strip, |phi(x+iy)|=phi(x)exp(y^2/2), and |Im B(x+iy)|<=B_im(y)=|ell|y+sum |b_r|sinh(|nu_r|y). Cauchy-Schwarz bounds the shifted integrand's L1 norm by sqrt(D_N(y)) exp(y^2/2+|u|B_im(y)). Applying Poisson summation to the Gaussian-decaying entire integrand and shifting each nonzero dual-frequency contour gives the infinite mesh error at most
2 sqrt(D_N(y)) exp(y^2/2+F Delta B_im(y))/(exp(2pi y/h)-1).
The same strip arguments establish the needed absolute convergence.

Truncating the mesh at full endpoints +/-A_cut=+/-32, the omitted positive lattice nodes start at A_cut+h. By the real Mehler bound and monotonicity of the Gaussian envelope the omitted sum, including its negative counterpart, is at most
C_t t^(-N/2) sqrt(a) erfc(A_cut/sqrt(2a)).
Indeed h times the sum at right endpoints is at most the corresponding integral from A_cut. The actual C++ direct feature loop uses h=1/640, x_cutoff=20480, center weight once and each positive node doubled by symmetry. There is no bin approximation in this direct mesh loop. The nonnegative optional bin allowance in the prior scalar checker can therefore be retained without needing any bin residual hypothesis. This does not assert that floating-point mesh evaluation was correct: that is the separate physical coefficient/profile obligation.

## 6. Fourfold contraction and projected coefficient error

Each exact vector of retained inner Hermite features has Euclidean norm <=1. If a mesh vector differs componentwise by at most e, its vector error is <=eta=sqrt(N+1)e. Expanding the fourfold tensor product around its exact factors, the norm difference is <=(1+eta)^4-1=4eta+6eta^2+4eta^3+eta^4, denoted T. The zero-frequency contributions evaluated exactly do not incur this mesh error. Using the y=0 Fourier envelope and summing positive/negative nonzero frequencies gives mesh allowances
b_j=c Delta F sqrt(a) K_j(t,0) T (j>=1),
b_0=c sqrt(a) K'_0(t,0) T sum_{n=1}^F 1/n.
These follow from |V_0(n Delta)|'s extra 1/(n Delta), not by assigning a singular error to the zero mode.

By Bessel and the triangle inequality the retained coefficient vector error is at most delta=delta_phase+sqrt(sum_j (alpha_j+rho_j+b_j)^2). This is an L2 bound on the projected coefficient error between the exact sign function and the exact finite Fourier/trapezoid construction; it does not depend on the number of four-dimensional coefficient tuples. If w and wtilde are these two vectors then ||w||<=1 and ||wtilde||<=1+delta, hence sum |w_i^2-wtilde_i^2|<=delta(2+delta). Since P and Q have coefficient l1 norms <=1, substitution into the normalized correlation series and projection to any prefix do not increase this l1 bound. Therefore E_head <= (pi/2) delta(2+delta) in the normalized head convention.

## 7. Evidence boundary

The previously executed independent outward arithmetic evaluated this formula as E_head <=1.467795e-15 <2e-15; it is not rerun here. Exact source guards and algebra controls in RESULT.json bind the above assumptions to the pinned profiles and direct mesh. The checker was executed through the connector's JS engine on the actual pinned source texts; its standalone Node wrapper was staged, not separately OS-executed. Finite algebra tests corroborate the displayed identities but do not replace their proofs.

This completes a conventional projected-approximation derivation for independent review, not the retained raw coefficient-shard receipt, corrected derivative moments/panels, or a full theorem/kernel/independent native validation. In particular the existing derivative worker's reservation must be preserved. No competitive number is promoted out of Category C by this note. The next required evidence is the actual repaired derivative certificate (102 moment enclosures and complete repaired panels/RMS) and the authenticated physical head computation, then exact transfer against the current comparator.
