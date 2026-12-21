# Uniform polynomial power growth of the actual normalized C030 terminal operator

Zach Sparks (falsIF.ai), GPT-6.2 derivation and same-agent exact scalar controls, December 21, 2026. Amendment C scoped analytical companion. Not a universal exponent, catalogue record, independent review, kernel certificate, native execution or Governor release. Inherits [C030](../PROOF.md), [actual terminal spectrum](../kms-first-wrap/PROOF.md), [terminal orthogonal separation](../kms-terminal-evaluation/PROOF.md) and [coupled probe](../kms-coupled-probe/PROOF.md) at pinned parent 72693bf93fab66f996729f1166887d98ff8b7148. Standard resolvent inversion, Cauchy estimates, and coefficient norms; no novelty assertion.

## 1. Uniform terminal power bound for every n>=3

Let T=x_n be the actual nonlinear inner fixed point and define Z=(3T-4n I)/(8n). The terminal triangular equation proved in the first-wrap note gives, under the Cuntz unitary,
    Z = [[I/4+(3/4)Z, 0], [B, Z/4]],
    B=(3/(8n)) a_(n-1) x_(n-1).
The actual invariant ball proof bounds ||x||_d <= (16+8*2112/4096)n=(161/8)n, and d_i>=1. Hence ||Z||<=515/64=:z0, ||B||<=1449/256=:b0. The earlier exact spectrum is [0,1]; only containment is needed here. In particular all resolvents below exist, without a self-adjointness assumption.

For r>1 let M(r)=sup_{|lambda|>=r}||(lambda I-Z)^(-1)|| (finite for each r by compactness and the large-lambda Neumann bound). It is nonincreasing. Triangular inversion gives diagonal inverse norms at most A=(4/3) M(1+(4/3)(r-1)), V=4 M(4r), and offdiagonal at most b0 A V; thus
    M(r)<= (1+b0 V) A+V.
The inequality uses |(lambda-1/4)/(3/4)|>=1+(4/3)(r-1); the estimate holds throughout the exterior disk, not only for real lambda. For r>=4 use V<=4/(4r-z0). On the radii r_0=4,r_1=5,r_2=19/3,r_3=73/9,r_4=283/27, start at M(r_4)<=1/(r_4-z0) and iterate the preceding inequality backwards. Exact rational arithmetic gives M(4)<82 (the exact upper majorant is in result.json).

For 1<r<=4, V<=328. Consequently
    M(r)+1 <= 2500 [M(1+(4/3)(r-1))+1],
since (4/3)(1+328*b0)<2500 and 329<2500. Put s=r-1 in (0,3], k=ceil(log_(4/3)(3/s)). Iteration reaches radius at least 4, yielding
    M(1+s)+1 <= 83*2500^k <= 83*2500*(3/s)^28,
because 2500<(4/3)^28. The k=0 endpoint also satisfies the inequality. All constants are independent of n, the dimension of H, and m.

By the holomorphic functional calculus, Z^m=(1/(2 pi i)) integral_{|lambda|=1+1/(m+1)} lambda^m (lambda I-Z)^(-1) d lambda. Using (1+1/(m+1))^(m+1)<3 yields
    ||Z^m|| <= C (m+1)^28, C=3*83*2500*3^28.
In particular for every degree-m polynomial P in the natural terminal coordinate,
    ||P(Z)|| <= C (m+1)^28 ||P||_1.
This removes the need for an additional exponential degree penalty from the 96/8 rescaling used in the prior n=3 calculation. It does not assert power boundedness, a uniformly bounded continuous functional calculus on [0,1], or a lower bound for the outer spectral radius. The constant and exponent are deliberately coarse sufficient values.

## 2. Natural-coordinate coupled correction at n=3

Use the actual equations and notation of the pinned coupled-probe note but now R=8, Z=(T-4I)/8, U(z)=1/4+3z/4, V(z)=z/4. In the expansion of Q(Z)v, the offdiagonal is still (a/R) times the divided-difference mixed polynomial. Define h,f,g,S,C,K,N,W,E,J exactly as there, except K and N multiply by z+1/2 rather than z, since T/R=Z+I/2. The KMS derivation is unchanged (in particular ct, not ct^2, multiplies W). Explicitly K(P tensor Q)=(z+1/2)P(z)Q(U(z)); N(P tensor z^j)=sum_(i=0)^(j-1) V(y)^i(z+1/2)P(z)U(z)^(j-1-i). Thus the same exact coupled equations h=f+at h C+a^2 t g S, g=dt h K+g E hold on every finite total-degree space.

In coefficient l1 norms, ||U||_1=1, ||V||_1=1/4, ||S||<=4/3, ||K||<=3/2, ||N||<=2, ||W||,||C||<=1. Therefore ||E||<=2t/3<5/12, where t=(sqrt(5)-1)/2<5/8 (since (5/8)^2+5/8>1). E preserves total degree, S lowers by one, K raises by at most one. Neumann inversion on each finite-degree space gives f=h J, J=I-at C-a^2 d t^2 K(I-E)^(-1)S. In particular
    ||J-I|| <= (2/3)t +(2/9)t^2/(1-2t/3) < 95/168 < 4/7,
    ||J^-1||<7/3.
The finite-degree argument does not need h or g to be bounded on the full l1 completion when ||Z||>1. Setting Qcorr=J/(1-at), the corrected actual coordinate probe again satisfies h(Qcorr P)=f(P)/(1-at), with
    ||Qcorr||<132/49, ||I-Qcorr||<83/49.
The previous residual bridge Lformal(P)=L(P)+(c/a)h((I-Qcorr)P) remains exact by the same algebra, and c/a=1/2. Evaluating both corrected test polynomials in the actual operator now costs at most C(m+1)^28 times their natural-coordinate coefficient l1 norms, using section 1. In particular the monic orthogonal polynomial p_m for the terminal law has ||p_m||_1<=2^m by its roots in (0,1); its corrected actual insertion norm is <=(132/49) C(m+1)^28 2^m, not an extra factor exponential in m from renormalization. This is only an n=3 two-functional bridge; all-n mixed-coordinate correction and the actual outer trace connection remain open. No conclusion for the asymptotic exponent follows.

## 3. Controls and release boundary

Run node check.js for exact rational scalar checks (including false smaller M4, insufficient 27th power and overly tight coarse J bound controls). The analytic proof establishes the full quantifiers; finite scalar checks are supplemental, same-agent, not native or independent replay. C030 conventional proof re-read: weighted right inverse, invariant 32n ball, 1040/4096 Lipschitz, matrix bounds and arbitrary infinite-H transfer consistent. Live catalogue 2* upper, unstarred 4, PR681 merged Dec 11; PR803 open, claims exponent one via fixed K 1+2/K, not O(log) endpoint. Targeted Feng PR search empty, nonexhaustive. No new amendment-A result. Source-specific independent admission, measured full-project host and confirmed included allowance still needed for exact C100/C039 and C048 native plans. No new native receipt or expenditure.
