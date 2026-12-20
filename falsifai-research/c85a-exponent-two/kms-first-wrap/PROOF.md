# Exact terminal-coordinate spectrum and first nonlinear wrap in C030

Zach Sparks (falsIF.ai); analytical derivation and same-agent exact controls by GPT-6.2; 20 December 2026. Amendment C scoped analytical note, not a new catalogue/NSF record, universal lower bound, independent review, Lean certificate, native execution or Governor release. Classical triangular spectral inclusion, KMS cyclicity, polynomial approximation and affine iterated-function measures; no novelty claim.

## 1. Actual nonlinear solution and terminal spectrum

Use the [pinned C030 proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), with n>=3, h=1/(4n), a_i=1/2+ih, c_i=1-a_(i+1), c_n=0 and x_1=x_(n+1)=0. To avoid confusion with the outer operator X, write x_i for the inner right-inverse coordinates, b=Lx, x=(I-E)^(-1)(s+delta N(b)). All these are actual norm-convergent fixed-point quantities at delta=(4096 n^2)^(-1), not truncated numerical matrices. Write u,v for the Cuntz isometries. Since b_n=-a_n x_n v*, b_n u=0, N_n(b)=-b_n[u,b_n]=0. In the (v*,u*) coordinates, the actual nonlinear terminal equation is consequently
    x_n = [[n I+(3/4)x_n, 0], [a_(n-1)x_(n-1), n I+(1/4)x_n]]
where equality means unitary identification H with H direct sum H.

Let t=(sqrt(5)-1)/2 and phi be the inner KMS state in the [weighted-gauge note](https://github.com/zpsparks2026/optimizationproblems/tree/ce6616b4996640a0a59f2793724bffcec6320873/falsifai-research/c85a-exponent-two/kms-moments/). Thus phi(v A v*)=t phi(A), phi(u A u*)=t^2 phi(A), and the mixed corners have zero expectation. The iterates from zero remain in the concrete Cuntz C*-algebra. Assign u degree 2, v degree 1. Each x_i has weighted degree i-n and each b_i degree i-n-1: the four E terms preserve the indicated row degrees; L decreases them by one; N_i has degree i-n. The norm limit preserves these properties. In particular x_n and every polynomial in it lie in the fixed C*-algebra where phi is tracial. This also follows directly by uniqueness of the homogeneous contraction.

For M_k=phi(x_n^k), M_0=1, multiplication of the lower triangular block matrix gives
    M_k = sum_(j=0)^k binom(k,j) n^(k-j) [t (3/4)^j+t^2 (1/4)^j] M_j.
For k>=1 the coefficient of M_k on the right is strictly less than one. Thus all moments are uniquely determined, independently of the nonlinear off-diagonal corner and of delta (whenever the same homogeneous solution exists).

Let I_n=[4n/3,4n], f_v(z)=n+3z/4, f_u(z)=n+z/4. These maps partition I_n into two touching intervals [2n,4n] and [4n/3,2n]. The probability law mu of the limit f_(s1)...f_(sk)(z0) for iid s_j with probabilities t,t^2 (any z0 in I_n) has full support I_n: each finite cylinder has positive probability, cylinder intervals cover I_n and diameters tend uniformly to zero. Its moments satisfy the same recursion. Hence phi(p(x_n))=integral p dmu for every polynomial p.

The full spectrum is exactly
    sigma(x_n) = [4n/3,4n].
Proof of inclusion: lower triangular operator block inversion shows S=sigma(x_n) is contained in f_v(S) union f_u(S) (no converse triangular-spectrum assertion is used). Since both maps preserve I_n, iterating the inclusion forces dist(z,I_n)<= (3/4)^k sup_(s in S) dist(s,I_n) for every z in S, all k; thus S is contained in I_n.

For the reverse, in the fixed C*-algebra with tracial state phi, |phi(T)|<=rho(T): for R>rho(T), take P=sum_(k>=0) (T*)^k T^k/R^(2k), which converges in norm, P>=I and T*PT=R^2(P-I); similarity by P^(1/2) stays in the algebra and makes norm at most R, while preserving the trace. Spectra in the unital C*-algebra agree with the represented operator spectra. Therefore |integral p dmu|<=max_(z in S)|p(z)| for every polynomial p by spectral mapping. If I_n minus S were nonempty, choose a nonnegative continuous function on I_n vanishing on S and positive at a point outside S; full support gives a strictly positive integral. Uniform polynomial approximation contradicts the displayed inequality. This proves equality without self-adjointness, finite-matrix numerics or an assumption about spectra of triangular blocks in the reverse direction. In particular rho(x_n)=4n and rho(b_n v)=3n. These are inner-coordinate spectra, not by themselves unrestricted outer similarity obstructions.

## 2. Evaluate the actual first wrap for n=3

Use n=3, a_2=2/3, a_3=3/4, c_1=1/3, c_2=1/4, delta=(4096*9)^(-1). From the universal moment recursion write m=phi(x_3), s=phi(x_3^2). Then
    m=3/[1-(3/4)t-(1/4)t^2],
    s=(6m-9)/[1-(9/16)t-(1/16)t^2].
These hold for the actual nonlinear solution, not just its linear seed.

The exact C030 equation for row 2, after right multiplication by v and application of phi, is
    (1-a_2 t) phi(x_2 v)=delta f,
    f=2a_3 m-c_2 a_3 s.
Indeed E_2 x=v a_2 x_2 v*+v c_2 x_3 u*+u c_1 x_2 u*, so only its first summand survives multiplication by v. The nonlinear term N_2(b)v=-2b_3 v-b_2[u,b_3]v equals 2a_3 x_3-c_2 a_3 x_3^2, since b_2 u=-c_2 x_3, b_3 u=0, b_3 v=-a_3 x_3. No Taylor truncation is needed.

The top residual is r=[v,b_1]+delta b_2+delta b_1[u,b_3] (as in the pinned construction). Multiplying by u, the last term vanishes since [u,b_3]u=0. Also b_1=-c_1 x_2 u*, so phi([v,b_1]u)=-t c_1 phi(x_2 v) by KMS cyclicity and b_1 v=0. As b_2 u=-c_2 x_3,
    delta^(-1) phi(r u)= -t c_1 f/(1-a_2 t)-c_2 m
                         = -(59613+32649 sqrt(5))/68002.
The outer first-block weight is w_1=t^2/(1+t+t^2)=(3-sqrt(5))/4. Thus the actual first-return scalar in the earlier KMS note, for n=3, is exactly
    K=w_1 delta^(-1) phi(r u)=-(7797+19167 sqrt(5))/136004 <0.
This evaluates the first surviving nonlinear wrap in the smallest odd dimension for the construction, not the general h=(n-1)/2 case.

For the outer C030 matrices D0,X0 and state tau of the earlier note, F_1=tau(XD)=-1/(1-t), (t-1)F_2=2F_1+(1+t^(-1))K, F_2=tau(X^2 D^2). These follow by the commutator equation and cyclicity; the only paths with one E and two ordinary letters have both steps lower. Normal ordering XD XD gives X^2 D^2+XD+XED and tau(XED)=t^(-1)K. Consequently
    tau((XD)^2) = (1+t)/(1-t)^2 - 2K/(1-t)
                = (216812+101327 sqrt(5))/34001.
This is strictly greater than (3611/1000)^2. The tracial spectral-radius inequality yields rho(XD)>3611/1000 for n=3, hence every bounded invertible outer similarity has norm product >3611/1000. This is a finite construction-specific bound, not a new asymptotic exponent.

## 3. Reproduction, comparison and limits

Run node check.js using standard Node.js BigInt. Arithmetic is exact in Q(sqrt(5)); checks cover independent finite-cylinder brackets, moment recurrences/scaling, interval endpoints and the first-wrap expression, including sign and omitted-nonlinearity controls. These finite checks supplement rather than replace the operator proof. No external data or restricted code are redistributed.

C030's original weighted inverse and invariant ball were reaudited: nonlinear Lipschitz 1040/4096<1 and norm/error transfer remain consistent. PR681 merged 2026-12-11, catalogue 2*; unstarred upper 4. Röhrig's open PR803 claims exponent one by fixed-K 1+2/K, not exact O(log); targeted same-scope Feng search empty, not exhaustive. No new amendment-A eligible exponent. Exact n>=5 wrap remains open; the new terminal law may reduce higher-order coefficient recursions involving x_n powers, but it does not fix mixed x_i moments or give a universal lower bound. Full source-specific independent native admission, measured full-project host and included allowance remain unconfirmed. C100/C039 five-target proof and C048 strict controls remain the primary assurance obligation.
