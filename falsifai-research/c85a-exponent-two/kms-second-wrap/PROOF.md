# Exact second-order neutral wrap for C030 at n=5

Zach Sparks (falsIF.ai), 20 December 2026. Derivation and same-agent scalar checks: GPT-6.2. Scoped amendment-C analytical note only, not a new universal exponent, independent verification, native execution, Governor release or novelty claim. The nonlinear system and block construction inherit Tao (2019); use the pinned C030 proof at https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md and the previous exact terminal law at https://github.com/zpsparks2026/optimizationproblems/tree/e56b6e14e005f6b48b2115e754f0ba374dd98fd1/falsifai-research/c85a-exponent-two/kms-first-wrap/.

## 1. Exact mixed-coordinate closure (no Taylor truncation)

Let n=5, t=(sqrt(5)-1)/2, a_i=1/2+i/20, c_i=1-a_(i+1) for i<5, c_5=0, delta=1/(4096*25). Use the actual C030 fixed point x, b=Lx. The terminal row obeys
    x5 u = u(5+c4 x5)
    x5 v = v(5+a5 x5)+u a4 x4.
The KMS state phi is tracial on degree zero for deg(u)=2, deg(v)=1 and deg(x_i)=i-5. In particular phi(vY)=t phi(Yv), phi(uY)=t^2 phi(Yu). The terminal moments M_j=phi(x5^j) are given by M_0=1 and
    (1-g_j) M_j = sum_(k<j) binom(j,k)5^(j-k) g_k M_k,
    g_k=t a5^k+t^2 c4^k.
Only M_1,M_2,M_3 are needed.

Since b5 u=0, [u,b5]=u b5. In the exact inner equation x_i=E_i x + s_i+delta N_i, for i<5,
    N_i=(i a_(i+1) x_(i+1)-c_i a5 x_(i+1)x5)v*
          +i c_(i+1) x_(i+2)u*.
This follows from b_i u=-c_i x_(i+1) and b5=-a5 x5 v*. Terms at absent boundary indices are zero.

Define A=phi(x3 u)/delta, B=phi(x4 v)/delta. Multiply the respective row equations by u,v, and apply KMS:
    (1-t^2 c2) A - t c3 B = 3 c4 M1,
    -t^2 a3 A+(1-t a4)B=4 a5 M1-c4 a5 M2.

Define P,Q,R,S,H,J respectively as phi of x3 x5 u, x4 x5 v, x3 u x5, x4 v x5, x4 u x4, x4^2 u, divided by delta. They are all neutral. Terminal multiplication gives P=5A+c4 R and Q=5B+a5 S+a4 H. Multiplication of rows 3 and 4 by u x5 and v x5, respectively, gives
    R=t c3 Q+t^2 c2 P+3 c4 M2,
    S=t a4 Q+t^2 a3 P+4 a5 M2-c4 a5 M3.
Finally x4 u=v c4 x5+u c3 x4 (N4 u=0), so
    H=c4 t S+c3 t^2 J, J=c4 S+c3 H.
Here phi(x5 x4 v)=phi(x4 v x5) because x5 and x4 v are individually neutral. No commutation of the x_i is assumed.

Define C,D,E as phi(x2 u v), phi(x2 v u), phi(x3 v v) divided by delta^2. Right multiplication of rows 2,2,3 by uv,vu,vv gives the remaining three equations:
    C=t c2 E+t^2 c1 D+2 c3 B,
    D=t a2 C+2 a3 A-c2 a5 P,
    E=t a3 E+t^2 a2 D+3 a4 B-c3 a5 Q.
All three linear systems are invertible over Q(sqrt(5)), as checked by exact elimination with nonzero pivots. Their equations hold for actual norm-convergent fixed-point operators, not just finite approximations.

## 2. Actual wrap and spectral consequence

With top residual r=[v,b1]+delta b2+delta b1[u,b5], b1=-c1 x2 u*, we have [u,b5]u=0 and b1 v=0. Thus phi(r u^2)/delta^2=-t c1 C-c2 A. With outer weight w1=t^4/(1+t+t^2+t^3+t^4), exact elimination gives
    K=w1 phi(r u^2)/delta^2
      =1707445131534738645/11088957525767281324
       -24611117181575045205 sqrt(5)/121978532783440094564
      =-0.297185363244950... .

Use the prior weighted outer trace tau and ordinary outer D0,X0, with deg(D0)=1, deg(X0)=-1, [D0,X0]=I+F (top-right defect), F^2=0. A trace containing one F and fewer than four ordinary factors vanishes: the four-step distance from block 1 to block 5 cannot be crossed by fewer steps, each of which increases the row index by at most one. With exactly four steps all must be lower shifts, so the trace of F followed by two X and two D is K for every ordering. Write F_j=tau(X0^j D0^j). From KMS and the commutator identity,
    F1=-1/(1-t), F2=2F1/(t-1),
    (t-1)F3=3F2+(1+t^(-1)+t^(-2))K.
Normal ordering (XD)^3 produces X^3 D^3+3X^2 D^2+XD plus X^2 D F D, X^2 F D^2, X F X D^2, 2 X F D and X F^2 D. The last two terms have zero trace, and rotation of the neutral products gives factors t^(-1),t^(-2),t^(-1) on the three remaining terms. Consequently
    tau((X0 D0)^3)=F3+3F2+F1+(2/t+1/t^2)K
        = -(69+31 sqrt(5))/2-3 K/(1-t)
        = -1027048634044459996587/30494633195860023641
          -904045037748278474981 sqrt(5)/60989266391720047282.
Since X0 D0 is degree zero, the tracial spectral radius inequality from the preceding note gives rho(X0 D0) >= |tau((X0 D0)^3)|^(1/3) > 2029/500 = 4.058. This is a necessary norm product bound for every bounded invertible outer similarity of this n=5 construction. The cube-root MOMENT bound lies strictly between 4.058 and 4.059; no upper bound on the actual spectral radius follows.

Important negative result: K<0 makes this negative third moment LESS negative than the zero-wrap baseline -(69+31 sqrt(5))/2. Omitting the nonlinear wrap would overstate this particular spectral lower certificate. Unlike n=3, the nonlinear correction weakens, not strengthens, the absolute moment. Neither n=5 nor n=3 proves an asymptotic obstruction. No monotonicity in n or universal bound inferred.

## 3. Reproduction and status

Run python check.py with SymPy (exact algebraic field, no numerical solver). Checks include 11 exact mixed equations, nonzero elimination pivots, rational square-bracket sign tests, and exact baseline relation. The initial local implementation required conversion of integer matrix entries and right-hand sides to the algebraic field and explicit algebraic numerators for division; the corrected replay succeeded. These are same-agent controls, not independent replay.

C030 right inverse, point-source ball, contraction factor 1040/4096 and arbitrary-H norm transfer reaudited. Existing PR681 merged 11 Dec 2026; catalogue 2*, unstarred 4; PR803 open 14 Dec claims C85=1 via fixed K, not exact O(log). No new amendment-A eligible competitive universal bound. Feng targeted search found no same-scope contribution, not exhaustive. Full source-specific independent native admission and measured full-project host/allowance remain unconfirmed. C100/C039 five-target + C048 controls remain primary. Next: systematic closure of higher-order mixed word recursions; do not extrapolate the n=3 sign.
