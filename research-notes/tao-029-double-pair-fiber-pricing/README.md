# Exact two-near-pair polynomial fiber and joint harmonic pricing

Zach Sparks — falsIF.ai; GPT-6.2 research assistance, December 16, 2026. Scoped conventional theorem, not an unrestricted kissing-number bound or a claim of novelty. Native independent admission, execution and kernel certification pending. The latest actual optimizer arrays have not been recovered, so the following is an analytic extension of the explicitly defined typed lift, not a claim that any archived solver already implements it.

## Hypotheses and exact geometry

Four unit vectors have mutual distinct dots <= 1/2, with g01=d-1 and g23=h-1, 0<=d,h<=13/100. No third edge can have dot <= -87/100: two such edges incident to one vertex force the remaining dot >= 2(87/100)^2-1>1/2 by the angular triangle inequality. Thus the near-edge graph is exactly the two fixed edges.

Take the half-sum and half-difference of each pair. Call the four inter-pair dots A,B,C,D (sum-sum, sum-difference, difference-sum, difference-difference). Put a=d/2, b=1-d/2, c=h/2, e=1-h/2. The half-sum/difference Gram is

    M = [[a,0,A,B],[0,b,C,D],[A,C,c,0],[B,D,0,e]].

All four cross dots are z_st=A+tB+sC+stD, s,t in {-1,1}. A real quadruple (A,B,C,D) is physically feasible if and only if M is PSD and all four z_st<=1/2. Indeed the invertible sum/difference transformation gives the original unit-diagonal Gram, and its rank is at most four, hence realizable in R^5. This criterion also handles zero deficits without division. Averaging the z constraints gives A+|D|<=1/2. PSD gives A^2<=ac=U and D^2<=be=V. Here |A|<=.065, sqrt(V)>=.935; consequently (1/2-A)^2<V. Setting B=C=0 leaves a feasible Gram whenever |A|<=sqrt(U), |D|<=1/2-A, since M then splits into two PSD 2-by-2 blocks.

For positive a,c, the normalized 2-by-2 cross matrix is a contraction, being the matrix of dot products of two orthonormal 2-frames. Its row and column squared norms are <=1. This implies

    B^2 <= ae min(1-A^2/U, 1-D^2/V)
    C^2 <= bc min(1-A^2/U, 1-D^2/V).

When U=0 take A=0 and replace 1-A^2/U by 1. The same inequalities follow by extending the nonzero normalized pair directions to orthonormal 2-frames in R^5, or directly by Cauchy and Bessel.

## All normalized zonal harmonic degrees

Use the typed lift defined in the preceding public note (commit 4bcb301f8ea31b13b86aa125c63df2a2ea64696d). Let c0=e_0, u and v be the basis vectors of the types of g01 and g23 (the original seven near types), alpha=u-c0, gamma=v-c0. R_k=binom(43,k)/binom(4,k). For any scalar polynomial P with P(1)=1, replace g_ij by P(g_ij) in that note's explicitly defined H lift. Then exactly

    H_P = C_P + D_type sum_(s,t) P(z_st)
    C_P = 4 R1 c0 c0^T + 2 R2 [(u u^T-c0 c0^T)+P(d-1)u u^T
                                 +(v v^T-c0 c0^T)+P(h-1)v v^T]
    K = R2 c0 c0^T + R3(alpha c0^T + c0 gamma^T) + R4 alpha gamma^T
    D_type = K+K^T.

Proof: expand the inclusion terms as in the previous degree-one proof. The diagonal, same-pair, and cross-pair coefficient matrices do not depend on P. Every ordered cross-pair matrix is K or its transpose and P is evaluated at the same symmetric dot; collect terms. This works for any normalized Gegenbauer degree (in dimension 5, P0=1,P1=t,(k+3)P_(k+1)=(2k+3)tP_k-kP_(k-1)). The cross power sum has the exact polynomial formula

    sum z_st^m = 4 sum multinomial(m;i,j,k,l) A^i B^j C^k D^l,

where i+j+k+l=m, j+l and k+l are both even. This follows by the two sign sums. In particular sum z=4A, sum z^2=4(A^2+B^2+C^2+D^2), and sum z^3=4[A^3+3A(B^2+C^2+D^2)+6BCD]. No finite grid restriction is used.

## Combined cap rows and degrees 1,2

For nonnegative weighted original u_cap threshold rows, let the total cap polynomial for anchor 01 be c_d + a_d A^2 + b_d B^2. For a row of weight w, threshold T and cap parameter kappa, include its contribution only when d<=T:

    k=301/200*d*(2-d)^2
    c_d += -w*k*(100d^3-1720d^2+7396d-80*kappa*d)
    a_d += -16*w*k*(1025d-57605/2+20500h)
    b_d += -16*w*k*(1025d-16605/2+20500(1-h)).

This is obtained from the preceding cap formula by p+q=4A, p-q=4B. The anchor 23 uses swapped d,h and C instead of B. There are no other near edges. The off-axis penalties b_d,b_h are nonpositive throughout the stated deficit range. Let beta_i=<Y_i,D_type> for symmetric multipliers of degree i (no sign assumption on beta_i). Subtract the fixed harmonic constants <Y_i,C_i>. Since P1=t and P2=(5t^2-1)/4, the joint objective is the following exact quadratic:

    q(A,B,C,D)=k0+l A+p A^2+qB B^2+qC C^2+qD D^2
    k0=c_d+c_h-beta_2, l=4 beta_1, p=a_d+a_h+5 beta_2,
    qB=b_d+5 beta_2, qC=b_h+5 beta_2, qD=5 beta_2.

**Sharp sign-qualified price.** If qB,qC<=0, the maximum over the entire physical fiber equals the maximum, for |A|<=sqrt(U), of

    k0+l A+p A^2 + max(0,qD)*(1/2-A)^2.

Proof: dropping qB B^2+qC C^2 is an upper bound; the admissible D interval gives exactly the displayed upper bound for fixed A. The bound is attained by B=C=0 and D=0 when qD<=0, D=1/2-A otherwise. The PSD and dot constraints were verified above for this construction. Evaluate the two endpoints and the stationary vertex when the quadratic is concave and the vertex lies in the interval. This is an exact scalar computation with algebraic endpoints. It includes every beta_2<=0 and also positive beta_2 whenever both mixed cap penalties dominate it.

The old restriction |A|=sqrt(U), B=C=D=0 is NOT valid for arbitrary higher harmonics, even with a PSD rank-one multiplier. For d=9/100,h=1/25 the two types differ, and the vector w with w0=0,w_type(d)=1,w_type(h)=-1, others zero, has Y2=ww^T and beta_2=-2 R4. With no cap rows and beta_1=0, A=B=C=D=0 maximizes the quadratic. The old rank-three endpoints A=+/-3/100,D=0 have an exact objective loss 111069/100 (unnormalized). This refutes extension of the old attaining family, not the previous degree-one theorem or any 43-point code.

**All-sign upper price.** For a fixed A, let r=1-A^2/U (r=1 if U=0), W=(1/2-A)^2, J=max(qB,0)ae+max(qC,0)bc. For every physical fiber,

    q <= k0+l A+p A^2 + max_(w in {0,W,min(W,V(1-r))}) [qD w+J min(r,1-w/V)].

Proof: the squared contraction inequalities and nonpositive discarded terms yield the expression with w=D^2 in [0,W]. It is piecewise linear in w with the sole possible kink V(1-r), so testing these three points is sufficient. This bound is exact in the sign-qualified case; otherwise it is an outer relaxation, not an asserted sharp price. For U>0, the remaining upper bound can be maximized by splitting the A interval where V A^2/U=(1/2-A)^2. On each piece all candidate expressions are quadratics in A. Their finite maxima are given by the same endpoint/vertex rule. If U=0, A=0. No proof of equality for the unrestricted signs is claimed.

## Higher odd degrees and curvature-controlled removal of mixed coordinates

Let phi(t)=sum_i beta_i P_i(t) be any polynomial combination of the higher cross harmonics, and let L>=0 be a verified upper bound of phi'' on [-1,1/2] (a conservative absolute bound on [-1,1] suffices). Pair the four cross dots around A+D and A-D. Each centered second difference is <=L times the square of its displacement, by integrating the second derivative on both intervals. Thus

    sum phi(z_st) <= 2phi(A+D)+2phi(A-D)+2L(B^2+C^2).

All intervals are within [-1,1/2] because their endpoints are physical dots. If the other mixed-coordinate penalties qB,qC are each <=-2L, setting B=C=0 never decreases the combined objective; the exact conditional pricing then reduces to a bivariate polynomial in A,D over |A|<=sqrt(U), |D|<=1/2-A. Without this sufficient sign test the displayed upper bound remains rigorous, but the reduced bivariate value alone need not be sharp. This directly accommodates degree 3 and 5, for which |P3''|<=21/2 and |P5''|<=105 on [-1,1]. No claim of optimizing the remaining bivariate polynomial or pricing all 124 PSD blocks.

## Reproducibility and attribution

All fixtures in check.cjs are generated rationally; no third-party matrices are redistributed. The previous note supplies the explicit typed inclusion formula and cap polynomial: https://github.com/zpsparks2026/optimizationproblems/tree/4bcb301f8ea31b13b86aa125c63df2a2ea64696d/research-notes/tao-029-double-pair-typed-price. The original sharp cap and weighted pricing notes are at commits 4dcd4639e5143bd3115365181f140931293c5ef6 and 40ec8a5ceacf355e11a380fdf0ba439317190722. Run node check.cjs for exact arithmetic regression tests, not a substitute for the universal proof. Tao's catalogue on December 16 still lists 40–44; Tomar's October 27, 2026 preprint reports <=43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/). No unrestricted improvement or catalogue entry asserted. Independent review and native certification pending.
