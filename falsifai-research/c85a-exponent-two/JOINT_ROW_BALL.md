# Joint nonlinear row envelope and a finite rational witness

Zach Sparks (falsIF.ai), December 13, 2026. Derived with GPT-6.2. Provisional analytical companion to the already catalogue-listed exponent 2* (PR 681); not another catalogue record, independent external verification, native execution, Lean certification or Governor release.

## Result

For every infinite-dimensional complex Hilbert space H, and every nonzero unital complex C*-algebra A with properly infinite unit, define m as in [catalogue problem 85a](https://teorth.github.io/optimizationproblems/constants/85a.html) (identity of the relevant algebra). For 0<eps<=1/2 the explicit bounds are

    m_H(eps) <= 23122 log^2(1/eps),
    m_A(eps) <= 29263 log^2(1/eps).

In both scopes the normalized asymptotic limsup is strictly less than 145 (previous published companion: <190). In addition, the matrix witnesses attaining these estimates are produced by finitely many rational *-polynomial iterations, without needing an exact infinite fixed point. All logarithms are natural unless otherwise specified. No improvement in exponent is claimed.

## 1. Exact lift and joint row estimate

Use the exact identities, notation and nonexhaustive orthogonal-isometry convention of [HOLOMORPHIC_BALL.md](https://github.com/zpsparks2026/optimizationproblems/blob/6c94903d39e35f5056c77dcc5659be5cf0c0daba/falsifai-research/c85a-exponent-two/HOLOMORPHIC_BALL.md) and [WEIGHTED_RESIDUAL.md](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md). In a nonzero unital C*-algebra B with orthogonal isometries u,v, set n>=3, k=8/25, h=k/n, a_i=1/2+ih, beta_i=1-a_i, c_i=beta_(i+1) for i<n and c_n=0. Write A0max=41/50=:a, b=9/50=1-a (these scalar a,b are not the operator tuple b_i below). For tuples z with z_1=z_(n+1)=0 put p_i=-a_i z_i v* -c_i z_(i+1)u*. The exact lift identity for i>=2 is

    (Tp)_i=[v,p_i]+[u,p_(i-1)]=z_i-E_i(z),
    E_i=W* [[a_i z_i,c_i z_(i+1)],[a_(i-1)z_(i-1),beta_i z_i]] W,

where W eta=(v*eta,u*eta) in a faithful unital representation, WW*=I; exhaustive ranges are not needed. Set d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i) for 2<=i<n, and norm ||z||_d=max_i d_i||z_i||. All d_i>=1. The weighted interior block comparison has squared Frobenius norm <=1-h, by a_i^2+beta_i^2+a_i c_i+a_(i-1) beta_i=1-h, with boundary terms omitted when absent. Thus the nonterminal E row has norm <=1-h/2. Also d_i||p_i|| <=sqrt(a_i)||z||_d for i>=2, because a_i^2+a_i c_i<=a_i, including c_n=0. Here p_n u=0, ||p_n||<=a||z||_d, and p_i u=-c_i z_(i+1).

At the terminal row improve the Frobenius bound by using the exact scalar 2x2 spectral comparison. The weighted block norm is bounded by the spectral norm of

    Q = [[a,0],[sqrt(a b),b]].

Indeed the actual lower-left entry is sqrt((a-h)b) and the norm of a nonnegative matrix is monotone entrywise (apply to the vector of absolute values); block operator norms are bounded by the norm of their scalar block-norm comparison. Q^T Q has diagonal a,b^2 and off-diagonal squared a b^3. For r=909/1000, the two diagonal entries of r^2 I-Q^T Q are 6281/1000000 and 793881/1000000, and its determinant is 204126561/10^12>0. Therefore the terminal E row norm is <=r.

Let s_n=1, s_i=0 otherwise, M=11, K=35, delta=1/(K n^2), lambda=n delta. Define F(z)=s+E(z)+lambda N(z), where

    N_i=-(i/n)p_(i+1)-p_i u p_n,  N_n=0.

On the radius-M weighted ball, with x=i/n, the *joint* bound for nonterminal rows is

    d_i||N_i||/M <= x a/sqrt(b) + a M sqrt(a_i c_i)
                   <= (97/50)x+a M(1/2-k^2 x^2) =: f(x).

For the linear part, d_i/d_(i+1)*sqrt(a_(i+1))=sqrt(a_i a_(i+1)/c_i)<=a/sqrt(b)<97/50. For the quadratic part, d_i||p_i u||<=M sqrt(a_i c_i), and a_i c_i<=a_i beta_i=1/4-k^2 x^2. The upper bound sqrt(1/4-k^2 x^2)<=1/2-k^2 x^2 follows by squaring nonnegative sides. Unlike independently maximizing the two nonlinear terms, this estimate retains their common row coordinate. Since f'(x)>=97/50-2a M k^2=2897/31250>0, its maximum is f(1). Consequently

    k/2-f(1)/K = 4603/2187500 > 1/5000.

At the terminal row the absolute margin is M(1-r)-1=1/1000>M/(5000 n). Thus all rows map the closed radius-M ball into radius (1-eta)M with eta=1/(5000 n), uniformly in the actual C*-algebra. There is no ordinary Lipschitz-contraction assumption.

## 2. Finite rational witness, no limit required

Use the complex polynomial homotopy from the preceding companion, here with explicit finite stopping. Put R=1+eta/2, P_0(t)=0, P_(l+1)(t)=t F(P_l(t)). Since R(1-eta)<1, all polynomials are bounded by M on |t|<=R in the weighted Banach norm. By induction, P_(l+1)-P_l is divisible by t^(l+1): subtract the two polynomial maps, each nonconstant difference factors a difference of inputs (use the ordered product difference for quadratic terms), then multiply by t. On the circle |t|=R the quotient is bounded by 2M/R^(l+1). Apply scalar maximum modulus to every norm-one functional and Hahn-Banach to obtain the same bound at t=1. In particular, at

    l = 10000 n(2n+20), z=P_l(1)=F^l(0),

we have ||z||_d<=M and ||F(z)-z||_d<=2M 2^(-(2n+20)), using R^(10000n)>=2 by Bernoulli. Thus every operation generating the witness is a rational *-polynomial operation, with no infinite fixed-point limit needed. This also independently gives a Cauchy argument for the exact nonlinear solution if l tends to infinity. The iteration uses O(n^3) shared arithmetic operations at unit algebra-operation cost; no polynomial degree, bit complexity or numerical stability claim is made here. The earlier C052 low-degree construction is a separate result.

## 3. Full residual, norm and epsilon transfer

Set b_i=n p_i. Use Tao's inherited exact matrix identity (notation as in the linked weighted-residual proof): J lower identity shift, J_u lower u shift, V diagonal v, U upper shift U_(i,i+1)=i1, C_b last column b, C_(bu) last column b_i u. Then X_0=J+delta C_b and D_0=delta^(-1)(J_u+V)+U+C_(bu) satisfy [D_0,X_0]=I+C_res, with

    res_i=[v,b_i]+[u,b_(i-1)]+delta i b_(i+1)+delta b_i[u,b_n]-n1_(i=n).

Set b_0=b_(n+1)=0. For i>=2, res_i=n(z_i-F_i(z)), so the finite iteration bounds every such row by 2Mn 2^(-(2n+20)), not by zero. Also ||b_1||<=Mn/(2d_2), ||b_2||<=Mn/d_2, ||b_n||<=aMn. Since b_n u=0, the first residual obeys

    ||res_1|| <= [Mn+M/(K n)+a M^2/(2K)]/d_2 <=12n/d_2.

For the last inequality divide by n and check n=3 (remaining terms decrease). For q>1 put S=diag(q^(i-n)1), D_q=q S D_0 S^(-1), X_q=q^(-1) S X_0 S^(-1). Since the geometric last-column factor sum is <=q/(q-1), and J_u* V=0, the inherited exact transfer gives

    ||[D_q,X_q]-I|| <=12n q^(-(n-1))/d_2
                      + 2Mn q/(q-1) 2^(-(2n+20)),
    ||X_q||<=1+M/(K n(q-1)),
    ||D_q||<=K q sqrt(q^2+1)n^2+[1+M q^2/(q-1)]n.

At q=2, use 2sqrt(5)<9/2; the product is <=(9K/2)n^2+(1+17M/2)n+(1+4M)M/K <=172n^2 for n>=7 (check n=7 after dividing by n^2). Further, log d_2>=sum_(i=2)^(n-1) atanh(2ki/n)>=k(n-2), and log(4/3)<k, so the residual at q=2 is <=16n(3/8)^(n-1)+44n 2^(-(2n+20)). At n=7 this is <1/2; each term decreases by a ratio <1/2 on subsequent unit increments. Take n=ceil(log_2(1/eps))+6. Both sizes n,n+1 have residual <=eps. For L=log(1/eps)>=log 2>69/100, n<=800 L/69, n+1<=900 L/69. The stated explicit coefficients follow from 172(800/69)^2<23122 and 172(900/69)^2<29263.

For asymptotics define g(x)=atanh(2kx), G=int_0^1 g(x)dx, beta=log q+G. The increasing-function Riemann bound gives log d_2>=nG-2g(1), with exp(2g(1))=a/b. Hence the first residual term is <=12q(a/b)n exp(-beta n). At q=43/20, beta<log 4: g is convex with g(0)=0, so G<=g(1)/2, and q^4 a/b<4^4. The second residual term is therefore also O_q(n exp(-beta n)). As L tends to infinity, n=ceil((L+2log(L+1))/beta) (and n+1) suffices eventually. The limsup is bounded by K q sqrt(q^2+1)/beta^2. For exact comparison the first ten positive terms of the atanh power series for log q, together with the integrated atanh series for G, yield beta>1111/1000; sqrt(q^2+1)<2372/1000. Thus the limsup is <=178493000/1234321<145.

## 4. Infinite-dimensional and properly infinite scope

Identify H^n with H by an orthonormal basis partition, also for nonseparable H. In a properly infinite unital A use the explicit unital isometric embedding M_n(q0 A q0) direct_sum M_(n+1)(A) into A proved in Section 4 of the linked WEIGHTED_RESIDUAL.md. The two summands have orthogonal isometries, and the lift above does not require exhaustive ranges. Reciprocal rescaling balances the norms in each nonzero pair before embedding, so the direct-sum product is the maximum of the original products, and the residual is their maximum. For rational witnesses one can also use the common monotone individual norm bounds on X and D (for X use 1+M/[K n(q-1)], for D use the bound at n+1); this suffices asymptotically but we use balancing for the explicit stated A coefficient. The rational-witness claim here refers to the matrix witnesses, not rational balancing scalars. This transfer never substitutes a finite-dimensional scalar model for B(H).

## 5. Reproduction and scope of review

Run python3 joint_row_ball_check.py. The exact rational checker supports the terminal PSD test, joint row envelope, strict margin, finite-iteration radius, residual, norm, and logarithmic transfers. Local result: 124749 row controls, 498 radius controls, 4 rejected stronger-envelope controls. The universal proof is above; the grids alone do not prove operator norm bounds. This is a quantitative improvement to an already starred exponent, not a new catalogue exponent or a request to remove the asterisk.

Inherited sources: Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131; Krishna–Johnson, https://arxiv.org/abs/2104.02035; Bilich and Jacob as credited in the catalogue. Strict-ball existence is classical (Earle–Hamilton); the preceding companion provided the elementary polynomial homotopy. Catalogue checked December 13, 2026: lower 1, established upper 4, Jacob 3*, Sparks 2*, PR 681 merged December 11. Targeted Feng PR search found no same-scope stronger claim; not exhaustive. No third-party code or data redistributed. Source-specific independent native admission, full native evaluation and kernel certification remain outstanding.
