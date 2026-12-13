# Shifted affine profile and a sharper asymptotic exponent-two coefficient

Zach Sparks (falsIF.ai), December 13, 2026. Derivation and exact supplementary checks with GPT-6.2. Public provisional analytical companion to catalogue PR #681 (2*); no new exponent record, external verification, full claim-specific native evaluation, kernel certification, or Governor release claimed.

## Theorem

For every infinite-dimensional complex Hilbert space H, and also every nonzero unital complex C*-algebra A whose unit is properly infinite, with m as in catalogue problem 85a in the corresponding algebra,

    limsup_{eps -> 0+} m(eps)/log^2(1/eps)
      <= 14052584000/113614281 < 124.

This improves the previously posted asymptotic coefficient <145 (December 13, 2026, pinned [joint-row proof](https://github.com/zpsparks2026/optimizationproblems/blob/8fc539d133e154343ab06ef00fc56a8d7cc846b0/falsifai-research/c85a-exponent-two/JOINT_ROW_BALL.md)). It does not improve the exponent 2 or the previously stated uniform all-epsilon coefficients. The improvement uses an affine profile starting strictly below 1/2, which is outside the coefficient class of several earlier internal geometric obstruction lemmas, and a joint right-support envelope for the nonlinear terms. The explicit proof below is for integer n>=50000; this restriction is immaterial for the limsup.

## 1. Weighted lift and suffix weights

In a unital C*-algebra B with orthogonal isometries u,v (u*u=v*v=1, u*v=0), choose

    a0=3/10, k=1/2, h=k/n, a_i=a0+ih, beta_i=1-a_i,
    a=a_n=4/5, b=1-a=1/5, c_i=beta_(i+1) for i<n, c_n=0.
    M=248/25, K=97/5, delta=1/(Kn^2), lambda=n delta.

Set z_1=z_(n+1)=0, p_i=-a_i z_i v* -c_i z_(i+1)u*. Then T(p)_i=[v,p_i]+[u,p_(i-1)]=z_i-E_i(z) for i=2,...,n. In any faithful unital Hilbert space representation, with W eta=(v*eta,u*eta), WW*=I and

    E_i(z)=W* [[a_i z_i,c_i z_(i+1)],[a_(i-1)z_(i-1),beta_i z_i]] W.

This follows by direct multiplication and a_i+c_(i-1)=1. No exhaustive-range assumption. Put d_n=1 and d_i/d_(i+1)=sqrt(a_i/c_i), i=2,...,n-1. Use the complete norm ||z||_d=max_(2<=i<=n) d_i||z_i||.

Unlike earlier profiles, adjacent ratios may be below 1. To justify the unweighted norm transfer, let g(x)=atanh(x-2/5), G=int_0^1 g(x)dx. The weights satisfy log(d_i/d_(i+1))>=g(i/n), since c_i<=beta_i. As g increases, log d_2 >= nG-2g(1). By oddness G=int_(2/5)^(3/5) atanh(t)dt>=1/10 and g(1)=log 2<1. Hence d_2>1 for n>=50000. The ratios d_i/d_(i+1) increase with i (numerators increase, denominators decrease), so log d_i is a concave discrete sequence; its minimum occurs at an endpoint. Thus every d_i>=1. This step is necessary: earlier monotonic-weight arguments do not apply.

Weighted E interior block norm is bounded by the Frobenius norm of the scalar block norm comparison (use Cauchy-Schwarz on input component norms), whose squared sum is exactly

    a_i^2+beta_i^2+a_i(beta_i-h)+(a_i-h)beta_i=1-h.

Omit boundary terms when absent. Consequently nonterminal E rows have weighted norm at most 1-h/2. At the terminal row, use the sharper 2-by-2 spectral comparison Q=[[a,0],[sqrt(a b),b]]. The true lower-left entry is sqrt((a-h)b)<=sqrt(ab); the spectral norm of a nonnegative matrix is monotone entrywise by application to absolute values. At r=8991/10000, r^2 I-Q^T Q has diagonals r^2-a and r^2-b^2, both positive, and determinant

    (r^2-a)(r^2-b^2)-ab^3=396535762561/10000000000000000>0.

Hence E_n has norm <=r. The same row support comparison for p gives d_i||p_i||<=M sqrt(a_i) for i>=2 when ||z||_d<=M, since a_i^2+a_i c_i<=a_i. Also p_n u=0 and ||p_n||<=aM. At i=1 we have ||p_1||<=M/d_2.

## 2. Joint right-support envelope, exact global certificate

Set s_n=1 and all other s_i=0. Define F_i=s_i+E_i+lambda N_i, where N_i=-(i/n)p_(i+1)-p_i u p_n and N_n=0. For x=i/n, i<n,

    N_i=z_(i+1)(x a_(i+1)1-a c_i z_n)v*
           +x c_(i+1) z_(i+2)u*.

The displayed ordered product is essential; no commuting z_i assumption. For ||z||_d<=M, the two right-support columns of N_i have weighted norm (divided by M) at most

    sqrt(a_i/c_i)(x a_(i+1)+a M c_i),
    x sqrt(a_i a_(i+1)c_(i+1)/c_i) <= x sqrt(a_i a_(i+1)).

The second column is zero for i=n-1. Orthogonality of the domain supports (the row acts on W eta) bounds d_i||N_i||/M by the Euclidean norm of these two numbers. This is a norm bound on actual operators, not a truncated moment relaxation.

Set H0=1/100000, A(x)=3/10+x/2, B(x)=1-A(x), and T=K(k/2-1/100000). Since h<=H0, c_i=B(x)-h>=B(x)-H0>0, and a_(i+1)<=A(x)+H0, the squared bound above is no greater than

    A/(B-H0) [x(A+H0)+a M B]^2 + x^2 A(A+H0).

It is strictly less than T^2 for all x in [0,1]. To see this, multiply by B-H0 and form the quartic polynomial

    P=T^2(B-H0)-A[x(A+H0)+aMB]^2-(B-H0)x^2 A(A+H0).

Its degree-four Bernstein coefficients, in order (basis binom(4,j)x^j(1-x)^(4-j)), are exactly

    180153086204070591/25000000000000000,
    86624449891458091/25000000000000000,
    161920086436536773/75000000000000000,
    28641839716233091/25000000000000000,
    421899353620591/25000000000000000.

All are positive, so P>0 on the entire interval, not just a grid. They can be reproduced by expanding P=sum p_i x^i and taking B_j=sum_(i<=j) p_i binom(j,i)/binom(4,i).

With eta=1/(100000 n), the nonterminal radius estimate is

    d_i||F_i(z)||/M <= 1-h/2+T/(Kn) = 1-eta.

At the terminal row, M(1-r)-1=29/31250 > M eta for n>=50000. Therefore F maps the closed ball into radius (1-eta)M, uniformly for the actual algebra.

## 3. Finite polynomial existence and residual

For completeness, the elementary polynomial homotopy used in the preceding companion gives a finite witness. Put R=1+eta/2, P_0(t)=0 and P_(ell+1)(t)=t F(P_ell(t)). These polynomials have weighted norm <=M for |t|<=R, inductively since R(1-eta)<1. Their successive differences are divisible by t^(ell+1), by the linear and ordered quadratic difference identities. On |t|=R the quotient has norm <=2M/R^(ell+1); applying maximum modulus to norm-one complex linear functionals and Hahn-Banach gives the same bound at t=1. Set ell=200000 n(2n+20) and z=P_ell(1)=F^ell(0). Bernoulli gives R^(200000 n)>=2. Thus ||z||_d<=M and

    ||F(z)-z||_d <= 2M 2^(-(2n+20)).

This also proves convergence to an exact fixed point by the summable successive differences if desired. The finite polynomial witness avoids a contraction requirement, but no efficient bit complexity or numerical stability is asserted.

Set b_i=n p_i. With J the lower identity shift, J_u the lower u shift, V the diagonal v, U the upper shift U_(i,i+1)=i1, and C_b the last column b, set X_0=J+delta C_b, D_0=delta^(-1)(J_u+V)+U+C_(bu). Direct commutator expansion (Tao's template, detailed in the [original proof](https://github.com/zpsparks2026/optimizationproblems/blob/8fc539d133e154343ab06ef00fc56a8d7cc846b0/falsifai-research/c85a-exponent-two/PROOF.md)) gives [D_0,X_0]=I+C_res with

    res_i=[v,b_i]+[u,b_(i-1)]+delta i b_(i+1)
           +delta b_i[u,b_n]-n1_(i=n),

where b_0=b_(n+1)=0. For i>=2, res_i=n(z_i-F_i(z)), hence ||res_i||<=2Mn 2^(-(2n+20)). For i=1, use ||b_1||,||b_2||<=Mn/d_2, ||b_n||<=aMn, and b_nu=0, to get

    ||res_1|| <= [2Mn+M/(Kn)+aM^2/K]/d_2 <=21n/d_2

for n>=50000.

## 4. Transfer and exact asymptotic bound

Let q=13/5, S=diag(q^(i-n)1), D_q=q SD_0 S^(-1), X_q=q^(-1) SX_0 S^(-1). Since all d_i>=1, ||b_i||<=Mn; the last-column geometric factors have sum <=q/(q-1). Orthogonality J_u*V=0 gives ||q J_u+V||<=sqrt(q^2+1). Therefore

    ||X_q||<=1+M/(Kn(q-1)),
    ||D_q||<=K q sqrt(q^2+1)n^2+[1+Mq^2/(q-1)]n,
    ||[D_q,X_q]-I||<=21n q^(-(n-1))/d_2
                     +2Mn q/(q-1) 2^(-(2n+20)).

Define beta=log q+G>0. Since log d_2>=nG-2log 2, the first residual term is at most 84 q n exp(-beta n). Also G<= (1/5)log 2, so beta<log 4 by 2q^5<4^5, and the second term is O(n exp(-beta n)). For L=log(1/eps), take n=ceil((L+2log(L+1))/beta); both n and n+1 suffice eventually and n/L tends to 1/beta. Thus the normalized limsup is bounded by K q sqrt(q^2+1)/beta^2.

The first twelve positive terms in the atanh expansion for log q=2 atanh((q-1)/(q+1)), plus the integrated positive series for G=int_(2/5)^(3/5)atanh(t)dt, give beta>10659/10000. Also sqrt(q^2+1)<1393/500 by rational squaring. Consequently

    K q sqrt(q^2+1)/beta^2
       < (97/5)(13/5)(1393/500)/(10659/10000)^2
       = 14052584000/113614281 < 124.

Identify H^n unitarily with H by an orthonormal basis partition, including nonseparable H. For properly infinite A, apply the two-size unital isometric embedding of M_n(q0 A q0) direct_sum M_(n+1)(A) into A explicitly proved in Section 4 of [WEIGHTED_RESIDUAL.md](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md). Both summands contain orthogonal isometries relative to their units. Apply the above estimates separately, balance each pair by reciprocal scalar rescaling (nonzero since residual<1), then embed. The maximum residual and maximum product give the same asymptotic coefficient for A; n+1 has the same asymptotics. No finite-dimensional matrix evidence is substituted for the infinite-dimensional argument.

## Reproduction, credit and review status

Run python3 shifted_profile_check.py (standard library only). The exact supplementary checker verifies global Bernstein positivity, the terminal spectral certificate, rational logarithmic and coefficient bounds, 44 boundary/row samples and two negative controls (K=19 fails the stated global envelope at x=1; r=.899 fails the terminal PSD comparison). These controls are not a proof of universal norm identities; the derivation above supplies them. Initial local checker syntax and zero-leading-coefficient bookkeeping errors were corrected before the successful run. No external datasets or third-party source code redistributed.

Prior work: Terence Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131; Krishna–Johnson, https://arxiv.org/abs/2104.02035; Bilich exponent four and Jacob provisional exponent three as credited in the [catalogue](https://teorth.github.io/optimizationproblems/constants/85a.html). Catalogue checked December 13: lower 1, established upper 4, Jacob 3*, Sparks 2*, PR #681 merged December 11. Targeted Feng catalogue PR search returned zero, not exhaustive. Existing exponent 2* remains starred. This is a quantitative companion, not a second catalogue exponent record; full independent review, native admission/execution and kernel certification remain outstanding.
