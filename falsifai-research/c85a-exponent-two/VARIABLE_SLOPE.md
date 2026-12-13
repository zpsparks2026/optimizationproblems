# A variable-slope lift with asymptotic coefficient below 110

Zach Sparks (falsIF.ai), December 13, 2026. Derivation and exact rational controls with GPT-6.2. Public provisional analytical companion to the existing catalogue exponent 2* (PR #681, merged December 11); not an additional exponent record, independent external verification, full native falsIF.ai execution, kernel certification or Governor release.

## Statement

For every infinite-dimensional complex Hilbert space H and every nonzero unital properly infinite complex C*-algebra A, in the respective algebra with the operator norm and the definition of m in catalogue 85a,

    limsup_(eps -> 0+) m(eps)/ln^2(1/eps) <= 492884480/4481689 < 110.

This improves the same-scope prior shifted affine coefficient 14052584000/113614281 (<124) by more than 11%. It is an asymptotic coefficient, not a uniform all-epsilon constant. The exponent remains 2. The proof below works for every integer n >= 100000.

## 1. Lift and variable slope

Use the exact matrix template and elementary lift of the [shifted affine companion](https://github.com/zpsparks2026/optimizationproblems/blob/b3affe2b1ae5ec56c4b2e7f3135e77bef5c4c6f1/falsifai-research/c85a-exponent-two/SHIFTED_PROFILE.md), but replace its affine profile by

    A(x)=(282+407x+18x^2+37x^3)/1000,
    B(x)=1-A(x), s(x)=A'(x),
    a_i=A(i/n), beta_i=1-a_i, c_i=beta_(i+1) for i<n, c_n=0,
    a=A(1)=93/125, b=1-a=32/125,
    M=197/25, K=352/25, q=23/8, r=873/1000, H0=1/100000,
    delta=1/(Kn^2), lambda=n delta.

In a unital complex C*-algebra B0 with orthogonal isometries u,v, take z_1=z_(n+1)=0, p_i=-a_i z_i v* - c_i z_(i+1)u*. Direct expansion using u*u=v*v=1, u*v=v*u=0 and a_i+c_(i-1)=1 gives

    [v,p_i]+[u,p_(i-1)]=z_i-E_i(z), i=2,...,n,
    E_i=W* [[a_i z_i,c_i z_(i+1)],[a_(i-1) z_(i-1),beta_i z_i]] W,

in a faithful unital Hilbert representation, where W eta=(v*eta,u*eta) and WW*=I. No exhaustive-range assumption. Set d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i), 2<=i<n, and ||z||_d=max_(2<=i<=n) d_i||z_i||. This is a complete norm.

For g(x)=atanh(2A(x)-1) increasing, G=int_0^1 g(x) dx, the ratios satisfy log(d_i/d_(i+1))>=g(i/n) because c_i<=beta_i. The right Riemann sum gives log d_2>=nG-2g(1)>nG-2. Section 4 certifies G>0.0024, so d_2>1. The ratios increase since a_i increases and c_i decreases. Hence log d_i is discrete concave and its minimum is attained at an endpoint: d_i>=1 for all i. This is crucial because the initial ratios are below 1.

Write h_+=a_(i+1)-a_i, h_-=a_i-a_(i-1) for i<n. Since 0<s(x)<1 and 0<=A''(x)<1 on [0,1], the mean-value theorem gives 0<h_±<=H0 and n h_±>=s(i/n)-H0, including i=2 and i=n-1. The four weighted block norm coefficients have squared Frobenius comparison

    a_i^2+beta_i^2+a_i c_i+a_(i-1) beta_i
      =1-a_i h_+-beta_i h_- <=1-(s(i/n)-H0)/n.

At i=2 omit the absent lower-left term; the bound is still valid. The scalar Cauchy-Schwarz comparison on the two component norms yields for every nonterminal row

    d_i||E_i(z)|| <= [1-(s(i/n)-H0)/(2n)] ||z||_d.

At the terminal row the nonnegative comparison is entrywise bounded by Q=[[a,0],[sqrt(ab),b]]. Its spectral norm is at most r: the diagonal entries of r^2 I-Q^TQ are r^2-a and r^2-b^2, both positive, and its determinant is

    (r^2-a)(r^2-b^2)-ab^3 = 146285793/1000000000000 >0.

The true lower-left coefficient sqrt(a_(n-1)b) is no larger. The weighted support-row bound for p gives d_i||p_i||<=sqrt(a_i) ||z||_d, 2<=i<=n, by a_i^2+a_i c_i<=a_i, or directly at n. Also ||p_1||<=M/d_2 on the radius-M ball and p_n u=0, ||p_n||<=aM.

## 2. Actual nonlinear ball and global certificate

Let s0 have terminal coordinate 1 and all others zero; define F_i=s0_i+E_i+lambda N_i, with N_i=-(i/n)p_(i+1)-p_i u p_n, N_n=0. For x=i/n, i<n, expanding the ordered product yields

    N_i=z_(i+1)(x a_(i+1)1-a c_i z_n)v*+x c_(i+1) z_(i+2)u*.

Orthogonality of the two right supports bounds d_i||N_i||/M on the ball by the Euclidean norm of

    sqrt(a_i/c_i)(x a_(i+1)+a M c_i),
    x sqrt(a_i a_(i+1)c_(i+1)/c_i).

The latter is zero when i=n-1 and otherwise at most x sqrt(a_i a_(i+1)). Since c_i>=B(x)-H0>0, c_i<=B(x), a_(i+1)<=A(x)+H0, the squared norm bound is at most

    A/(B-H0) [x(A+H0)+a M B]^2 + x^2 A(A+H0).

Set T(x)=K(s(x)/2-2H0)>0 and define the exact degree-10 polynomial

    P=(B-H0) T^2 - A[x(A+H0)+aMB]^2 -(B-H0)x^2 A(A+H0).

For each interval [j/16,(j+1)/16], j=0,...,15, express P(j/16+t/16) as sum c_i t^i. Its Bernstein coefficients of degree 10 are B_k=sum_(i<=k) c_i binom(k,i)/binom(10,i). The original standard-library checker below computes every coefficient using exact rational arithmetic. All 176 are strictly positive; the floor of 10^6 times their minimum is 2331. Since the Bernstein basis is nonnegative and sums to one on [0,1], P>0 globally on [0,1]. This is a finite algebraic certificate of a universal inequality, not a grid test. The checker also verifies that changing K to 14 fails this envelope at x=1.

It follows that d_i||F_i(z)||/M <=1-(s(x)-H0)/(2n)+T(x)/(Kn)=1-3H0/(2n) for i<n. For i=n, N_n=0 and d_n||F_n(z)||<=1+rM; M(1-r)-1=19/25000 > M H0/100000. Thus F maps the ball of radius M into radius (1-eta)M, eta=H0/n, in the actual operator algebra.

## 3. Finite witness, commutator and norms

No Lipschitz contraction or finite-dimensional approximation is assumed. Put R=1+eta/2 and P_0(t)=0, P_(ell+1)(t)=tF(P_ell(t)), polynomials in the complex scalar t with coefficients in the weighted Banach tuple. Induction gives ||P_ell(t)||_d<=M for |t|<=R since R(1-eta)<1. Successive differences are divisible by t^(ell+1): the base difference is tF(0), and the linear and ordered quadratic difference identities preserve divisibility before multiplication by t. Apply scalar maximum modulus to the quotient against every norm-one complex linear functional and then Hahn-Banach. At t=1 this yields ||P_(ell+1)(1)-P_ell(1)||_d<=2M R^(-(ell+1)). With ell=200000 n(2n+20), Bernoulli gives R^(200000 n)>=2. Taking z=P_ell(1)=F^ell(0) therefore gives ||z||_d<=M and ||F(z)-z||_d<=2M 2^(-(2n+20)). This constructs a finite noncommutative polynomial witness; no efficiency or numerical stability assertion. Alternatively the summable differences yield an exact fixed point.

For b_i=n p_i use Tao's matrix template, with J the lower identity shift, J_u the lower u shift, V diagonal v, U the upper shift U_(i,i+1)=i1, C_b the last column b. Set X0=J+delta C_b, D0=delta^(-1)(J_u+V)+U+C_(bu). Expansion gives [D0,X0]=I+C_res with

    res_i=[v,b_i]+[u,b_(i-1)]+delta i b_(i+1)+delta b_i[u,b_n]-n1_(i=n),

b_0=b_(n+1)=0. To see it, [J_u+V,J]=0, [U,J]=I-nE_nn, the penultimate-column terms in [J_u,C_b] and [C_(bu),J] cancel, leaving [u,b_(i-1)] in the last column, while [V,C_b],[U,C_b],[C_(bu),C_b] yield the other terms. With b_n u=0 and the lift identity, res_i=n(z_i-F_i(z)) for i>=2, so ||res_i||<=2Mn 2^(-(2n+20)). At i=1, ||b_1||,||b_2||<=Mn/d_2 and ||b_n||<=aMn, giving

    ||res_1|| <= [2Mn+M/(Kn)+aM^2/K]/d_2 <=21n/d_2.

Use S=diag(q^(i-n)1), Dq=q S D0 S^(-1), Xq=q^(-1) S X0 S^(-1). Each last column is bounded by its geometric sum; J_u*V=0 gives ||q J_u+V||<=sqrt(q^2+1) from the C*-identity. As d_i>=1,

    ||Xq||<=1+M/(Kn(q-1)),
    ||Dq||<=K q sqrt(q^2+1)n^2+[1+Mq^2/(q-1)]n,
    ||[Dq,Xq]-I||<=21n q^(-(n-1))/d_2 + 2Mn q/(q-1) 2^(-(2n+20)).

These are uniform bounds in the entire algebra and follow from actual operator norm inequalities.

## 4. Exact asymptotic transfer

The profile t(x)=2A(x)-1 is increasing and |t(x)|<rho=1/2 throughout [0,1]. For J=10, evaluate the polynomial integral

    G_J=sum_(j=0)^(J-1) int_0^1 t(x)^(2j+1) dx/(2j+1).

Because t may be negative, using the positive-term lower-bound rule alone here would be invalid. Instead the absolute uniform remainder is <=rho^(2J+1)/((2J+1)(1-rho^2)). The checker verifies 24/10000 < G < 25/10000 by subtracting and adding this rational remainder. It also verifies by the first 15 positive terms for ln q=2 atanh((q-1)/(q+1)) that beta=ln q+G>2117/2000. Moreover G<(4-q)/4<=ln(4/q), so beta<ln4. With the suffix bound in section 1 the first residual term is at most 21 e^2 q n exp(-beta n), and the second is O(n exp(-beta n)). For L=ln(1/eps), choose n=ceil((L+2ln(L+1))/beta); both n,n+1 suffice eventually and n/L->1/beta. Thus

    limsup m(eps)/L^2 <= K q sqrt(q^2+1)/beta^2
       < (352/25)(23/8)(3044/1000)/(2117/2000)^2
       =492884480/4481689 <110.

The radical upper bound follows by exact rational squaring. All parameters are frozen; no optimized float is used as a proof.

Identify H^n unitarily with H by an orthonormal basis partition (including nonseparable H). For properly infinite A0, apply the explicit two-size unital isometric embedding M_n(q0 A0 q0) direct_sum M_(n+1)(A0) into A0 proved in Section 4 of the [pinned weighted residual companion](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md). Both summands have orthogonal isometries relative to their units; apply the construction separately. Balance each nonzero pair by reciprocal scalar rescaling, then embed: maximum residual and maximum norm product obey the displayed asymptotics. The corner embedding is unital; an arbitrary nonunital matrix embedding would not suffice.

## Reproduction, status and attribution

Run python3 cubic_check.py, standard library only. Exact polynomial coefficients, signed-series integral with rational remainder, terminal PSD and margins, 32 supplementary row samples, and one deliberately weakened parameter control. Numerical profile search suggested the candidate; the exact certificate above is what proves the bounds. No external datasets or third-party code redistributed. Inherited Tao matrix template: Terence Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131; Krishna–Johnson, https://arxiv.org/abs/2104.02035; Bilich exponent four and Jacob exponent three as in the [catalogue](https://teorth.github.io/optimizationproblems/constants/85a.html). The same-scope catalogue was checked December 13: lower 1, established upper 4, Jacob 3*, Sparks 2*; targeted Feng PR search found no matching entry (not exhaustive). The prior exponent-two C030 construction remains a distinct uniform bound and its formal replay is still outstanding. This companion does not change the catalogue exponent or constitute a second catalogue record. No full native validation, independent admission, external verification, Lean certification or Governor release is claimed.
