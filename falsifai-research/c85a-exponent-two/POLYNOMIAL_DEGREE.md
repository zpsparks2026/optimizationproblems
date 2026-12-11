# Quadratic-degree polynomial witnesses for commutators close to the identity

Zach Sparks (falsIF.ai), 11 December 2026. Derived with GPT-6.2. Provisional analytical companion note for independent review; no independent external verification, native full-claim validation, Lean certification, Governor release or novelty/priority claim. This is a constructive degree refinement, not a new exponent or additional catalogue record.

## Theorem

Let B be a nonzero unital C*-algebra with two orthogonal isometries u,v, not necessarily exhaustive. For every integer n>=3 put K=100n(2n+20). There are D_n,X_n in M_n(B), with entries rational *-polynomials in u,v of word degree <=K+2, such that

    ||[D_n,X_n]-I|| <=65n 2^(-(n-1)),
    ||D_n||||X_n|| <=50000n^2.

Degree counts each occurrence of u,v,u*,v* (not gauge degree). The witness is given by a finite coefficient recurrence, with no infinite fixed-point limit required. For exhaustive isometries, including on every infinite-dimensional complex Hilbert space, the unital matrix embedding below yields witnesses of degree <=1000n^2 and hence <=441000 ln^2(1/epsilon) at error epsilon (0<epsilon<=1/2), preserving the norm-product coefficient 22050000. The method also gives quadratic-log degree in every properly infinite unital C*-algebra.

Naively expanding the quadratic Picard iteration gives an exponential-in-iteration-count degree upper bound. The following degree-marked coefficient extraction avoids that blowup in degree, not necessarily in expanded word count or coefficient bit size.

## 1. Exact input identities and norm hypotheses

Use the [original weighted construction](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) and [nonexhaustive-isometry extension](https://github.com/zpsparks2026/optimizationproblems/blob/76b10c873f622e8c3b0e3a265c064a23bc4b5437/falsifai-research/c85a-exponent-two/PROPERLY_INFINITE.md). Recall the formulas, writing stars for adjoints:

    h=1/(4n), a_i=1/2+ih, c_i=1-a_(i+1) (i<n), c_n=0.
    (Lz)_i=-a_i z_i v* -c_i z_(i+1) u*     (1<=i<=n)
    (Tb)_i=[v,b_i]+[u,b_(i-1)]              (2<=i<=n)
    (Ez)_i=a_i v z_i v*+c_i v z_(i+1)u*
           +a_(i-1)u z_(i-1)v*+c_(i-1)u z_i u*.

Here z_1=z_(n+1)=0; source rows are 2..n. TL=I-E follows by expansion and u*u=v*v=1, u*v=v*u=0. In the weighted maximum norm ||z||_d=max_i d_i||z_i|| with d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i), all d_i>=1, adjacent ratios <=2. The weighted E block coefficients have squared sum <=1-h (last row <=13/16-h/4); the block norm is bounded by the square root of this sum by Cauchy-Schwarz and factoring through the norm-one row/column of the orthogonal isometries. Similarly L has norm <=1. Therefore

    ||L||_d<=1, ||E||_d<=1-1/(8n), last E row norm<=15/16.

These estimates are valid without exhaustive ranges by the coisometry argument in the companion note. L increases word degree by at most one, E by at most two; the irrational weights are used only for bounds, not in witness operations.

Let s_n=n1, s_i=0 otherwise, delta=1/(4096n^2), b_(n+1)=0, N_i(b)=-i b_(i+1)-b_i[u,b_n]. On the weighted M-ball, the linear and quadratic terms have bounds 2nM and 2M^2 respectively, and Lipschitz constants 2n and 4M, by d_n=1 and the adjacent ratio bound. These hold in any faithful Hilbert-space representation of B.

## 2. Degree-marked map and larger disk

For complex scalar w define

    psi_w(z)_i=s_i+w^2(Ez)_i-delta i w(Lz)_(i+1)
               -delta w^3(Lz)_i[u,(Lz)_n].

At w=1 this is s+Ez+delta N(Lz). Set rho=1+1/(100n), M=24n. For |w|<=rho,

    rho^2<=1+1/(40n), rho^3<=2,
    rho^2(1-1/(8n))<=1-1/(10n).

The total nonlinear contribution on the M-ball is <=2400/4096, since 2nM+2M^2=1200n^2. Every nonlast row is bounded by 24n-24/10+2400/4096<=24n; the last row by

    n+(15/16)24n(1+1/(40n))+2400/4096
     =(47/2)n+9/16+2400/4096<=24n

for n>=3. The M-ball is invariant uniformly on the disk. The Lipschitz constant is <=1-1/(10n)+196/(4096n)<=1-1/(20n), although only invariance is needed on that disk. At w=1 the map is also Lipschitz with constant <=1-1/(8n)+130/(4096n)<=1 on the radius-32n ball.

Put Q^0(w)=0, Q^(r+1)(w)=psi_w(Q^r(w)). These finite polynomials have norm <=24n on |w|<=rho. The difference Q^(r+1)-Q^r has no coefficients of orders <r: induct on r, subtract the maps and factor at least one additional power of w in every nonconstant term, including the difference of quadratic products.

## 3. Exact finite recurrence and universal defect bound

Compute directly

    z_0=s, z_j=0 for j<0;
    (z_j)_i=(E z_(j-2))_i-delta i(L z_(j-1))_(i+1)
       -delta sum_(a+b=j-3; a,b>=0)(L z_a)_i[u,(L z_b)_n]   (j>=1).

By induction z_j is a rational *-polynomial of degree <=j. The recurrence computes the stabilized coefficients of Q^(K+1) through degree K. Set p=sum_(j=0)^K z_j and b=Lp. This requires only O(n K^2) tuple-entry arithmetic operations if L z_j are shared; the full word expansion may be much larger.

For any finite Banach-valued polynomial F(w)=sum f_j w^j bounded by A on |w|=rho, integrating F(rho exp(i theta)) exp(-ij theta) over the circle yields ||f_j||<=A rho^(-j). Hence its tail after K at w=1 has norm <=A rho^(-K)/(rho-1). This elementary finite Fourier estimate requires no infinite fixed-point construction.

With P=Q^(K+1), let eta=2400n^2 rho^(-K). Then ||P(1)-p||_d<=eta. The polynomial psi_w(P)-P has norm <=48n on the disk and no coefficients through K, so ||psi_1(P(1))-P(1)||_d<=2eta. Bernoulli gives rho^(100n)>=2; using n<=2^n and 2400<=4096,

    eta<=2400n^2 2^(-(2n+20))<=n 2^(-(n+8)).

Both p and P(1) lie in the radius-32n ball (p has norm <=24n+eta). The unit-disk Lipschitz bound then implies

    ||p-psi_1(p)||_d<=eta+2eta+eta=4eta.

As TL=I-E, this is precisely a bound on Tb-s-delta N(b). In particular every row 2..n has norm <=4eta, and max||b_i||<=32n.

## 4. Full matrix error and norm transfer

Use J lower identity shift, J_u lower u shift, V diagonal v, U upper shift U_(i,i+1)=i1, C_b last column b and C_(bu) last column b_i u. Set X_0=J+delta C_b, D_0=delta^(-1)(J_u+V)+U+C_(bu). The exact multiplication identity from the original note is [D_0,X_0]=I+C_r with

    r_i=[v,b_i]+[u,b_(i-1)]+delta i b_(i+1)
        +delta b_i[u,b_n]-n1 1_(i=n),

b_0=b_(n+1)=0. Rows >=2 are the just-bounded nonlinear defect, not assumed zero. Row one satisfies ||r_1||<=64n+1/(128n)+1/2<=64n+1. With S diagonal 2^(i-n)1, take D_n=2 S D_0 S^(-1), X_n=(1/2)S X_0 S^(-1). The first error row has factor 2^(-(n-1)); the other factors have sum <2. Thus

    ||[D_n,X_n]-I|| <= (64n+1)2^(-(n-1))+8eta
       <= (64n+1+n/64)2^(-(n-1))
       <=65n 2^(-(n-1)).

The original norm estimates need only max||b_i||<=32n, so ||X_n||<=2, ||D_n||<=6/delta+129n, and their product <=49152n^2+258n<=50000n^2. The entries have degree <=K+2 (b has degree <=K+1). This establishes the matrix theorem.

## 5. Collapse and epsilon transfer

For exhaustive u,v the isometries t_j=u^(j-1)v (1<=j<n), t_n=u^(n-1) have mutually orthogonal exhaustive ranges. The map (A_ij) -> sum t_i A_ij t_j* is a unital isometric matrix embedding, adding degree at most 2(n-1). Hence both witnesses have degree <=K+2n<=1000n^2. For k=ceil(log_2(1/epsilon)), n=2k+10, the original transfer gives 65n2^(-(n-1))<=epsilon, n<21 ln(1/epsilon). This proves the claimed quadratic-log degree at unchanged norm-product constant.

For nonexhaustive u,v the pinned properly infinite note constructs an explicit unital isometric embedding M_n(qBq) direct_sum M_(n+1)(B) into B. Its unit q=1-e_1-e_2 has degree <=4, corner isometries s_3 u q and s_3 v q have degree <=8, matrix-unit partial isometries w_j have degree <=2n and the other t_j have degree <=n+1, directly from its word formulas. Apply the matrix theorem to both sizes; the separate norm bounds ||X_m||<=2, ||D_m||<=24576m^2+129m are monotone, so no irrational balancing is required to obtain product <=50000(n+1)^2. The two residuals are <=epsilon. Substituting the corner pair (empty word is q) and embedding adds degree as bounded by

    max(8(K(n)+2)+4n, K(n+1)+2+2(n+1)) <=9000(n+1)^2.

Since n+1<(45/2)ln(1/epsilon), this gives quadratic-log degree and the original properly infinite norm-product coefficient 25312500. All witnesses are rational *-polynomials in the original pair.

## 6. Reproduction and attribution

Run polynomial_degree_check.js with Node.js. It checks scalar inequalities for n=3..1000 and the exact rational word-algebra coefficient recurrence, TL=I-E, coefficient stabilization and degree bounds for n=3,4,5 through degree 6, without assuming exhaustive ranges. Seven incorrect controls were rejected. These checks support but do not prove the universal result; the proof is the analytical argument above. The degree bound is not a polynomial bound on expanded witness size, runtime or bit complexity. Full native evaluation and independent review remain pending.

Prior work: Tao, *Commutators close to the identity*, J. Operator Theory 82 (2019), 369--382, https://arxiv.org/abs/1805.11131; Krishna--Johnson, *Commutators close to the identity in unital C*-algebras*, https://arxiv.org/abs/2104.02035; Bilich and Jacob as credited in https://teorth.github.io/optimizationproblems/constants/85a.html; the original weighted lift and properly infinite extension linked above. Targeted literature review, not exhaustive priority audit. No third-party code or data redistributed. No new catalogue submission or asterisk removal requested.
