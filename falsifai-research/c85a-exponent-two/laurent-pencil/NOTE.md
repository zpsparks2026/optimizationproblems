# Exact Laurent companion transfer for polynomial pencils, and a forced inverse-power cost

Zach Sparks (falsIF.ai), GPT-6.2 analytical derivation, December 15, 2026. Scoped research note under amendment C, not a new universal commutator bound, catalogue submission, independently verified theorem, native execution or kernel certificate. Inherits Tao's companion template (arXiv:1805.11131), André Röhrig's formal matching (PR803), and the preceding [fixed-block series note](https://github.com/zpsparks2026/optimizationproblems/tree/91ae66fa9ad1ad3551462ceaec6d293bd9e1041f/falsifai-research/c85a-exponent-two/fixed-block-series). Standard module division and companion identities are not claimed novel. No third-party source redistributed.

## 1. Exact full-polynomial transfer (conditional on invertible leading coefficient)

Let E be any complex Hilbert space, n>=4, B_i,A_k bounded operators on E, 1<=i<=n and 0<=k<=d<=n-1. Assume B_1 boundedly invertible. Write e_i for the coordinate injections, X=J+C_B for the companion (J e_i=e_(i+1) for i<n; X e_n=sum e_i B_i), U e_j=(j-1)e_(j-1) with U e_1=0, and hat(A) for the constant block diagonal. X is boundedly invertible: to solve Xx=y use x_n=B_1^(-1)y_1, x_(i-1)=y_i-B_i x_n for i>=2. Define

    P(z)=sum_(k=0)^d A_k z^k,
    F(z)=I-sum_(i=1)^n B_i z^(n+1-i),
    D=U+n sum_(k=0)^d X^(1-k) hat(A_k).

All nonlast columns of [D,X]-I are exactly zero. Indeed, for j<n the terms X^(1-k) hat(A_k) e_(j+1) and X X^(1-k) hat(A_k)e_j agree, and [U,J] e_j=e_j. More generally exact nonlast equations force D e_(j+1)=X D e_j+e_j. Invertibility makes the specified last column D e_n=(n-1)e_(n-1)+n X e_n A_0+n sum_(k=1)^d e_(n+1-k) A_k determine D uniquely. Thus negative powers cannot be avoided merely by rearranging this same prescribed last column with exact nonlast equations.

Encode a block column T by p(z)=sum_i T_i z^(n-i). Work in the vector-space quotient of operator polynomials by the right multiples F(z)Q(z), with z central. This is a right module, not generally an algebra; we do NOT commute F with operator coefficients. The invertible leading coefficient -B_1 gives unique representatives of degree <n by right polynomial division (at highest degree multiply the offending coefficient on the left by (-B_1)^(-1)). Multiplication by z is well-defined on this module and is invertible because F_0=I: on representatives multiplication by z^(-1) is precisely (p-F p(0))/z, which encodes X. Let rem denote this unique representative, including Laurent multiplication via the module inverse.

Set B(z)=(I-F)/z. The commutator last column of X^(1-k) hat(A_k) encodes z^(k-1)[A_k,B(z)] in the quotient, since its column is X^(1-k) sum_i e_i[A_k,B_i]. Also U C_B encodes z((n-1)B-zB')=n(I-F)+zF'. The remaining last-column identity contributes -nI. Thus for any operator polynomial W,

    r(z)= -n rem z^(-2) ((P+z^2 I)F-(z^3/n)F'-F W).

This is the exact all-column extension to the full polynomial pencil. The order F W is essential. For linear P the ordinary companion formula follows, since X hat(A_0) incorporates the last column B_i A_0. Unlike that special case, a formal congruence mod z^(n+1) does NOT control this remainder: high terms can wrap into low degrees under right division by F. If q>1 and S_ii=q^(i-n), put F_q(t)=F(t/q), Y=q^(-1)SXS^(-1). The actual transformed residual column is

    -n q^2 rem_(F_q) t^(-2) E(t/q),

where E is the polynomial in parentheses. Its operator norm is bounded by the sum of the norms of the n resulting block coefficients (or their square-sum). This is an exact residual condition, not a claim that it is small.

## 2. Forced cost of fixed-band truncations

For 2<=d<=n-1, inspect block (n,d-1) of D. The k=d summand contributes n B_1^(-1) A_d because X^(-1)e_1 has last component B_1^(-1). Every k<d maps e_(d-1) to e_(d-k), which is not the last coordinate; U also contributes zero. Consequently

    ||SDS^(-1)|| >= n q^(n-d+1) ||A_d|| / ||B_1||.

If the formal coefficient norm is bounded by M at radius r, then ||B_1||<=M r^(-n), and ||SXS^(-1)||>=q by any nonlast coordinate. Hence

    ||SDS^(-1)|| ||SXS^(-1)|| >= (n/M) q^(2-d)(qr)^n ||A_d||.

For fixed d, fixed q,r with qr>1 and ||A_d|| bounded below, this grows exponentially with n, even with exact formal matching. This result also holds for any D with the prescribed last column in Section 1 and exact nonlast columns, by uniqueness. It does not exclude other companion boundary choices or approximate nonlast equations.

For the preceding three-vertex construction the cubic source is nonzero in each color, not just their difference. Let V,W be suprema of |t_(c,4)| in the two colors, tau=1/n. The exact degree-four discrepancy has moduli (3-tau)/sqrt(3) and (3+tau)/sqrt(3). From the matching equation t_y+t_parent/2=-sigma_y e_y we get (3-tau)/sqrt(3)<=V+W/2 and W<=(3+tau)/sqrt(3)+V/2. Therefore V>=(6/5)(1-tau)/sqrt(3), and analogously W>=(6/5)(1+tau)/sqrt(3). The actual cubic return edge has norm at least sqrt(3)V/2>=(3/5)(1-tau)>=9/20 on color zero. Thus retaining the cubic correction alone in the forced Laurent transfer with M=3 and q=2/r gives product >=(3n/(20q)) 2^n. A cubic-only fix cannot establish a logarithmic bound even if its leading coefficient is made invertible within the same formal norm budget. If it is not invertible, this Laurent construction is not defined. This obstruction does not cover degree growing with n.

## 3. Full-degree inverse-tail criterion

For Y=J+C_f, f_i=q^(-(n+1-i))B_i, put C_l=q^(-l) A_(l+1) for 1<=l<d and N=sum_(l=1)^(d-1) Y^(-l) hat(C_l). The normalized D is

    SDS^(-1)=q^(-1) U+n q Y hat(A_0)+n hat(A_1)+n N.

Write h_j=(N)_(n,j). For j<n, N e_(j+1)=Y N e_j, and N e_d=sum_(l=1)^(d-1)e_(d-l) C_l. In particular h_j=0 for j>=d. Iterating the first-row/shift recurrence gives the exact triangular identities

    C_l = sum_(i=1)^(d-l) f_i h_(l+i-1), 1<=l<d.

They determine h backwards from l=d-1 because f_1 is invertible. In particular h_(d-1)=f_1^(-1) C_(d-1). This is an ordered operator convolution, not scalar division. More generally the entire N is reconstructed from its last row:

    N_(i,j) = sum_(k=1)^i f_k h_(j-i+k-1)                      (j>i),
    N_(i,j) = h_(j+n-i) - sum_(k=i+1)^n f_k h_(j+k-i-1)        (j<=i).

For the first identity iterate backward to the first row, N_(1,j-i+1)=f_1 h_(j-i). For the second iterate forward to row n, column j+n-i. Thus the absolute row sums and absolute column sums of block norms are each at most (1+2 sum ||f_i||) sum ||h_j||: for each fixed i or j, the unmultiplied term sums over distinct h indices and for each fixed k the h indices are distinct within either triangular region. The operator Schur bound therefore gives

    ||N|| <= (1+2 sum ||f_i||) sum ||h_j||.

Conversely every ||h_j||<=||N||. Uniform summability of the solution to the triangular system is a sufficient inverse-tail condition for ||D||=O(n) at fixed q, if A_0,A_1 and the sum of ||f_i|| remain bounded. Together with the exact reduced residual in Section 1 it would suffice for the logarithmic endpoint. Neither the earlier formal matching nor the finite checker proves either condition for the actual degree-growing pencil. The next concrete task is to bound this ordered triangular system for the explicit three-vertex source, or redesign the leading coefficient and prove its norm and reduction estimates without sacrificing formal matching.

## 4. Reproduction and status

Run node check.js. Deterministic exact arithmetic mod 1009 on noncommuting 2x2 coefficients checks 420 full companions of sizes n=4..10 and degrees 2..n-1, 2,856 nonlast columns, 13,104 last-column scalar entries, 1,428 triangular identities, 26,964 reconstruction blocks, 420 forced highest-coefficient blocks and 420 terminal recurrences. Wrong multiplication order, derivative omission and highest-coefficient omission are each rejected in 420 cases; 497 exact integer inequalities support the cubic bound. Finite fields do not establish operator norm inequalities; the analytic derivations above do. The checker was executed in the model tool environment and is not native falsIF.ai execution or independent review.

The C030 public analytical proof (commit 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9) was reread: weighted TL=I-E, special point-source invariant ball, 1040/4096 Lipschitz constant, and all-row residual/norm transfer remain internally consistent. Its 2* catalogue entry PR681 merged December 11. PR803 claiming exponent one was open December 15; the O(log(1/eps)) endpoint remains open and targeted Feng PR search returned zero (not exhaustive). The preceding split-tail O(s(log s)^2/log log s) remains the strongest previously posted provisional quantitative candidate; this note makes no new upper bound. Native C048 and strict C039 remain pending independent exact admission and execution. No new catalogue or NSF record, Governor release, external verification, spending or schedule change.
