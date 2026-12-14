# Interlaced two-arm circular labels and a Fourier operator-norm inverse

Zach Sparks (falsIF.ai), GPT-6.2 mathematical assistance, 14 December 2026. Provisional analytical quantitative refinement, not a new exponent record, external review, native/Lean certification or Governor release. Credits: André Röhrig's cycle matching and Tao's block template; prior [two-arm proof](https://github.com/zpsparks2026/optimizationproblems/blob/fe16d2a4a727b3292d453e6cc7d2254fdcd3870e/falsifai-research/c85a-exponent-two/circular-two-arm/NOTE.md), [Röhrig source](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md), [PR803](https://github.com/teorth/optimizationproblems/pull/803). No third-party code redistributed. The standard Fourier decomposition of a circulant Schur multiplier is used without a novelty claim.

**Candidate bound:** for every infinite-dimensional complex Hilbert space H and s=log_2(1/eps)>=32768,

    m_H(eps) <= 3s * 2^(27 sqrt(log_2(3s) log_2(log_2(3s)))).

This improves the previous explicit constant 42 in the subpower overhead, not C85 itself. The proof improves the uniform coefficient parameter from (2048 K^4)^(K+1) to (216 K^(3/2))^(K+1). The exact O(s) endpoint remains open.

## 1. Linear-sized circle and exact center minimality
Fix K>=1. Take N=8K+1, omega=exp(2 pi i/N). At depth r=1,...,K put k=ceil(r/2), sign + for odd r, - for even r. The two arm offsets are sign*2k and sign*(2k-1), respectively. These and zero are distinct modulo N (parity, sign, and absolute value <=K+1); their full diameter <=2K+2<N/2 for K>=1. Use the same vertex set {0,1} x Z/NZ x N_0 and parent-child map as Section 1 of the pinned two-arm proof, replacing its offset by these new values. Position p=(arm-1)K+r-1 maps (b,g,h) to (1-b,g+offset,2K*h+p). The division algorithm and subtraction of offset give a bijection for each color, hence both partitions cover the same vertex set. The labels omega^g have modulus one. The forward edges and return variables remain exactly as in that proof.

For a prefix of j children, let a=floor(j/2), b=ceil(j/2). Write f(r)=2 sin(pi*r/N) for positive distances r<=N/2. This is increasing and f(2r)^2>=f(2r-1) f(2r+1) whenever all arguments are in that range, by sin(x-h)sin(x+h)=sin^2(x)-sin^2(h). The even arm has equally spaced nodes indexed -a,...,b including zero, spacing two; the product of chord distances at sorted index l is the product of f(2r) over r=1..l and 1..j-l. Its ratio at successive indices is f(2(l+1))/f(2(j-l)), so zero is a minimum.

For the odd arm the nonzero nodes are -(2r-1), 1<=r<=a, and +(2r-1), 1<=r<=b. Put F_q=prod_{r=1}^q f(2r), F_0=1. The center product is D0=prod_{r=1}^a f(2r-1)*prod_{r=1}^b f(2r-1). The positive node k has product D_k=f(2k-1) F_(a+k-1) F_(b-k); the negative node k has product D_-k=f(2k-1) F_(b+k-1) F_(a-k). These formulas follow by listing distances to all other nodes. Each side increases away from its nearest node to zero, because f is increasing and the longer factorial product gains a factor no smaller than the factor lost by the shorter one (a>=b-1). When a>=1, D_-1/D_1=f(2b)/f(2a)>=1. For b=a+1, D_1/D0=prod_{r=1}^a f(2r)^2/[f(2r-1)f(2r+1)]>=1. For b=a>=1, this product runs through a-1 with remaining factor f(2a)/f(2a-1)>=1. For j=1 the two products coincide. Thus in either arm the center is a minimum for every prefix. All needed f arguments are <=2K+2<N/2. This is an exact proof, not an approximation of circular chords.

For a cycle prefix of length j+1 put P(y)=prod_{x!=y}(a_y-a_x). The inequality |P(center)/P(y)|<=1 supplies the half-leakage bound of the pinned proof. In particular adding s_c P(center)/2 to both returns at depth j changes the center coefficient by s_c and the coefficient at a child by h_y s_c, |h_y|<=1/2. The simultaneous complex fixed-point equation is s_y=h_y s_parent(y)-sigma_y e_y, where e is the prior discrepancy and sigma_y is +1 or -1 depending on partition color. The complete space ell^infinity has contraction constant 1/2 and solution norm <=2||e||. Earlier coefficients remain unchanged by the simple cycle argument in the pinned proof.

## 2. Direct operator-norm inverse of the diagonal commutator
In a block let A=diag(omega^g) with distinct residues g. For any matrix Y, solve (a_y-a_x)G_xy=Y_xy for x!=y with G_xx=0. The exact solution is

    G = sum_{l=0}^{N-1} alpha_l A^l Y A^(-l) A^(-1),
    alpha_l = (N-1-2l)/(2N).

Indeed the cyclic coefficient differences of alpha are (N-1)/N at l=0 and -1/N elsewhere, so multiplying the finite Fourier sum by (1-omega^k) gives 1 for k!=0. For k=0 the sum is zero. Each left/right multiplication is unitary, and for odd N the absolute coefficient sum is (N^2-1)/(4N)<N/4. Consequently the inverse has norm <=H0=N/4 on operator norm, even for a subset of circle residues; this avoids any dimension-dependent Frobenius conversion. Diagonal extraction is contractive in operator norm.

For the formal diagonalization (A+zB)G-(z^3/n)G'=G Lambda modulo z^(n+1), with diagonal Lambda and G_0=I, positive G_m having zero diagonal, the pinned recurrence is
    Lambda_m=diag(B G_(m-1)),
    G_m= inverse_offdiag(B G_(m-1) -(m-2)/n G_(m-2) -sum_{r=1}^{m-1}G_(m-r)Lambda_r).
Use zero negative indices. With b>=1 bounding ||B||, g_m bounding ||G_m|| and tau(m-2)<=1 for m>=2, one has
    g_m <= H0 [g_(m-2)+b sum_{i=0}^{m-1}g_i g_(m-1-i)].
Let C0=H0(b+1), T_m the Catalan sequence. Then g_m<=C0^m T_m by induction since H0/C0^2+H0 b/C0<=1 (H0(b+1)>=1), T_(m-2)<=T_m and the derivative term is absent for m=1. Thus both ||G_m|| and ||Lambda_m|| <= (4C0)^m, as b<=C0. This is a uniform direct operator norm bound.

## 3. Balancing and stage growth
Suppose previous depth-r return weights are <=A0^(r+1), A0>=1. Conjugating by the constant diagonal A0^depth leaves the label and diagonal series unchanged. Forward edges now have magnitude A0; returns have magnitude <=A0. The forward part has norm <=sqrt(2) A0 (the two center outputs are orthogonal and other forward images distinct), and the return part is one row of 2K entries, norm <=sqrt(2K) A0. Hence b=3 sqrt(K) A0 bounds their sum, since sqrt(2)(1+sqrt(K))<=3 sqrt(K) for K>=1. As N<=9K,
    4C0=N(b+1)<=36 K^(3/2) A0 = C A0.
All diagonal coefficients are <=(C A0)^m in operator norm. At stage j the discrepancy is <=3(C A0)^(j+1), so the contraction above gives |s_c|<=6(C A0)^(j+1). Each return is <=3*2^j*(C A0)^(j+1) <=(6 C A0)^(j+1), since label diameter <=2. Therefore start A0=1 and update A0 <- 6C A0 at each stage. All stage discrepancies are bounded; all infinite fixed points exist. After K stages permanently balance the completed operators, so ||u||,||v||,||w||<=L and all ||G_m||,||Lambda_m||<=L^m for m=1..n, with
    L=C(6C)^K <=(216 K^(3/2))^(K+1).
Uniform direct sums over the finite blocks are bounded on ell^2 of the common vertex set. The permanent similarities are separately applied within each partition, commute with the common u, and preserve their diagonal series; no distortion factor enters the eventual commutator norm.

## 4. Universal operator transfer and explicit optimization
Apply Sections 4 and 5 of the pinned two-arm proof with the improved L. For clarity, its transfer uses Delta=Lambda^v+z^2 I-Lambda^w vanishing through K+1, P=n sum_{j=K+2}^n Delta_j z^(j-2)/(j-2), R=exp P, F=G^v R (G^w)^(-1) in the truncated series ring. Then (u+zv+z^2 I)F-(z^3/n)F'=F(u+zw) exactly. With rho=(8L)^(-1)(nL^2)^(-1/K), the weighted series norm gives ||F||_rho<4. Its coefficients define the last column b_i=c_(n-i), where F=I-sum c_j z^(j+1). The block matrices and diagonal similarity in Section 4 of that proof yield actual bounded operators with norm product <=B(n,K)=7680 L^(3+4/K) n^(1+2/K) and residual <=B(n,K)2^(-n), for n>=K+1. This applies equally to the new complex labels: the transfer uses only the formal identity and the norms, not real labels or self-adjointness. Amplification to arbitrary infinite-dimensional complex H preserves both norms (E^n tensor H is unitarily isomorphic to H).

For t=log_2 n>=16, x=sqrt(t/log_2 t), K=floor x>=2, one has x/2<=K<=x, K+1<=3K/2 and log_2 K<=log_2(t)/2. Then
    log_2(B/n)
    <=13+(3+4/K)(K+1)(8+1.5 log_2 K)+2t/K
    <=13+(165/8+4) sqrt(t log_2 t)
    <=27 sqrt(t log_2 t).
Indeed log_2 t>=4 implies 8+0.75 log_2 t <=(11/4) log_2 t, and sqrt(t log_2 t)>=8. Also log_2 t<=t/4 and t+27 sqrt(t log_2 t)<=14.5 t<=2^(t-1) for t>=16 (monotonicity of 2^t/t). Hence the residual <=2^(-n/2). For s>=32768 take n=ceil(2s)<=3s and use monotonicity, proving the candidate bound. The improvement still gives only C85<=1, already claimed in earlier PR803, and does not yield m_H=O(s).

## 5. Reproduction, provenance and status
Run node check.js. The exact finite tests verify the integer index, Fourier coefficients and their cyclic differences, the l1 identity, a Fourier mutation, and the historical exponent-two row/norm controls. Supplemental floating point chord and rounding checks do not prove the inequalities; the universal analytic arguments above do. This is a source-pinned conventional analytical candidate requiring independent review; no new record submission is justified against the earlier exponent-one claim. The prior 2* listing remains historical. No new native admission, receipt or Governor release is asserted. Full proof certification and exact logarithmic endpoint remain open.
