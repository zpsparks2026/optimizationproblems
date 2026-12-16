# Near-logarithmic commutators in every even-arity Cuntz algebra

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, December 16, 2026. **Provisional scope extension, conditional on the inherited analytical estimates.** No independent external review, native execution of this claim, kernel certification, Governor release, new catalogue entry or priority claim. This is independent of the active exact-logarithmic companion-symbol search. Credit Terence Tao for the block template, André Röhrig for cycle matching ([PR803](https://github.com/teorth/optimizationproblems/pull/803)), and Joachim Cuntz for the isometry algebras. No third-party source is redistributed.

## Claim

Fix an even integer m>=2. Suppose A is a nonzero unital complex C*-algebra containing a complete family of m isometries, i.e. S_i* S_j = delta_ij 1 and sum_i S_i S_i*=1. Then, with s=log_2(1/eps),

    m_A(eps) = O_m(s (log s)^2 / log log s)

as s tends to infinity, conditional on the source-pinned [path-balanced](https://github.com/zpsparks2026/optimizationproblems/blob/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced/NOTE.md) and [diagonal-tail](https://github.com/zpsparks2026/optimizationproblems/blob/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced/TAIL.md) proofs. Here m_A is the infimum of ||D||||X|| over D,X in A satisfying ||[D,X]-1_A||<=eps. This includes O_4, O_6, etc., not just algebras containing a unital O_2. It gives exponent one as an infimum, not the endpoint O(s). The previous [properly infinite companion](https://github.com/zpsparks2026/optimizationproblems/blob/76b10c873f622e8c3b0e3a265c064a23bc4b5437/falsifai-research/c85a-exponent-two/PROPERLY_INFINITE.md) gives a provisional exponent-two bound in all these algebras, while the [binary cylinder transfer](https://github.com/zpsparks2026/optimizationproblems/blob/a8ac502651011cb9b9a28bc83904f55d0bf5a6ce/falsifai-research/c85a-exponent-two/cuntz-cylinder-transfer/NOTE.md) only treats a complete pair. The earlier Krishna–Johnson paper (https://arxiv.org/abs/2104.02035, Theorem 2.12) treats the complete-pair case with exponent five. The public Hilbert-space catalogue still lists 2* and has earlier pending exponent-one PR803; a new Hilbert-space record is not asserted.

## 1. Vary the circle modulus, without changing the analytic radius

The pinned two-arm geometry and estimates extend to odd integers N in the interval

    8K+1 <= N <= 9K,     K>=1.

Keep d=2K child positions, all the original signed offsets, the vertex set {0,1} x Z/NZ x N_0, and the identical parent-child digit map. The division algorithm and translation in Z/NZ still give the two complete partitions. The labels exp(2 pi i g/N) are unitary. The offsets are distinct, the diameter is <=2K+2<N/2, and each difference has cyclic distance <=4K. The proof of center minimality of all prefix chord products in the [interlaced note](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), Section 1, uses only this diameter restriction and monotonicity/log-concavity of the same chord function 2 sin(pi h/N). Thus half leakage and the parent-map inverse bound 2 are unchanged. No asymptotic approximation of a chord is made.

For ell=ceil(log_2 N) the [harmonic estimate](https://github.com/zpsparks2026/optimizationproblems/blob/81f6c104aa3f4e9736df121278b7743a1014671b/falsifai-research/c85a-exponent-two/harmonic-transfer/NOTE.md), Section 1, remains

    sum_(x!=y) |a_y-a_x|^(-1) <= (N/2) H_(4K) <= 5K ell,
    max_(x!=y) |a_y-a_x|^(-1) <= N/4 <= 3K.

Indeed at most two labels occur at each cyclic distance; 2sin(pi h/N)>=4h/N for h<=N/2; H_(4K)<=1+ceil(log_2(4K))<=ell, and N<=9K. The finite Fourier commutator inverse also has norm <N/4<=3K for odd N, by its unchanged coefficient-difference identity. In the [global residue](https://github.com/zpsparks2026/optimizationproblems/blob/c38c75bf19eaac60781378eb1dfe7b5bff8201e4/falsifai-research/c85a-exponent-two/global-residue/NOTE.md) derivation the minimum gap remains >=1/(3K), and the determinant cycle and parent-residue identities are independent of the precise N.

The [rooted-walk contraction](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md) uses only this bound H0=5K ell, the half leakage, and the two-arm first-return walk grouping. Its radius r=1/(100 sqrt(K ell)), q=4r^2, and H0 q=1/500 therefore remain valid, including the actual differential factor tau=1/n and cutoff n>=K+1. The complete radius-2q diagonal coefficient ball, inner Lipschitz <1/100, outer radius-q source ball and outer Lipschitz <=1/4 are unchanged. The higher-degree continuation has tau*n=1 as before. The path-balanced open-walk proof uses the minimum gap 4/N, the first center gap <=4 pi/N, sign alternation, and N/2<=5K. All remain true. Thus the same weighted forward/return estimates, path constant T=18 sqrt(K)/r, Schur test and open-walk radius R=r/(1000 sqrt(K)) hold, with L=1/R=100000 K sqrt(ell). The coefficient estimates and norm transfer retain every stated constant, on replacing N and ell as above. This does not require a uniform bound on the separate block-similarity distortion as K grows; the actual per-K similarity is bounded, invertible, and the balanced edge and coefficient estimates are the ones transferred.

Let t=ceil(log_2 n)>=16 and a=floor(log_2 t). The diagonal-tail proof works whenever

    K>=ceil(4t/a),     K+1<=n.

The lower inequality gives K>=sqrt(t), K log_2(K)/2>=t, and n K^(-K/2)<=1. Thus the full diagonal exponential at rho=R/8 has norm exponent <1, the two gauges have the same Neumann inverse bound, and the pinned last-column identity yields D,X in M_n(B) with

    ||D||||X|| <= B0=7680 n L^2,
    ||[D,X]-1|| <= B0 2^(-n).

Here B=M_(2N)(O_(2K)) concretely, by the binary-cylinder note's Sections 1–2; those sections use the d=2K digit shifts and finite label translation, not the fixed relation N=8K+1. The label, partition matrix units, source and diagonal coefficients, parent and child pullbacks, positive-radius norm-closed cylinder algebra, all fixed-point maps, and actual finite matrix coefficients still lie in B. In particular D,X are in the full unital algebra M_(2Nn)(O_(2K)); this is not a nonunital compression of a Hilbert-space proof. The above reasoning verifies precisely the parameter changes required by this scope extension, and inherits the pinned conventional analytical proof rather than independently certifying all its operator identities.

## 2. Congruence choices

Let p=m-1, an odd positive integer, and v=(p+1)/2. For sufficiently large s, take n the smallest integer >=ceil(2s) with n=v mod p. Put t=ceil(log_2 n), a=floor(log_2 t). Choose K the smallest integer >=ceil(4t/a) with K=v mod p. Let

    N = 8K+1+2c,   c in {0,...,p-1},   c=-2 mod p.

When p=1 these congruences are vacuous, with c=0. The choices imply

    2K=1 mod p,   N=1 mod p,   2Nn=1 mod p.

The second equality uses 8K=4 mod p. The adjustment of n and K is at most p-1, and N is odd. For fixed m and s tending to infinity, K grows without bound, so 8K+1+2c<=9K eventually. Also K=Theta_m(t/log t), K+1<=n eventually, and ell=Theta_m(log t). Thus all conditions of Section 1 hold for sufficiently large s. The bound B0=O_m(n t^2/log t) is eventually <=2^(n/2), so B0 2^(-n)<=2^(-n/2)<=eps. Since n=2s+O_m(1), this is the claimed asymptotic estimate. There is no claim for n too small to fit the adjusted N interval.

The modulus adjustment matters: for m=6, p=5, the required 2K=1 mod 5 makes the old fixed N=8K+1 divisible by 5, which prevents 2Nn=1 mod 5. The present variable modulus fixes that conflict without changing the analytic constants.

## 3. Exact unital m-ary transfer

For any integer l>=1 with l=1 mod p, an m-ary full prefix tree with l leaves is obtained by starting with the empty word and expanding a leaf into m children exactly (l-1)/p times. Interpreting a word w as the product S_w gives isometries; distinct leaf words have zero cross inner product by cancellation at the first differing letter. The sum of their range projections is 1 by induction, since expanding w replaces S_w S_w* by sum_i S_w S_i S_i* S_w*=S_w S_w*. This is an exact finite algebraic identity, not an approximate projection partition.

Apply the construction with l=d=2K to get a complete Cuntz family in A. Cuntz universality and simplicity give a unital faithful *-homomorphism O_d->A. Apply it entrywise to M_(2Nn)(O_d). Apply the same leaf construction with l=2Nn to get a complete family W_1,...,W_l in A. The map

    M_l(A) -> A,   (a_ij) -> sum_(i,j) W_i a_ij W_j*

is a unital injective *-homomorphism, since W_i*W_j=delta_ij 1, sum_i W_i W_i*=1, and compression by W_i*,W_j recovers a_ij. Hence it is isometric and preserves both the unit and commutator. Composing these maps transfers the actual D,X with exactly the same residual and product, and the construction stays in C*(S_1,...,S_m). Standard Cuntz embeddings are not claimed novel (see also Hajac–Liu, https://arxiv.org/abs/2412.17167). No K-theory classification theorem is needed for the positive transfer.

## 4. Limits and controls

For odd m, p is even and 2K=1 mod p is impossible. More generally the same even-size matrix source cannot embed unitally into O_m with m odd: a complete unital matrix family of size l=2Nn would imply l[p0]=[1] in K0(O_m)=Z/(m-1) with [1]=1, impossible modulo 2. This uses the standard K-theory of Cuntz algebras (Cuntz, K-theory for certain C*-algebras, Ann. of Math. 113 (1981), 181–197). It is an obstruction to this transfer only, not an obstruction to near-logarithmic approximate commutators in O_m or to a different source. O_infinity and general properly infinite units lacking an even complete family remain outside the near-logarithmic claim.

Run node check.js. Exact integer controls check simultaneous modular choices, retained diameter/harmonic premises, dyadic tail inequalities and finite prefix identities; parameter sets with N>9K are explicitly counted and skipped for the tail test, as required by the theorem's sufficiently-large-s hypothesis. The missing-leaf, odd-arity parity, and fixed-N/m=6 controls reject the respective invalid constructions. These regressions do not replay complex nonlinear coefficients or supply independent native/kernel certification. No new catalogue exponent or NSF record is asserted; the exact O(s) endpoint and broader scope remain open.
