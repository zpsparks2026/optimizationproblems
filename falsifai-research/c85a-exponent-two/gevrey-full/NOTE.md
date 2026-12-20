# Full formal Gevrey order and an n-uniform weighted completion of high-order cycle matching

Zach Sparks (falsIF.ai), GPT-6.2 mathematical derivation, 19 December 2026 Central / 20 December UTC. Scoped analytical result and same-agent exact controls, not an independent verification, new catalogue exponent, NSF record, native receipt or Governor release. Credits: Terence Tao's block transfer and André Röhrig's high-order differential cycle matching ([PR 803](https://github.com/teorth/optimizationproblems/pull/803), [pinned written proof](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md)). Our original sources for the two-arm geometry, matching and norm transfer are [Fourier interlacing](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), [rooted walks](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md), [path balancing](https://github.com/zpsparks2026/optimizationproblems/blob/9f9752e33125e57cc07d73d5d3be8d937e9935af/falsifai-research/c85a-exponent-two/path-balanced/NOTE.md), and [split tail](https://github.com/zpsparks2026/optimizationproblems/blob/d44199411860fe99d94660aeeb12ebe661a61039/falsifai-research/c85a-exponent-two/path-balanced/TAIL.md). No third-party code redistributed. No priority claim for the general Gevrey observation; an irregular-singular differential-equation context has a substantial literature. This note addresses the specific normed operator identity and the actual full-series completion of the pinned construction.

## 1. Universal lower Gevrey order, including the inverse

Let A be a nonzero normalized unital complex Banach algebra, u,v,w in A, and tau>0 fixed. In A[[z]], let F_0=I and suppose the exact full formal identity

    (u+zv+z²I)F - tau z³ F' = F(u+zw)

holds at every degree. Write H=F^(-1) in the formal ring. The derivation delta=tau z³ d/dz obeys the product rule, so delta H=-H(delta F)H, and

    (u+zw)H - delta H = H(u+zv+z²I).

Set a=||ad_u||, b=||v||+||w||, using operator norm on the bounded commutator map on A. For Y=F or H, the degree k+2 equation gives respectively

    |1-tau k| ||F_k|| <= a ||F_(k+2)|| + b ||F_(k+1)||,
    (1+tau k) ||H_k|| <= a ||H_(k+2)|| + b ||H_(k+1)||.

These inequalities use the actual ordered noncommutative coefficients; no scalar commutation of v,w and Y is assumed.

For a>0, suppose for one of these series that its upper Gevrey type

    L_Y = limsup_(k->infinity) ( ||Y_k|| / sqrt(k!) )^(1/k)

is strictly less than sqrt(tau/a). Choose lambda strictly between them and write x_k=||Y_k||/(lambda^k sqrt(k!)). Then x_k is bounded. In the preceding inequality the left coefficient divided by k tends to tau, while the sum of the two right coefficients divided by k tends to a lambda²: explicitly the coefficients are a lambda² sqrt((k+1)(k+2)) and b lambda sqrt(k+1). Thus for all sufficiently large k,

    x_k <= c max(x_(k+1),x_(k+2))

for a fixed c<1. Taking the supremum over the entire tail gives sup x <= c sup x, hence every sufficiently late coefficient vanishes. For H this is impossible: if its last nonzero coefficient is H_d, the degree d+2 identity is -(1+tau d)H_d=0, a contradiction including d=0. For F, being a polynomial with constant I would give a norm-analytic inverse near zero by the Neumann series. Its formal inverse is H, whose coefficients would then have L_H=0. This contradicts the already established impossibility for H. If a=0 the same tail argument works for every finite lambda, yielding L_F=L_H=infinity whenever such a formal solution exists (no existence asserted in that degenerate case).

Consequently, for a>0,

    L_F, L_H >= sqrt(tau/a) >= sqrt(tau/(2||u||)).

In particular neither full series can have a positive ordinary norm-convergence radius at any fixed positive tau. Neither has Gevrey order strictly below 1/2 (in the coefficient convention C^k(k!)^s). This does NOT invalidate truncations at n with tau=1/n: the proof uses arbitrarily late coefficients at fixed tau. It also does not rule out a uniformly bounded radius for coefficients up to n while n varies.

## 2. The exact weight that bridges the flat finite prefix and factorial tail

For integer n>=3 set tau=1/n and, for m>=0,

    Omega_0=1,
    Omega_m²=prod_(j=1)^m max(1,j/n).

Thus Omega_m=1 for m<=n; Omega_m is nondecreasing and supermultiplicative (compare factors of Omega_(i+j)/Omega_i to those of Omega_j). For m>=n,

    Omega_m² = m!/(n! n^(m-n)).

For a fixed positive radius r define ||Y||_(r,Omega)=sum_(m>=0) r^m||Y_m||/Omega_m. This is a complete unital Banach algebra of formal coefficient sequences of finite norm, including noncommuting operator coefficients: absolute convolution is bounded by the product of the two norms by supermultiplicativity. The coefficientwise normalized product is dominated by scalar convolution of the two nonnegative normalized coefficient sequences. Multiplication by z costs at most r, and the actual ordered derivation costs at most r², since

    (m/n) Omega_m/Omega_(m+2)
       = m/sqrt(max(n,m+1) max(n,m+2)) <= 1.

For diagonal integration of terms z^(m+2) with m>=1, the reciprocal weight factor is

    Omega_(m+2)/(tau m Omega_m)
       <= max(n/m, (m+2)/m) <= max(n/m,3).

The derivation is bounded in this weighted algebra; formal coefficient identities and its product rule therefore extend to the completed algebra, not just finite polynomial computations. These facts hold also for finite truncations with the same constants.

## 3. Extend the actual pinned path construction to all degrees

Use precisely the pinned interlaced circular label geometry, two partitions, center-minimal products and depth-gap balancing. Let K>=1, n>=K+1, n>=3, N=8K+1, ell=ceil(log2 N),

    r=1/(100 sqrt(K ell)), q=4r²,
    R=r/(1000 sqrt K), rho=R/8.

The original matching through degree K+1 is already the complete finite Banach contraction on bounded source families from the rooted-walk proof, and is unchanged because Omega_m=1 on these degrees. Freeze its same actual source s, supported in degrees 2,...,K+1. Its original coefficient-family radius-r norm is <=q. Keep exactly the same balanced v,w, common unitary u and actual derivative tau. Extend the normalized diagonalization in both partitions to arbitrary finite degree M, now possibly M>n, and use the weighted coefficient-family norm

    sum_(m=0)^M r^m sup_y |f_(y,m)| / Omega_m.

We spell out the transfer of the majorants to avoid confusing this with ordinary analytic convergence. For a fixed root, the normalized scalar absolute coefficient of multiplication by its w series is bounded by convolution with W=sum_m sup_y |w_(y,m)| z^m/Omega_m. The normalized absolute coefficient of tau z³ d/dz is bounded by multiplication by z², by Section 2; an edge insertion is bounded by multiplication by z times its unchanged constant edge magnitude. These are coefficientwise comparisons in their original order; a derivative is not commuted across any edge. Each scalar constant gap inverse has the identical finite geometric expansion as the pinned proof, and its normalized absolute majorant is (1-E/|gap|)^(-1), E=W+z². Telescoped differences in w use replacement of a single factor, with the same nonnegative majorants. The distinct-vertex product estimate still has H0=5K ell, the same first-return cycle grouping is exact as a finite degree recursion, and the majorant is

    Phi <= S/(1-H0(E+S)),    S=sum_j sup_c |s_(c,j)| z^(j+1).

Here S needs no weight change since its degrees are <=n. At radius r, ||S||<=q and ||W||<=2q imply H0 q=1/500 and 1-H0(E+S)(r)>=99/100. Therefore the same diagonal fixed-point map on the complete weighted radius-2q ball maps into itself and has Lip_w<=H0 q/(99/100)²<1/100. This establishes existence for each M; uniqueness by degree induction shows its coefficients agree with the normalized recurrence, and with the frozen matching at low degrees. In particular the bounds are consistent as M increases without limit.

The constant path factors of the pinned open-walk estimate (including the depth-gap balancing) do not change. Its perturbation majorants use exactly the edge insertion and gap inverse comparisons just verified. In detail, for a path of l edges the absolute constant product is <=T^l times the product of 2^(-j) for its returns, with T=18 sqrt(K)/r. The normalized perturbation majorant at R is <=2 at every occurrence, since 3K(2q+R²)<1/2. The same nonnegative adjacency matrix W_adj has row and column sums <=3. Thus the degree-m normalized entry times R^m is dominated by the sum over l>=1 of (2TR)^l (W_adj^l)_(xy). Row and column sums <=(6TR)/(1-6TR)<1, and the Schur test gives a genuine full operator-norm estimate. For all m>=1 we have obtained

    ||Lambda_m^v||,||Lambda_m^w|| <= 2q r^(-m) Omega_m,
    ||G_m^v||,||G_m^w|| <= R^(-m) Omega_m.

The simultaneous root suprema and finite-M estimates ensure these are uniform on the infinite direct sums and compatible for every m; we have not replaced the direct sum by finite matrix numerics or assumed an unweighted analytic limit. The common diagonal is unitary. The actual v,w have the same bounds as in the pinned construction.

Now Delta=Lambda^v+z²I-Lambda^w has no degrees through K+1. Its formal primitive P=sum_(m>=K) Delta_(m+2)/(tau m) z^m has, by the integration estimate,

    ||P||_(rho,Omega)
      <= 16 max(n/K,3) (rho/r)^K / (1-rho/r)
      <= 16 n (8000 sqrt K)^(-K)/(1-1/(8000 sqrt K)).

Choose T0=ceil(log2 n), d=floor(log2 T0), K=ceil(4T0/d) for T0>=16, as in the pinned split-tail sizing (n>=K+1). Then n K^(-K/2)<=1. The last bound is <1. This choice also gives ||G^v-I||_(rho,Omega),||G^w-I||_(rho,Omega)<=1/7. Because the diagonal coefficients commute, delta exp(P)=Delta exp(P) in the complete weighted algebra, using bounded derivation and norm-convergent exponential. Consequently the exact full formal gauge and inverse

    F=G^v exp(P) (G^w)^(-1),
    H=G^w exp(-P) (G^v)^(-1)

have weighted norms <=(8/7)e(7/6)<4. They satisfy the exact forward and reverse identities by the product rule. Their coefficients through n agree with the previous finite gauge and bound, since Omega_m=1 there. This is an all-degree completion in a factorial-weighted algebra, not ordinary norm-analytic functions of z.

## 4. Exact Gevrey order for the completed construction and scope

Using the exact formula for Omega_m at m>=n, the two full series satisfy

    1/sqrt(2n) <= L_F,L_H <= 1/(rho sqrt n).

Thus both have exactly Gevrey order 1/2 for each fixed n in the stated construction. This establishes the lower growth obstruction for any full formal solution and a matching order (not a matching type constant) for the actual path-balanced solution. It explains why attempts to establish ordinary analytic full-degree convergence at fixed positive differential coefficient cannot succeed. It does not exclude the varying-n endpoint; the finite coefficients needed for the actual commutator still obey the original bounds, and the K-dependent loss remains. No new same-scope bound on m_H or additional catalogue record is asserted. The existing near-log quantitative proof remains dependent on its pinned conventional geometry and transfer, not on assuming convergence of a full unweighted series.

## Reproduction

Run node check.js. Integer tests verify supermultiplicativity of the squared weights, the exact flat prefix and factorial formula, the derivative and integration factors, and reject using a flat weight beyond n. Exact modular 2x2 polynomial tests (two primes, seeded deterministic coefficient families) check noncommutative inverse derivation, reverse residual identity, coefficient recurrence signs, and a wrong-derivative-sign negative control. Finite tests are supplementary; they do not establish the universal complex operator theorem by enumeration. The new mathematical derivation is Sections 1-4, with the explicit pinned open-path estimates used in Section 3. Same-agent research only; external review, source-specific native admission and replay, and full theorem kernel evidence are pending.
