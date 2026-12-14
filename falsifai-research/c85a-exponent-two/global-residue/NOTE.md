# Global residue contraction for polynomial matching-order norms

Zach Sparks (falsIF.ai), GPT-6.2 mathematical assistance, 14 December 2026. Provisional analytical refinement, not external review, kernel or native certification, Governor release, or independent priority for exponent one. The cycle-matching and block transfer methods are credited to André Röhrig and Terence Tao. This note builds on [interlaced geometry and transfer estimates](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md) and the [two-arm transfer proof](https://github.com/zpsparks2026/optimizationproblems/blob/fe16d2a4a727b3292d453e6cc7d2254fdcd3870e/falsifai-research/c85a-exponent-two/circular-two-arm/NOTE.md). Original competitor [PR803](https://github.com/teorth/optimizationproblems/pull/803), [proof](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md). No third-party material redistributed.

**Candidate theorem.** For every infinite-dimensional complex Hilbert space H, with s=log_2(1/eps) tending to infinity,

    m_H(eps) = O(s (log s)^8 / (log log s)^6).

The implicit upper constant is universal. This replaces the earlier superpolylogarithmic overhead with a polylogarithmic one; the exact O(s) endpoint remains open. The catalogue exponent is still 1, already claimed by Röhrig. No additional record is claimed.

## 1. Residues turn static matching into a global contraction

Fix K>=1, M=K+1, N=8K+1, and use the interlaced two-arm geometry of the pinned note. Block size d=2K+1<=3K, spectral labels have modulus one, distinct within each block, gap gamma>=4/N>=1/(3K). For a prefix of length j+1 containing the center c and one arm, P_j(y)=product over the other prefix vertices x of (a_y-a_x); the pinned chord proof gives |P_j(c)/P_j(y)|<=1. For each vertex c and j=1..K introduce a normalized source s_(c,j), and assign the return from depth j on each arm to be s_(c,j) P_j(c)/2. Forward edges have weight one.

All series in this section are truncated modulo z^(M+1). Work in the complete coefficient norm ||f||_r=sum_m r^m sup_y |f_(y,m)|, with r=1/(100K), q=4r^2=1/(2500K^2). The source is a series with coefficient s_(c,j) at degree j+1. For matrix families use the same norm with supremum of block operator norms at each degree. These norms are submultiplicative for pointwise products by convolution; restricting to positive degrees preserves completeness. The radius-q source ball is closed.

For the static block A+zB, expansion of the characteristic determinant by permutations gives

    det(lambda I-A-zB)/prod_x(lambda-a_x)
      = 1 - sum_(arm,j) z^(j+1) return_(arm,j)/prod_(x in prefix)(lambda-a_x)
      = 1 - sum_y R_y(z)/(lambda-a_y).

Indeed every nontrivial directed simple cycle contains the center, so no two can be disjoint; the cycle sign is minus and the forward edge product is one. The second equality uses the elementary partial fraction identity 1/prod_(x in prefix)(lambda-a_x)=sum_(y in prefix) 1/[P_j(y)(lambda-a_y)], proved by clearing denominators and evaluating at the distinct nodes. Thus the center residue R_c has coefficients s_(c,j); a child residue at degree j+1 is h_(y,j) s_(parent,j), with |h_(y,j)|<=1/2 (zero if outside the prefix). Across either partition ||R||_r<=||s||_r, since this is true degreewise.

Write the static diagonal eigenvalue series at y as a_y+w_y. It is characterized by

    w_y = R_y/(1-D_y), D_y=sum_(x != y) R_x/(a_y-a_x+w_y).

This follows by multiplying the characteristic identity by the vanishing factor lambda-a_y; all other factors are units. No division by w_y is needed. Conversely the root is unique with w_y(0)=0, by coefficient induction, and is exactly the diagonal of the normalized formal static diagonalization because its similarity is invertible and the diagonal roots are separated at degree zero.

For ||s||_r<=q and ||w||_r<=2q, each inverse gap denominator has norm <=6K (2q<=gamma/2). Hence ||D||_r<=18K^2 q=18/2500<1/100=delta. The equation maps the w-ball into itself. The difference bound is

    ||D(R,w)-D(R',w')||_r
       <=18K^2||R-R'||_r+108K^3 q||w-w'||_r.

The w-map Lipschitz constant at fixed R is at most 108K^3 q^2/(1-delta)^2<1/10000. Its Lipschitz constant in R at fixed w is at most 1/(1-delta)+18K^2 q/(1-delta)^2<103/100. Therefore its unique fixed point is Lipschitz in R with constant <2. The nonlinear remainder w-R=RD/(1-D) satisfies

    Lip(w-R) <= delta/(1-delta)+q(18K^2+216K^3q)/(1-delta)^2 < 1/16.

All bounds hold in the full coefficient norm, not a supremum of pointwise analytic values. In particular the two partitions together give a remainder Lipschitz constant <=1/8.

For the difference of the two linear residue families, the coefficient of degree j+1 is L(s)_y=sigma_y(s_(y,j)-h_(y,j)s_(parent,j)) with sigma_y=+1 for color zero and -1 for color one. By the geometric inverse of the parent map operator of norm <=1/2, L is invertible on the coefficient space with ||L^(-1)||<=2.

## 2. Bound the differential correction without exponential stage rescaling

Let n be an integer satisfying n>=(1000K)^M, tau=1/n. For the actual formal equation with differential term tau z^3 d/dz, compare its diagonal with the static one. For this purpose enlarge the source ball to ||s||_r<=2q. Use the constant block similarity with diagonal A0^depth, A0=2/r. Then forward weights have size A0 and every return has magnitude <=q/r: indeed |s_(c,j)|<=2q r^(-j-1) and |P_j(c)|<=2^j. The two-arm forward operator norm <=sqrt(2) A0, return row norm <=sqrt(2K) q/r; their sum is <=b=8/r=800K. The label and diagonal series are invariant under this similarity, and the same bound applies on the enlarged ball. The operator-norm diagonal commutator inverse J from the pinned Fourier proof has norm <=N/4<=3K.

Use a second radius R=r/(1000K). Write G=I+U, with U zero diagonal and positive degree, and Lambda=A+Lambda_+. The equation is equivalent to

    Lambda_+ = diag(zB(I+U)),
    U = J(zB(I+U) - tau z^3 U' - U Lambda_+).

The derivative term has norm <=tau M R^2 ||U||_R in the truncation. Put a=3K R b=24/1000 and d0=3K tau M R^2<1/1000. On ||U||_R<=1/2 the map has norm <=a(3/2)^2+d0/2<1/2, and Lipschitz constant <=3a+d0<1/8. This is true both for tau and zero. The unique solutions coincide with the normalized coefficient recurrences. Comparing the fixed points gives ||U_tau-U_0||_R <= (8/7)d0/2 <= d0, hence

    ||Lambda_tau-Lambda_static||_R <= R b d0.

Passing back to radius r multiplies the bound by at most (1000K)^M. The difference E(s)=Lambda_tau-Lambda_static is a polynomial map of the bounded complex coefficient families (finite recursion, fixed scalar denominators). Along any complex affine line it is analytic. For s in the radius-q ball and any unit direction, the complex disk of radius q stays in the enlarged ball. The Cauchy integral formula for the directional derivative gives

    Lip(E on radius q) <= (1000K)^M R b d0/q
        <= (1000K)^M/n * (24/1000) M/(4*10^6 K^2) < 1/16.

Integration along the straight segment proves the Lipschitz estimate for any two points. One may apply the ordinary scalar Cauchy formula coordinatewise and use the finite coefficient-sum/sup norms or the Banach-valued formula directly. At s=0, all return edges vanish; the only walks follow the forward arms, so both diagonal series are exactly A, even with the derivative (which adds degree but no edges). Thus E(0)=0.

Let Q(s) denote the sum of the two static nonlinear remainders and the two differential corrections, with the signs of the partition difference. Then Q(0)=0 and Lip(Q)<=1/4 on the radius-q ball. The map

    s -> -L^(-1)(z^2 I + Q(s))

has Lipschitz constant <=1/2 and sends the ball into itself: its value at zero has norm <=2r^2=q/2. Banach's theorem gives a single bounded source family matching Lambda^v+z^2 I-Lambda^w through all degrees <=M, with the actual differential term. This replaces the previous K successive multiplicative rescalings with one global contraction. No infinite-dimensional compactness assumption is used.

## 3. Polynomial operator norms and transfer

Permanently apply the above constant similarities on each partition (they preserve the common diagonal label). Both actual operators are bounded on the common ell^2 vertex space by b. Compute G,Lambda through degree n by the pinned Fourier recurrence, with the original tau=1/n. Because tau(m-2)<=1 up to n, its Catalan bound gives ||G_m||,||Lambda_m|| <= (4 H0(b+1))^m for H0=N/4<=3K. Thus one may choose

    L=10000 K^2,

since 12K(800K+1)<=9612K^2. This also bounds the label and both operator norms. All diagonal matching through K+1 is unchanged by extending the unique recurrence. The pinned two-arm transfer constructs bounded D,X on every infinite-dimensional complex H, with

    ||D||||X|| <= B(n,K)=7680 L^(3+4/K) n^(1+2/K),
    ||[D,X]-I|| <= B(n,K) 2^(-n).

For clarity, the transfer removes the remaining diagonal discrepancy by the truncated exponential of n sum_(j>=K+2) Delta_j z^(j-2)/(j-2); the coefficient norm at rho=(8L)^(-1)(nL^2)^(-1/K) yields ||F||_rho<4. The last-column block construction, similarity and arbitrary-H amplification are exactly Sections 4 of the two pinned notes; their hypotheses are the common label, matching, coefficient norm and n>=K+1, all discharged above.

## 4. Optimization

Let t=log_2 n and a=log_2 t+10. For sufficiently large t take K=floor(t/a)-1>=2. Then (K+1)log_2(1000K)<=t, because K<=t and log_2(1000)<10. Therefore the required n threshold holds. As t tends to infinity,

    K=Theta(t/log t),
    t/K=a+O(a^2/t)=log_2 t+10+o(1),
    n^(2/K)=O(t^2),
    L^(3+4/K)=O(K^6).

Consequently B(n,K)=O(n t^8/(log t)^6). In particular B(n,K)<=2^(n/2) for all sufficiently large n. Take n=ceil(2s) with s=log_2(1/eps), to obtain the stated bound. This is an asymptotic quantitative improvement, not the exact linear-logarithm endpoint and not a new numerical catalogue exponent.

## 5. Reproduction and limits

Run node check.js for exact rational inequalities and finite-field determinant/residue controls including a mutated return coefficient. Finite checks supplement the analytic determinant and Banach arguments; they are not a universal proof by enumeration, nor complex norm validation. This provisional analytical note inherits the explicitly pinned geometry and block transfer, credits the prior exponent-one claimant, and requires independent review and native claim-scoped execution. No new native or kernel receipt, record acceptance or Governor release is asserted.
