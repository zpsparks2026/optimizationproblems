# Harmonic spectral gaps and split norm transfer

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, 14 December 2026. Provisional conventional analytical refinement; no external review, native claim-specific execution, Lean certification, Governor release, or new catalogue priority. The cycle-matching and block-template ideas are credited to André Röhrig and Terence Tao. This refines the source-pinned [global residue construction](https://github.com/zpsparks2026/optimizationproblems/blob/c38c75bf19eaac60781378eb1dfe7b5bff8201e4/falsifai-research/c85a-exponent-two/global-residue/NOTE.md), [Fourier interlacing](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), and [block transfer](https://github.com/zpsparks2026/optimizationproblems/blob/fe16d2a4a727b3292d453e6cc7d2254fdcd3870e/falsifai-research/c85a-exponent-two/circular-two-arm/NOTE.md). Prior exponent-one claim [PR803](https://github.com/teorth/optimizationproblems/pull/803). No third-party source redistributed.

**Provisional quantitative theorem.** For every infinite-dimensional complex Hilbert space H, uniformly in H, with s=log_2(1/eps) tending to infinity,

    m_H(eps) = O(s (log s)^5 / (log log s)^2).

This improves the previously posted overhead (log s)^8/(log log s)^6. It neither proves O(s) nor improves the catalogue exponent over the earlier PR803.

## 1. Harmonic inverse-gap estimate

Use the interlaced geometry, N=8K+1, M=K+1, distinct labels on the Nth unit roots within each block, and normalized source residues as in the pinned global-residue note. Let ell=ceil(log_2 N). For cyclic distance h between labels, 1<=h<=4K, concavity of sine on [0,pi/2] gives |a_y-a_x|=2sin(pi h/N)>=4h/N. At most two labels lie at each distance from any given label. Thus, in each block, uniformly in y,

    sum_(x!=y) |a_y-a_x|^(-1) <= (N/2) H_(4K) <= 5K ell,
    max_(x!=y) |a_y-a_x|^(-1) <= N/4 <= 3K.

Here H_m is the harmonic sum, bounded by 1+ceil(log_2 m) via dyadic groups (each group after the first contributes at most one), and 1+ceil(log_2(4K))<=ell. The squared inverse gaps sum is at most 15K^2 ell. This replaces the prior crude K^2 first inverse-gap sum by K log K.

Use radius r=1/(100 sqrt(K ell)), q=4r^2=1/(2500 K ell), and the same truncated coefficient norm and source ball as the global-residue note. The center-minimal product estimates and half-leakage imply ||R||_r<=||s||_r for either partition. The static characteristic residue equation is unchanged:

    w_y=R_y/(1-D_y), D_y=sum_(x!=y) R_x/(a_y-a_x+w_y).

For ||w||_r<=2q, every gap inverse is bounded in coefficient norm by twice its zero-degree inverse (2q<=1/(6K)). Hence ||D||_r<=10K ell q=1/250<delta=1/100. Moreover

    ||D(R,w)-D(R',w')||_r
    <=10K ell ||R-R'||_r+60K^2 ell q ||w-w'||_r.

The inverse-difference identity and squared-gap sum establish the second term. The w-map is invariant on the radius-2q ball and its Lipschitz constant at fixed R is at most 60K^2 ell q^2/(1-delta)^2<1/10000. Its Lipschitz constant at fixed w in R is at most 1/(1-delta)+10K ell q/(1-delta)^2<103/100. The fixed point is therefore Lipschitz in R with constant less than 2. For the remainder w-R, the product/inverse difference identities give Lipschitz constant at most

    delta/(1-delta)+q(10K ell+120K^2 ell q)/(1-delta)^2 < 1/16.

This holds in the complete coefficient space, not merely at fixed scalar z. The linear difference of residues across partitions has inverse norm <=2 by the inherited half-leakage parent map. The static remainder vanishes at zero.

## 2. Differential perturbation and coefficient bounds

Assume n >= (1000K)^M, tau=1/n. On the enlarged source ball ||s||_r<=2q, use the constant diagonal similarity with depth factor A0=2/r exactly as in the global-residue note. Forward weights have size A0; return weights are <=q/r by |P_j(c)|<=2^j and |s_(c,j)|<=2q r^(-j-1). Thus the forward norm <=sqrt(2) A0 and return-row norm <=sqrt(2K) q/r; their sum is bounded by b=8/r=800 sqrt(K ell). The unit-circle diagonal A has norm exactly one. The Fourier inverse norm remains <=3K.

Use smaller radius R=r/(1000K) and the same normalized zero-diagonal U recurrence and diagonal Lambda_+ as in the pinned note:

    Lambda_+=diag(zB(I+U)),
    U=J(zB(I+U)-tau z^3 U'-U Lambda_+).

In the coefficient norm at R put a=3K R b=24/1000 and d0=3K tau M R^2<1/1000. The radius-1/2 U-ball is invariant (a(3/2)^2+d0/2<1/2), with Lipschitz constant <=3a+d0<1/8. Comparing tau and zero at the fixed points gives ||U_tau-U_0||_R<=d0, then ||Lambda_tau-Lambda_static||_R<=R b d0. The unique normalized series are finite polynomials in source coordinates by degree recursion with fixed gap denominators. Passing to radius r costs at most (1000K)^M, and the Cauchy directional derivative estimate on the radius-q disk inside the enlarged source ball gives

    Lip(E) <= (1000K)^M R b d0/q
           <= ((1000K)^M/n) * 24 M/(4*10^9 K^2) < 1/16.

All estimates use the actual tau term, and E(0)=0 because no return edges means no diagonal closed walk. For the two partition differences the sum of the two static nonlinear and two differential remainders has Lipschitz constant <=1/4 and vanishes at zero. Therefore the same source fixed-point map s -> -L_linear^(-1)(z^2 I+Q(s)) is a contraction with constant <=1/2 and value at zero of norm <=2r^2=q/2, on a complete invariant radius-q ball. This proves existence with all degrees matched through K+1.

After permanently balancing the blocks as above, extend the unique differential recurrence through degree n. The Fourier/Catalan coefficient bound from the pinned interlaced note gives ||G_m||,||Lambda_m|| <= (12K(b+1))^m <= L^m, where now

    L=10000 K sqrt(K ell).

The common label u is unitary diagonal; both v,w have norms <=b<=L. All block direct sums and similarities used separately within the two partitions have the same diagonal labels and the balanced operators are bounded.

## 3. Split the transfer estimates rather than bounding the unitary by L

Keep the pinned exact transfer identity and its radius rho=(8L)^(-1)(nL^2)^(-1/K). It supplies F=I-sum_(j=0)^(n-1)c_j z^(j+1), ||F||_rho<4, ||c_j||<=4rho^(-j-1), and cancels every row except row 1 of the last-column commutator residual. In particular 0<rho<=1, b rho<=1. The block formulas in the pinned transfer are

    X0=J+C_bcol, D0=n(J_u+V)+U+n C_(bcol u),
    bcol_i=c_(n-i),
    S_ii=(2/rho)^(i-n) I.

Here J is the lower shift, J_u the lower shift with entries u, V has v on the diagonal, and U has upper entries iI. After conjugation the last-column norm is <=8/rho, the lower shift scales by 2/rho and the upper by rho/2. Crucially ||u||=1 independently of L, so

    ||X|| <= 10/rho,
    ||D|| <= n(2/rho+b+rho/2+8/rho) <= 12 n/rho.

For the only surviving row, bcol_0=0, so the unscaled residual is bounded by

    ||r_1|| <= n(2b||c_(n-1)|| + ||c_(n-2)||/n
                         + 2||c_(n-1)|| ||c_0||)
              <= 44 n rho^(-n-1),

using b rho<=1, rho<=1, n>=2, and ||u||=1. Similarity multiplies this corner by (2/rho)^(1-n), hence the residual is at most 88 n rho^(-2) 2^(-n). Both bounds therefore follow with

    B(n,K)=7680 L^(2+4/K) n^(1+2/K),
    ||D||||X||<=B(n,K), ||[D,X]-I||<=B(n,K)2^(-n).

This removes a full factor L from the earlier norm-product majorant. The exact polynomial identities and arbitrary-H amplification are those proved in the pinned transfer note. All their required coefficient bounds and common-label hypotheses have been discharged. No finite-dimensional approximant is substituted for a bounded infinite-dimensional witness.

## 4. Optimize

Let t=log_2 n and choose K=floor(t/(log_2 t+10))-1 for sufficiently large n. As in the global-residue note, (K+1)log_2(1000K)<=t, K=Theta(t/log t), and t/K=log_2 t+10+o(1). Thus n^(2/K)=O(t^2), ell=O(log K), and L^(2+4/K)=O(K^3 log K) (the extra power 4/K has bounded effect). Consequently

    B(n,K)=O(n t^5/(log t)^2).

For sufficiently large s=log_2(1/eps), n=ceil(2s) gives B(n,K)<=2^(n/2), hence the claimed error and upper norm product. This is a quantitative refinement of exponent one, not the linear-logarithm endpoint or an independent claim of priority. The remaining major obstacles are K-dependent gap/normalization estimates and the exponential differential threshold.

## 5. Reproduction and assurance

Run node check.js. Exact integer/rational scalar controls validate the dyadic grouping, invariant/contraction constants, perturbation estimate, split transfer, and rejection of an oversized constant radius in this certificate. They do not prove the complex operator identities or exclude all constant-radius constructions. The conventional argument explicitly inherits the pinned geometry, determinant, Fourier and block identities; independent audit and actual native replay are outstanding. No new catalogue submission or NSF record count is sought, no kernel/Governor release asserted.
