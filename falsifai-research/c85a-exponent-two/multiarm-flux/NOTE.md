# Multi-arm Cuntz completion gate: sixth-order flux obstruction
Zach Sparks (falsIF.ai), GPT-6.2, 2026-12-14. Scoped analytical obstruction, not a universal lower bound or new catalogue record. Based on our exact [projection-valued affine shift](https://github.com/zpsparks2026/optimizationproblems/tree/b98ee9f50d40a033400c72f182b068a2cbd71fa1/falsifai-research/c85a-exponent-two/projection-shift), the [localized flux criterion](https://github.com/zpsparks2026/optimizationproblems/tree/656397303b381b97174da65c813e2d043187f400/falsifai-research/c85a-exponent-two/defect-flux), and the differential matching of André Röhrig [PR 803](https://github.com/teorth/optimizationproblems/pull/803). No third-party files redistributed, no novelty claim.

## 1. A natural attempted scalar completion and its exact normal form
Let K be an infinite-dimensional complex Hilbert space, m>=2 a finite integer, S_i a complete Cuntz family: S_i* S_j=delta_ij I and sum S_i S_i*=I. Let E=K direct-sum m copies of ell²(Z;K), with common u=diag(0,r_1 U,...,r_m U), r_i>0. U is the bilateral shift, e_j the coordinate embedding. Couple the center to arm i by affine top block -z L_i e_(-1)* and bottom block z e_0 R_i. No direct arm-arm coupling is added to the original pencil. Call it A(z). Work modulo z^(n+1), delta=t z³ d/dz, t=1/n>0.

Choose the two affine pencils:
    v: L_i=r_i S_i, R_i=S_i*;
    w: L_i=r_i I,   R_i=I.
The natural idea is to sum the central changes of m matched proper-projection shifts. Add alpha z² Pi_center to A_v, with alpha=m-1 and Pi_center=diag(I,0,...,0). The following exact normalization shows why the scalar center does match, but the arm cross terms cannot be ignored.

For a general choice of the L_i,R_i and alpha, set M=alpha I+sum_i L_i R_i/r_i. Let a collect the center-to-arm columns a_i, b the arm-to-center rows b_i. Define their entries at sites -j (j>=1) and k (k>=0) by
    a_(i,j)=-z^(2j-1) r_i^(-j) R_i prod_(h=1..j-1)(M+t(2h-1)I),
    b_(i,k)= z^(2k+1) r_i^(-k-1) prod_(h=0..k-1)(M-t(2h+1)I) L_i.
All other sites are zero. Then ba=0 and G=[[I,-b],[a,I]] has the exact inverse [[I,b],[-a,I-ab]]. Direct multiplication gives
    (A+alpha z² Pi_center)G-delta G=G diag(z² M,T),
    T_ij = delta_ij r_i U - z e_0 R_i b_j.
Indeed the center column gives M, the site zero cancellation uses a_(i,1)=-z R_i/r_i, and the remaining negative-site recurrence is r_i a_(i,j+1)=z² a_(i,j)M+delta a_(i,j). The positive-site row recurrence is r_i b_(i,k+1)=z² M b_(i,k)-delta b_(i,k). The bottom-right block is T by multiplication. This is valid for arbitrary bounded couplings, not a scalar-multiplicity approximation.

For the v choice with alpha=m-1, M=m I, and for w with alpha=0, also M=m I. The Cuntz identities give:
    T^v_ij=0 (i!=j),             T^w_ij=-sum_(k>=0) z^(2k+2) r_j^(-k) prod_(h=0..k-1)(m-t(2h+1)) E_(0,k) tensor I (i!=j);
    T^v_ii=T^w_ii=r_i U-sum_(k>=0) z^(2k+2) r_i^(-k) prod_(h=0..k-1)(m-t(2h+1)) E_(0,k) tensor I.
Only terms of degree <=n are retained. In particular the diagonal arm coefficients are identical at EVERY degree, but the w off-diagonal coefficient at degree two is -E00 tensor I. All positive coefficients in both arm matrices are finitely supported in outer site indices. The next obstruction is valid even for arbitrary bounded (not localized, blockwise finite or scalar) matching gauges.

## 2. Distinct radii: the order-four source has nonzero flux
Suppose F(0)=I solves the original shifted-v/w differential matching through degree four. Normalize with the gauges above, so the arm block J (constant I) satisfies T^v J-delta J=J T^w. Center-arm blocks are irrelevant to this diagonal block equation; the normal forms are block diagonal. Write J_l for its degree-l coefficient. Let A_l,B_l denote the positive-degree coefficients of T^v,T^w and D=diag_i(r_i U). Then
    [D,J2]=B2-A2,
    [D,J4]=B4-A4+J2 B2-A2 J2+2t J2.
Odd coefficients do not enter either equation.

Assume first the radii are pairwise distinct. For i!=j the operator Sylvester equation is
    r_i U X-X r_j U=-E00 tensor I.
It has a UNIQUE bounded solution (geometric inverse after factoring left or right multiplication by the larger shift). Explicitly
    r_i>r_j: X=-(1/r_i) sum_(k>=0) (r_j/r_i)^k E_(-k-1,-k) tensor I,
    r_i<r_j: X=+(1/r_j) sum_(k>=0) (r_i/r_j)^k E_(k,k+1) tensor I.
The series converge absolutely in operator norm. The two formulas follow from direct geometric telescoping, and uniqueness follows from the strict contraction of the homogeneous rearranged equation. Thus J2_ij is fixed. Also J2_ii commutes with U, so every fixed diagonal is constant in its site index. In the degree-four equation for block ii, every term except 2t J2_ii has entries tending to zero along the tails of every fixed diagonal: B4-A4 is zero there, products with A2/B2 have finitely supported rows or columns (finite sum over m arms). Telescoping the left-hand commutator over M consecutive entries and dividing by M forces every constant diagonal of J2_ii to vanish, as t>0. Hence J2_ii=0.

The diagonal block of the degree-four equation now simplifies to
    [r_i U,J4_ii] = sum_(j!=i) J2_ij (-E00 tensor I)
                 = (k_i/r_i) E_(-1,0) tensor I,
where k_i is the number of radii strictly smaller than r_i. In fact only k=0 of the first geometric formula has domain site zero; the second formula has no such term. The flux is positive whenever k_i>0. This is not a numerical instability or an upper bound on an arbitrary norm: it is an exact identity forced by the lower matching equations.

## 3. Sixth-order necessary residual and repeated radii
Set g_j=(J4_ii)_(j-2,j). The preceding identity says r_i(g_j-g_(j+1))=(k_i/r_i) I times 1_(j=0). Thus the two constant half-line values g_-,g_+ differ by (k_i/r_i²) I. At degree six, all terms on the right of [D,J6] other than 4t J4 tend to zero on either tail of every fixed diagonal, since A_l,B_l are localized and all J_l are bounded. This includes all mixed products with J2,J4 and the degree-six defects. If the coefficient-six residual on the normalized arm is E6, average the entries of its block ii at offset -2 over each half-line. The commutator telescopes to zero in the mean, and all localized terms vanish in the mean. Consequently
    ||E6|| >= 4t max(||g_-||,||g_+||) >= 2t k_i/r_i².          (1)
In particular the largest radius r_max has k_i=m-1, and any matching exact through degree four must have sixth-order residual at least 2t(m-1)/r_max². No assumption on J5, operator multiplicity or free diagonal choices was made. If all previous coefficients vanish, the first nonzero residual is unchanged by the normalizing gauges (constant I); (1) then also bounds the corresponding original residual.

If two radii coincide, say r_i=r_j=r, the order-two off-diagonal equation becomes [rU,J2_ij]=-E00 tensor I. Its offset -1 diagonal has two tail values differing by -I/r. At degree four, the same averaging argument now on off-diagonal block ij gives ||E4||>=t/r, when degree two is exact. Indeed all positive arm coefficient products have finitely supported rows or columns and the derivative term is 2t J2_ij. Thus exact matching through degree four is already impossible for repeated radii.

This eliminates the natural complete Cuntz multi-arm scalar-center completion for ALL positive radii, even when one allows arbitrary bounded full operator gauges. It does not eliminate other affine-pencil constructions, modified cross couplings, nonreducing decompositions, or the true logarithmic endpoint. The missing arm-identity shift was not even included in this attempted center completion.

## 4. Reproduction and scope
Run node check.js. The integer checker verifies both truncated geometric Sylvester identities including their boundary residual, their exact products with -E00, aggregated flux on every radius subset of 1..8, the two half-line jump identity and scalar sixth-order lower bound. These finite supplementary tests do not substitute for the all-site analytical argument. The proof depends crucially on t>0, localization of the positive-degree arm coefficients, and the specific Cuntz and identity couplings. We have not obtained independent kernel or native certification. No new catalogue bound, record, NSF record count, or Governor release. The next research direction is to redesign cross couplings rather than merely changing radii, or to use a genuinely nonlocal matching mechanism.
