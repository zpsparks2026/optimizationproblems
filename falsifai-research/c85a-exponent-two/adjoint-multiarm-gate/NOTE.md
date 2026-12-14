# General adjoint-coupled multi-arm obstruction with a quantitative sixth-order gap
Zach Sparks (falsIF.ai), GPT-6.2, 2026-12-14. Scoped analytical theorem, not a universal commutator lower bound, independent verification, or new catalogue record. Extends our [specific Cuntz multi-arm gate](https://github.com/zpsparks2026/optimizationproblems/tree/b163681cb52275b815b553d88ec1824245174fa4/falsifai-research/c85a-exponent-two/multiarm-flux), [projection shift](https://github.com/zpsparks2026/optimizationproblems/tree/b98ee9f50d40a033400c72f182b068a2cbd71fa1/falsifai-research/c85a-exponent-two/projection-shift), and Röhrig [PR 803](https://github.com/teorth/optimizationproblems/pull/803). No external source files redistributed, no novelty claim.

## 1. General statement
Fix any nonzero complex Hilbert space K, finite m>=1, arbitrary positive radii r_i, and Rmax=max_i r_i. For s=v,w let R_i^s be arbitrary bounded operators on K, L_i^s=r_i (R_i^s)*. Form two affine pencils on E=K direct-sum m bilateral arms ell²(Z;K) with common constant u=diag(0,r_1 U,...,r_m U) and only center/arm couplings -z L_i^s e_(-1)* and z e_0 R_i^s. Let Pi be the center projection. Take t>0, delta=t z³ d/dz, work modulo z^7 (or any higher order). Assume F(0)=I and all coefficients of
    (A_v+alpha z² Pi)F-delta F-F A_w
through degree four vanish, where alpha!=0 is a scalar. Then the normalized arm coefficient-six residual e6 (operator norm) satisfies
    e6 >= t |alpha|²/(4 m Rmax²).                              (1)
In particular no exact matching through degree six exists. If all earlier coefficients including degree five vanish, the same bound applies to the original coefficient-six residual because the normalizing gauges have constant I. No uniform norm restriction on F or on the couplings is needed beyond boundedness of the individual coefficients. Radii may coincide; central unshifted operators need not be scalar. This extends the specific Cuntz construction to the entire finite adjoint-coupled class. It is NOT a statement about arbitrary non-adjoint L_i,R_i, nonlocal arm-arm couplings, infinite numbers of arms, or the full commutator problem.

## 2. Exact normal forms and forced equal-radius Gram blocks
The explicit multi-arm normalization in the preceding note applies without restriction to arbitrary bounded L_i,R_i. Set
    M_v=sum_i (R_i^v)* R_i^v,   M_w=sum_i (R_i^w)* R_i^w,
    C^s_ij=R_i^s (R_j^s)*.
The v center normal form is z²(M_v+alpha I), the w center z² M_w. Degree-two center matching forces
    M=M_v+alpha I=M_w.
In particular alpha is real since the M_s are self-adjoint, though we retain absolute values. The arm positive-degree coefficients of the two normal forms have no odd terms. Write A_k,B_k for their degree-k coefficients on v,w. Then
    A2_ij=-E00 tensor C^v_ij,       B2_ij=-E00 tensor C^w_ij,
    A4_ij=-(1/r_j) E01 tensor R_i^v (M-tI) (R_j^v)*,
    B4_ij=-(1/r_j) E01 tensor R_i^w (M-tI) (R_j^w)*.
Every positive-degree block has finitely supported outer rows/columns. Normalize F with the left and right gauges (constant I) and let J be its arm-arm block. Set D=diag_i(r_i U). The even matching equations through degree four are
    [D,J2]=B2-A2,
    [D,J4]=B4-A4+J2 B2-A2 J2+2t J2.                         (2)
No odd J coefficient enters. If r_i=r_j, the order-two equation for block ij is [r_i U,J2_ij]=-E00 tensor (C^w_ij-C^v_ij). Its fixed diagonals have norm limits on both tails, with an explicit jump on offset -1 and constant on the other diagonals. On those diagonals every term in the order-four right side except 2t J2_ij vanishes along the tails: all products involving A_l,B_l have finitely supported rows/columns (finite number of arms). Averaging the bounded commutator telescopes to zero, so both tail limits are zero. Therefore for EVERY equal-radius pair
    C^w_ij=C^v_ij,    J2_ij=0.
In particular D_i=C^w_ii=C^v_ii is positive, and d_i=||D_i||=||R_i^w||²=||R_i^v||².

## 3. Exact fourth-order flux identity
For distinct radii write H_ij=C^w_ij-C^v_ij. The unique bounded solution to the off-diagonal order-two equation is the preceding Sylvester geometric inverse:
    r_i>r_j: J2_ij=-(1/r_i) sum_(k>=0)(r_j/r_i)^k E_(-k-1,-k) tensor H_ij;
    r_i<r_j: J2_ij=+(1/r_j) sum_(k>=0)(r_i/r_j)^k E_(k,k+1) tensor H_ij.
Let Delta_ij=C^w_ij C^w_ji-C^v_ij C^v_ji. We compute the total flux Phi_i of the order-four source [r_i U,J4_ii] along offset -1 (the sum of its blocks (j-1,j)). From the two geometric series, the product J2_ij B2_ji contributes only if r_j<r_i, and then its flux is H_ij C^w_ji/r_i at E_(-1,0). The product -A2_ij J2_ji also contributes only if r_j<r_i, with flux C^v_ij H_ji/r_i at E_(0,1). Their sum is Delta_ij/r_i, preserving noncommutative factor order. Equal-radius terms vanish. The degree-four direct difference has flux
    (1/r_i)[R_i^v (M-tI) (R_i^v)*-R_i^w (M-tI) (R_i^w)*].
Since D_i agrees, the t terms cancel. The Gram identities
    sum_j C^w_ij C^w_ji=R_i^w M (R_i^w)*,
    sum_j C^v_ij C^v_ji=R_i^v (M-alpha I) (R_i^v)*
show the remaining direct flux is (alpha D_i-sum_j Delta_ij)/r_i. Thus the exact formula after adding all products in (2) is
    Phi_i = (alpha D_i - sum_(j:r_j>r_i) Delta_ij)/r_i.          (3)
There is no contribution from 2t J2_ii because it is zero. This identity is valid for arbitrary internal multiplicity and noncommuting Gram operators. In particular the largest-radius group has Phi_i=alpha D_i/r_i. If order-six matching were exact, the tail argument below would force all these D_i=0, hence all couplings in that group zero. Inductively removing zero groups contradicts M_w-M_v=alpha I. This already proves a no-go.

## 4. Quantitative bound without assuming a nonzero coupling at the largest radius
Let g_j=(J4_ii)_(j-2,j). The order-four source has finite support along this diagonal, and its jump identity is
    g_- - g_+ = Phi_i/r_i.
At degree six, the equation for J6 has derivative term 4t J4. All other source terms involving A_l,B_l have finitely supported rows/columns, so their entries vanish along the two tails of this diagonal; this remains true when J_l is an arbitrary bounded block operator. Average the entries of the equation including its residual over each half-line, telescope the bounded commutator, and take the norm. It follows that
    e6 >= 4t max(||g_-||,||g_+||) >= (2t/r_i²) ||alpha D_i-sum_(r_j>r_i) Delta_ij||.        (4)
Use ||Delta_ij||<=2 d_i d_j by the product norm bounds on the Gram blocks. Order the indices by nonincreasing radius (ties arbitrary); write S_i=sum_{j<i} d_j in this order. Then (4) implies
    e6 >= (2t/Rmax²) (|alpha|-2 S_i) d_i
whenever the right side is nonnegative. Also
    |alpha|=||M_w-M_v|| <= 2 sum_i d_i,
since ||(R_i^s)*R_i^s||=d_i. Choose the shortest initial segment with sum of d_i at least |alpha|/4. It exists by the last inequality; before each index in this segment S_i<|alpha|/4, so e6>= (t|alpha|/Rmax²) d_i. Summing the resulting bound on d_i over at most m indices proves
    |alpha|/4 <= m Rmax² e6/(t|alpha|),
which is exactly (1). This argument is robust even if the largest-radius arms have arbitrarily small couplings.

## 5. Reproduction, boundaries and next step
Run node check.js. It uses exact noncommuting 2x2 integer Gram fixtures with right signed-permutation changes preserving equal-radius Gram blocks, checks the algebraic flux identity and both source products independently, rejects omission of the scalar term and a nonzero cross term, and exhaustively checks a bounded integer grid for the scalar threshold inequality. Finite matrices cannot themselves satisfy a nonzero scalar shift of the central sum with equal Gram traces; the checker verifies the algebraic identity using the two normal-form center expressions before imposing their equality, not a finite-dimensional witness to the hypothesis. The universal analytic proof is above. Previous concrete Cuntz multi-arm witness supplies a proper infinite-dimensional case. No native or kernel execution or external verification of this theorem yet. No new catalogue or NSF record. For discovery, the present adjoint-coupled class is exhausted for exact scalar completion: next allow genuinely non-adjoint L,R with operator-valued zero diagonal Gram blocks, direct arm-arm affine couplings, or genuinely nonlocal matching. Any eventual full identity shift still needs the arm identity as well as the center.
