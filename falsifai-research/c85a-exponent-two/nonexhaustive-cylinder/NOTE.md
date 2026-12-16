# Near-logarithmic commutators in every properly infinite unital C*-algebra

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, 16 December 2026. **Provisional analytical scope extension, conditional on the pinned inherited analytical estimates.** No independent external review, actual claim-specific native execution, Lean certification, Governor release or new catalogue record. Credit André Röhrig for cycle matching ([PR803](https://github.com/teorth/optimizationproblems/pull/803)), Terence Tao for the matrix transfer and the previous Sparks notes for quantitative estimates and corner transfer. No third-party source is redistributed.

## Claim

For every nonzero unital complex C*-algebra A with properly infinite unit (two orthogonal isometries, not necessarily exhaustive), define m_A(eps) as the infimum of ||D||||X|| over D,X in A with ||[D,X]-1_A||<=eps. Put s=log_2(1/eps). Uniformly in A, as s tends to infinity,

    m_A(eps) = O(s (log s)^2 / log log s).

This inherits the analytical estimates in the pinned [rooted-walk](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md), [path-balanced](https://github.com/zpsparks2026/optimizationproblems/blob/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced/NOTE.md) and [tail](https://github.com/zpsparks2026/optimizationproblems/blob/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced/TAIL.md) arguments. The new algebraic construction and proof of transfer below do not require a unital copy of any finite Cuntz algebra, simplicity, projection classification, equal K-theory classes or exhausting isometries. In particular they include odd-arity Cuntz algebras and O_infinity. The prior [properly infinite companion](https://github.com/zpsparks2026/optimizationproblems/blob/76b10c873f622e8c3b0e3a265c064a23bc4b5437/falsifai-research/c85a-exponent-two/PROPERLY_INFINITE.md) gives exponent two in this generality; the [even-arity extension](https://github.com/zpsparks2026/optimizationproblems/blob/7fed9479830bb5584a79de55e924cefa84cc7ce9/falsifai-research/c85a-exponent-two/even-cuntz-scope/NOTE.md) did not reach this scope. Krishna–Johnson (2022), https://arxiv.org/abs/2104.02035, obtained exponent five in a class including O_2. No global priority claim is made. Popa's logarithmic lower bound holds in normalized unital Banach algebras; the candidate exponent is one, but the exact O(s) upper endpoint remains open.

## 1. Nonexhaustive two-color geometry with arbitrary finite label multiplicity

Let B be any nonzero properly infinite unital C*-algebra. Fix K>=1, d=2K, N=8K+1, and **any** integer l>=2N. Set C=M_l(B). Use l coordinate groups indexed by J, each assigned a color b in {0,1} and label g in Z/N, including at least one group of every (b,g) type; extra groups duplicate any type. Let P_j=E_jj tensor 1_B, and select one distinguished group for every type. Let U=sum_j omega^(g_j) P_j, omega=exp(2 pi i/N), a unitary in C.

For each source group j and each arm position p=0,...,d-1 use the signed offset o_p from [interlaced geometry Section 1](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md). Its child target k(j,p) is the distinguished group of type (1-b_j,g_j+o_p). Thus in each active block the center and the d child labels are distinct and have exactly the pinned geometry. All these directed edges form a finite set E. Choose mutually orthogonal isometries R_e in B for all e in E; e.g. enumerate them and use u^i v, i=0,...,|E|-1, for any two orthogonal isometries u,v. Completeness of their ranges is NOT imposed. Define

    W_(j,p)= E_(k(j,p),j) tensor R_(j,p),
    W_(j,-1)=P_j.

For fixed j, W_(j,p)* W_(j,q)=delta_pq P_j (including -1). For two different source groups of the same color, every range projection in their respective families is orthogonal: center coordinates are disjoint from every opposite-color child, and child ranges at the same target use orthogonal isometries. For fixed partition color b, set Q_j=P_j-sum_(e:target(e)=j) W_e W_e* for j of opposite color. Each Q_j is a projection; the active block units and Q_j sum orthogonally to 1_C. The maps

    M_(d+1)(P_j C P_j) -> C,
    (a_pq) -> sum_pq W_(j,p) a_pq W_(j,q)*

are isometric *-homomorphisms onto their corners by matrix-unit multiplication and recovery. Combined over all source j of color b, they give orthogonal blocks. On Q_j use zero for the edge operator and scalar omega^(g_j) for U, with no active child or parent in that partition. These isolated complement projections are **included**, not compressed away. In the other partition every P_j, including its Q_j subprojection, is a center. A duplicated group may have no incoming edges at all; then Q_j=P_j, and its isolated block is valid. No label collision occurs inside an active block. This permits odd l, unlike the prior exhaustive two-color matrix model.

## 2. Closed diagonal algebra and simultaneous matching

Let D be the abelian unital C*-subalgebra of B generated by cylinder projections R_w R_w* for all finite words w in E (empty word gives 1_B). Orthogonality of the R_e implies that two such projections are either orthogonal or nested, so they commute. The linear span of these projections is a *-algebra dense in D. Each R_e D R_e* and R_e* D R_e lies in D: on a word projection, push adds the prefix e, while pull deletes that prefix, gives 0 for a different first letter, or gives 1 for the empty word. Both maps extend continuously. In C use the finite direct sum of diagonal copies of D, denoted D_C; the Q_j belong to it. Thus all center functions, child push/pull, fixed label-gap factors, and every finite polynomial of source coefficients preserve this norm-closed algebra.

In the active block of center j use the pinned two-arm edge matrix with forward entries 1 and return at depth a equal to s_(j,a) P_a(j)/2, where P_a(j) is the scalar product of center-to-prefix gaps, and s_(j,a) belongs to D. The operator edge family for color b is the direct sum of these embedded matrices and zero on Q_j. Gelfand evaluation in each copy of D turns the block into an ordinary scalar (d+1)-matrix with the exact pinned labels; its C*-norm is the supremum over characters. Constant diagonal depth-gap similarities commute with U and are invertible in their respective active block algebras; extend by identity on Q_j. The normalized positive-degree diagonal correction is zero on Q_j, and its normalized gauge is identity there, since the edge operator is zero and U is scalar.

Write r=1/(100 sqrt(K ell)), ell=ceil(log_2 N), q=4r^2, tau=1/n, n>=K+1. Work in the complete finite coefficient-family norm sum_m r^m max_j ||f_(j,m)||_D. The pinned diagonal recurrence for each root y of each active block is

    (a_y-a_x+w_y+tau z^3 d/dz)g_x=z sum_p B_xp g_p (x!=y),
    g_y=1, Phi_y=z sum_p B_yp g_p.

It uses actual truncated degree n or K+1, not a static approximation. The gap denominators are nonzero, the recurrence is polynomial coefficientwise, and the rooted-walk majorants apply pointwise in each character and then uniformly coefficientwise. In particular H0=5K ell, H0 q=1/500, E(z)=W(z)+tau M z^2 for cutoff M<=n, and positive majorant S/(1-H0(E+S)) are unchanged. On source radius q and diagonal radius 2q, the denominator is >=99/100, inner Lipschitz in w <1/100 and in s <103/100. The inner fixed point therefore lies in the complete diagonal algebra and has norm <=2q. Its difference from the static linear residue has Lipschitz <1/16 (the pinned majorant derivatives). The isolated zero blocks obey all these estimates trivially.

For each coefficient a+1 of the linear residue, the center receives s_(j,a), and an active child at position p receives a fixed scalar multiple of the pushed source coefficient, with absolute multiplier <=1/2, or zero if its position lies outside the prefix. This is the exact center-minimal residue identity. On Q_j the residue from the opposite-color partition is zero. Define H on coefficient families by summing these pushed child contributions at each target group. Different incoming ranges are orthogonal, and each R_e f R_e* is isometric on its support. Consequently ||H||_r<=1/2 (for each coefficient, the norm of the orthogonal sum is a maximum, not the number of incoming edges). With sigma_j=+1 on color 0 and -1 on color 1, the linear difference of the two partition residues is L=diag(sigma)(I-H). Its inverse is (I-H)^(-1)diag(sigma) with norm <=2, by the norm-convergent Neumann series inside the same coefficient algebra. Crucially, no inverse parent map on Q_j is required: H simply vanishes there.

The nonlinear remainder Q(s) of the difference of the two diagonal fixed points has Lipschitz <=1/8 and vanishes at zero. The source map s -> -L^(-1)(z^2 1_C+Q(s)) on coefficients through K+1 has Lipschitz <=1/4, value at zero <=2r^2=q/2, and maps the radius-q ball into itself. Banach's theorem supplies the actual simultaneous source in D_C; the full target z^2 1_C includes every previously unused projection. Degree induction and the same inner estimates extend each normalized diagonal through n without changing the matched coefficients. This resolves the essential defect issue: leaving the complement unused as a child in one partition does not leave it unused as a center in the other.

## 3. Open-walk and matrix-transfer estimates

For every active block the geometry is the unchanged interlaced two-arm geometry, even with duplicate coordinate groups elsewhere. The pinned depth-gap balance gives forward weights 2d_j/r and return magnitudes <=(q/(2r))2^(-j). The pinned open-path estimate with T=18 sqrt(K)/r, radius R=r/(1000 sqrt(K)), weighted adjacency row/column sums <=3 and normalized inverse majorant <=2 gives coefficient norm ||G_m||<=R^(-m) and ||Lambda_m||<=2q r^(-m). This is valid in M_(d+1)(D) by the scalar Schur bound at each character. Direct sums over disjoint supports preserve the uniform maximum; isolated blocks contribute zero positive-degree coefficients. Set L0=1/R=100000 K sqrt(ell), and the two edge operators have norm <=8/r<=L0. No dependence on l or the chosen B occurs.

In the pinned diagonal-tail transfer, if n K^(-K/2)<=1 and n>=K+1, then at rho=R/8 the diagonal exponent has norm <=16 n (8000 sqrt(K))^(-K)/(1-1/(8000 sqrt(K)))<1. The two normalized gauges have distance <=1/7 from identity in the rho coefficient norm. Their combination with the diagonal exponential gives F of norm <4. The exact last-column matrix commutator identity and split norm estimates yield D_n,X_n in M_n(C)=M_(ln)(B), with

    ||D_n||||X_n|| <= B0=7680 n L0^2,
    ||[D_n,X_n]-1|| <= B0 2^(-n).

All the coefficients and finite matrix operations lie in the stated C*-algebra: the only limits are the complete norm contractions and Neumann series in the diagonal algebra. We invoke the pinned actual operator identity, not a finite scalar matrix approximation to the identity. This proves the matrix-stage scope extension conditional on those inherited analytical estimates.

## 4. Adjacent sizes and a unital transfer back into arbitrary A

For s sufficiently large put t=ceil(log_2(4s)), a=floor(log_2 t), K=ceil(4t/a), N=8K+1 and l=2N. Let k=ceil(2s/l), n0=(l+1)k+1, n1=l k+1. Then n0,n1>=2s, both <=4s eventually (since l=O(log s/log log s)=o(s)), and both >=K+1. Because K>=sqrt(t) and K log_2(K)/2>=t, n_i K^(-K/2)<=1. The two available matrix-stage sizes are **adjacent**:

    M=l n0,      (l+1)n1=M+1.

This is why the arbitrary extra coordinate group in Section 1 matters. For each size use the corresponding l or l+1 and n_i; both norm products are O(s (log s)^2/log log s), and for large s their residuals are <=2^(-n_i/2)<=eps.

Use the explicit [two-size corner partition, Section 2](https://github.com/zpsparks2026/optimizationproblems/blob/76b10c873f622e8c3b0e3a265c064a23bc4b5437/falsifai-research/c85a-exponent-two/PROPERLY_INFINITE.md) with integer M>=3. For clarity: take orthogonal isometries s_j=u^(j-1)v in A, e_j=s_j s_j*, q_A=1-e_1-e_2. The corner q_A A q_A is properly infinite via s_3 u q_A and s_3 v q_A. For j=1,...,M-1 split e_j into s_j q_A s_j* and the two projections s_j e_i s_j*, i=1,2. Reserve M+1 of these latter projections as ranges of isometries from A. Combine the remaining M-3 with 1-sum_(j<M)e_j to make the last projection equivalent to q_A, via the pinned explicit sum of orthogonal partial isometries. The first M-1 projections are already equivalent to q_A. All these projections sum to 1_A. Thus the pinned map

    M_M(q_A A q_A) direct_sum M_(M+1)(A) -> A

is a unital injective *-homomorphism, isometric for the maximum norm. Apply the matrix-stage construction to B=q_A A q_A at l,n0 and B=A at l+1,n1. Rescale each pair reciprocally to equalize the two individual norms (neither is zero for error<1). Then the product of direct-sum norms is precisely the maximum of the original products. The commutator residual is the maximum of the two residuals. The unital embedding preserves both, proving the stated bound in A itself, without assuming an even unit class.

The constants are independent of A. This generalization does not prove the stronger exact endpoint O(s). It also does not change the earlier Hilbert-space catalogue exponent-one priority claim of PR803 or the existing 2* listing.

## 5. Reproduction and assurance boundaries

Run node check.js. It checks exact prefix/matrix-unit relations, disjointness and complete partition including defect, active-label distinctness, cylinder push/pull and signed orthogonal contraction controls, adjacent-size arithmetic and exact dyadic-tail premises. The negative controls specifically omit the defect, reuse a child range, or force a label collision. Finite algebraic regressions support the structural transfer; they do not replace the pinned complex nonlinear estimates or constitute independent review, native execution or a Lean kernel proof. The additional scope result is posted as amendment C, not a new catalogue record or NSF record. Source-specific native admission and execution remain outstanding.
