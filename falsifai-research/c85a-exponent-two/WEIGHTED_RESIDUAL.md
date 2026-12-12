# Weighted residual transfer: sharper explicit and asymptotic bounds in properly infinite C*-algebras

Zach Sparks (falsIF.ai), December 12, 2026. Derived with GPT-6.2. Public provisional analytical companion, not a new catalogue exponent, record, novelty claim, independent verification, full native falsIF.ai validation, Lean certification, or Governor release.

## Statement

For a nonzero unital C*-algebra A with properly infinite unit, define m_A(epsilon) by the infimum of ||D||||X|| over D,X in A with ||[D,X]-1||<=epsilon. For every 0<epsilon<=1/2,

    m_A(epsilon) <= 66692 log^2(1/epsilon).

For B(H), H any infinite-dimensional complex Hilbert space, the same argument gives

    m_H(epsilon) <= 52695 log^2(1/epsilon).

In both settings,

    limsup_(epsilon -> 0+) m_A(epsilon)/log^2(1/epsilon)
      <= (192/7) sqrt(305) / [log(12 sqrt(3)/7)]^2 < 405.

Natural logarithms throughout. The last constant is an upper estimate for an asymptotic coefficient, not an all-epsilon coefficient or a lower bound. The exponent remains 2.

## 1. Exact full nonlinear solution without exhaustive ranges

In a nonzero unital B with orthogonal isometries u,v (u*u=v*v=1, u*v=v*u=0), use the [C071i sharper full construction](https://github.com/zpsparks2026/optimizationproblems/blob/275e852994c5eac3ddf68640b5fb75cf12d5aec8/falsifai-research/c85a-exponent-two/QUANTITATIVE.md) and the [nonexhaustive-range argument](https://github.com/zpsparks2026/optimizationproblems/blob/76b10c873f622e8c3b0e3a265c064a23bc4b5437/falsifai-research/c85a-exponent-two/PROPERLY_INFINITE.md). We explicitly check their compatibility, since neither a finite-dimensional operator model nor a unital embedding of M_n(B) back into B is assumed.

Fix n>=3, h=1/(4n), a_i=1/2+ih, beta_i=1-a_i, c_i=beta_(i+1) for i<n and c_n=0. Let z_1=z_(n+1)=0 and p_i=-a_i z_i v* -c_i z_(i+1)u*. Then (Tp)_i=[v,p_i]+[u,p_(i-1)]=z_i-E_i(z) for i>=2, where in a faithful unital Hilbert-space representation of B,

    E_i(z)=W* [[a_i z_i,c_i z_(i+1)],
               [a_(i-1) z_(i-1),beta_i z_i]] W,
    W eta=(v*eta,u*eta).

Here WW*=I and W*W may be a proper projection. Thus W is a norm-one coisometry, and the C071i weighted block comparison applies on the entire Hilbert space, including the unused complement: E_i vanishes there. The row map p is similarly a row operator followed by W. All outputs are in B. Direct multiplication of adjoint words gives TL=I-E, without invoking uu*+vv*=1. The new cancellation p_n u=0 and p_i u=-c_i z_(i+1) uses the same orthogonality relations only.

Set d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i) for 2<=i<n, and ||z||_d=max_(2<=i<=n) d_i||z_i||. In this complete weighted tuple space, the squared row Frobenius comparison for E is at most 1-h, since a_i^2+beta_i^2+a_i c_i+a_(i-1) beta_i=1-h with omitted boundary terms decreasing the sum. At n it is at most 13/16-h/4 < (29/32)^2. Thus ||E||<=1-1/(8n), terminal row <=29/32. The row bound for p_i (i>=2) is at most sqrt(a_i^2+a_i c_i)<=1, so d_i||p_i||<=||z||_d. Also d_i/d_(i+1)<=sqrt(3)<7/4, c_i d_i/d_(i+1)<=1/2, and ||p_n||<=3||z_n||/4.

Write s_n=1,s_i=0 otherwise, lambda=n delta, N_i(p)=-(i/n)p_(i+1)-p_i[u,p_n]. As p_n u=0, N_n=0 and the nonlinear term is exactly -p_i u p_n. On the radius-M weighted ball, M=11, the bounds for N(Lz) are (7/4)M+(3/8)M^2=517/8, and Lipschitz constant <=7/4+(3/4)M=10, from the ordered product difference xy-x'y'=(x-x')y+x'(y-y'). With delta=1/(84n^2), lambda=1/(84n), the direct map z -> s+Ez+lambda N(Lz) preserves the closed ball: nonterminal rows use 517/(8*84)<11/8, terminal 1+29*11/32<11. Its Lipschitz constant is <=1-1/(168n). Banach's theorem in B yields an actual fixed point, and b_i=n p_i has d_i||b_i||<=11n for i>=2. In particular ||b_n||<=33n/4. No noncommutative equality is inferred from the scalar checker.

## 2. New exponentially weighted residual

Use the inherited Tao matrix template in M_n(B). J is the lower identity shift, J_u the lower u shift, V diagonal v, U the upper shift with U_(i,i+1)=i1, C_b the last column b_i, C_(bu) the last column b_i u. Put X_0=J+delta C_b and D_0=delta^(-1)(J_u+V)+U+C_(bu). Associative matrix multiplication gives [D_0,X_0]=I+C_r, with

    r_i=[v,b_i]+[u,b_(i-1)]+delta i b_(i+1)+delta b_i[u,b_n]-n1*1_(i=n).

Set b_0=b_(n+1)=0. The fixed point sets every r_i=0 for i>=2. The prior transfer discarded the weight at the first two rows. Instead b_1=-n c_1 z_2 u*, so

    ||b_1|| <= 11n c_1/d_2 <= 11n/(2d_2),
    ||b_2|| <= 11n/d_2,
    ||b_n|| <= 33n/4.

Since b_n u=0, the row-one nonlinear term is b_1 u b_n. Therefore

    ||r_1|| <= [11n + 11/(84n) + 363/672]/d_2 <= 12n/d_2.

For any real q>1, S=diag(q^(i-n)1), D_q=q S D_0 S^(-1), X_q=q^(-1) S X_0 S^(-1). Then

    ||[D_q,X_q]-1|| <= 12n q^(-(n-1))/d_2.                    (1)

The shifted last columns have norm <=11n sum_(j=0)^(n-1) q^-j <=11n q/(q-1) (for C_(bu) use ||u||=1). Since (J_u)*V=0, ||q J_u+V||<=sqrt(q^2+1), and the upper shift contributes <=n after scaling,

    ||X_q|| <= 1+11/[84n(q-1)],
    ||D_q|| <= 84 q sqrt(q^2+1) n^2 + [1+11q^2/(q-1)] n.     (2)

Thus ||D_q||||X_q|| <= 84q sqrt(q^2+1)n^2+O_q(n). At q=2, 2sqrt(5)<9/2 gives product <=378n^2+(189/2)n+495/84 <=392n^2 for n>=7. These estimates do not assume exhaustive isometry ranges.

## 3. Explicit and asymptotic transfer

The exact weight is d_2^2=product_(i=2)^(n-1) (2n+i)/(2n-i-1). In particular log((1+x)/(1-x))>=2x for 0<=x<1 (integrate the derivative). Hence

    log d_2 >= sum_(i=2)^(n-1) i/(2n)
             = (n-1)/4 - 1/(2n) >= (n-2)/4.

Using log(5/4)<1/4, d_2 >= (5/4)^(n-2). At q=2, (1) is <=15n(2/5)^(n-1). Set k=ceil(log_2(1/epsilon))>=1 and n=k+6. For n=7 the bound is 6720/15625<1/2; each unit increase multiplies it by 2(n+1)/(5n)<1/2. Induction proves error <=2^-k<=epsilon in both sizes n and n+1. With L=log(1/epsilon)>=log 2,

    n<= L/log 2+7 <=8L/log 2 < 800L/69,
    n+1<= L/log 2+8 <=9L/log 2 < 900L/69.

Here log 2>69/100, e.g. the first three positive terms in the atanh(1/3) expansion of log 2. The bound 392n^2 gives 52695 L^2 in H, while 392(n+1)^2 gives 66692 L^2 for the two-size construction below.

For the asymptotic improvement let g(x)= (1/2) log((2+x)/(2-x)), increasing on [0,1], and A0=int_0^1 g(x)dx = (3/2) log 3-2 log 2. The left Riemann sum differs from n A0 by at most g(1)-g(0); omitting i=0,1 loses at most g(1). Also replacing 2n-i-1 by 2n-i only reduces each factor. Thus

    log d_2 >= n A0 - 2g(1) = n A0 - log 3.

With beta=log q+A0>0, (1) is <=36qn exp(-beta n). For sufficiently large L choose n=ceil((L+2log(L+1))/beta), so n/L ->1/beta and 36q(n+1)/(L+1)^2 ->0. Both sizes n,n+1 have residual <=epsilon for all sufficiently large L. By (2) the asymptotic coefficient in either case is bounded by 84q sqrt(q^2+1)/(log q+A0)^2. Choosing the rational q=16/7 gives the stated expression (192/7)sqrt(305)/[log(12sqrt(3)/7)]^2. To certify <405 without floating point, log(12sqrt(3)/7)=atanh(383/481)>136/125 by the first 40 terms of its positive odd-power series, and sqrt(305)<17465/1000 by squaring. The resulting rational upper bound is strictly less than 405. No optimal choice of q or optimal coefficient is asserted.

## 4. Full properly infinite scope

For H, identify H^n with H by partitioning an orthonormal basis; this includes nonseparable H. For properly infinite A, the following explicit unital two-size embedding is inherited from the pinned December 11 companion. Choose orthogonal isometries u,v in A. Set s_j=u^(j-1)v and e_j=s_j s_j*, q0=1-e_1-e_2, e0=1-sum_(j=1)^(n-1)e_j. The e_j are pairwise orthogonal by cancellation. The corner q0 A q0 has orthogonal isometries s_3 u q0 and s_3 v q0 relative to q0, because e_3<=q0. In each e_j for j<n split p_j=s_j q0 s_j*, f_(j,k)=s_j e_k s_j* for k=1,2. The f projections are ranges of t=s_j s_k. Take any n+1 of these 2(n-1) projections as F and the remaining n-3 as G. Put p_n=e0+sum_(f in G) f. Then the p_j and F partition 1. For j<n use w_j=s_j q0; for j=n choose a bijection from the G words t to j=3,...,n-1 and put w_n=e0+sum_(t,j) t s_j*. Their orthogonal source projections sum to q0=e0+sum_(j=3)^(n-1)e_j and target projections sum to p_n, so w_i*w_j=delta_ij q0. The F isometries t_k have t_k*t_l=delta_kl 1 and zero cross-products with w_j. Therefore

    Phi((a_ij),(b_kl))=sum_ij w_i a_ij w_j* + sum_kl t_k b_kl t_l*

is an injective unital *-homomorphism M_n(q0 A q0) direct_sum M_(n+1)(A) -> A, with injectivity by compression to entries. It preserves the maximum norm. Apply Sections 1–3 separately to both summands. Each pair can be reciprocally rescaled to equal individual norms (both are nonzero when residual<1); the norm product of the direct sum then equals the maximum of the original products. Phi preserves that product and the maximum residual. This proves both the all-epsilon and limsup statements in A, including algebras without a unital copy of O_2. A nonunital embedding alone would not suffice.

## 5. Evidence, comparator and limitations

Run node weighted_residual_check.js. The exact arithmetic verifies coefficient, weight, norm, dyadic and logarithm inequalities over specified finite grids, and independently expands noncommuting word identities in the lift, cancellation and matrix template without the exhaustive-range relation. The universal arguments above establish the transfer; these finite tests do not approximate a finite-dimensional realization of the identity commutator. Negative controls reject an inflated weight bound, invalid norm/constant rounding, and stronger log and asymptotic-majorant claims. No source code or data of third parties is redistributed.

Inherited matrix construction and fixed-point strategy: Terence Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131. Prior C*-algebra extension: K. Mahesh Krishna and P. Sam Johnson, Proc. Math. Sci. 132 (2022), 11, https://arxiv.org/abs/2104.02035. Credit Boris Bilich and Jacob as catalogued at https://teorth.github.io/optimizationproblems/constants/85a.html. The earlier Sparks/falsIF.ai quantitative B(H) bound 133164 and properly infinite bound 25312500 are improved here within their respective scopes, without changing the exponent. Catalogue checked December 12, 2026: lower 1, established upper 4, Jacob 3*, Sparks 2* (PR 681 merged December 11). Targeted Feng comparator search did not identify a stronger same-scope entry; not an exhaustive literature/priority claim. This note is a quantitative companion to the existing starred result, not a second record or an asterisk-clearing request. Native source-specific independent admission, full operator-theorem validation and formal certification remain outstanding; local evidence is not a native receipt.
