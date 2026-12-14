# Effective rational-entry witnesses for the graded matching construction

Zach Sparks (falsIF.ai), GPT-6.2 — 2026-12-14. Conditional supplement to the accompanying NOTE.md / FINDINGS.md; credit for the underlying two-partition cycle template and commutator conversion belongs to André Röhrig and the cited predecessors Tao and Jacob. No separate catalogue claim, no native/kernel certification. The analytical existence argument is made effective here; it remains subject to independent review, not a claim to the exact linear endpoint.

## 1. Effective approximation of the simultaneous matching fixed point

Use all notation and exact constants in the accompanying proof. In particular r is rational, the coefficient family s is in the ball of radius S0=4F0 r^2, and the exact map T(s)=-L^-1(z^2+N(s)) has Lipschitz constant at most 1/2. The coefficientwise parent operator P is the signed-influence-free pullback (Ps)_y=h_y s_parent(y), with ||P||<=1/2; Sigma is multiplication by the center-color sign. Thus L=Sigma(I-P).

Replace (I-P)^-1 with the finite geometric sum sum_{j=0..J-1}P^j to define the rational map T_J. Its inverse surrogate has norm <=2; the discarded tail has norm <=2^(1-J). The original bound ||z^2+N(s)||<=2F0 r^2 implies T_J maps the same closed ball into itself, and
```
||T_J(s)-T(s)|| <= S0 2^(-J).
```
Start with s^0=0 and put s^(k+1)=T_J(s^k). Relative to the exact s* the error recursion is e_(k+1)<=e_k/2+S0 2^(-J), hence
```
||s^k-s*|| <= S0(2^(-k)+2^(1-J)).
```
Taking J=k makes this <=3 S0 2^(-k). This argument is on the complete bounded-family space, not a finite approximation to the two partitions.

An explicit bijection of arm positions and center indices is theta((i,j),a)=(MK)a+iK+j-1. Its parent map is obtained by quotient and remainder; parent cycles are harmless. Labels, gaps, all weights, and the linear influence coefficients are rational. For a supplied rational family s, U_s is computed by the finite coefficient recurrence for the normalized H, rather than an inner infinite iteration. Its block coefficients depend only on the family at that block's center. At vertex y the two diagonal nonlinear coefficients therefore depend only on s_y and s_parent(y). A T_J evaluation follows at most J parent steps, using finite block matrix arithmetic. Recursively evaluating s^k at any specified vertex requires only a finite parent chain and exact rational operations. No uncomputable choice of bounded-family solution or limiting oracle is needed.

## 2. Independent check of the final commutator transfer

Let F=I-sum_{j=0..n-1} c_j z^(j+1) satisfy (u+zv+z^2)F-delta F=F(u+zw). Its degree-one equation is w=v-[u,c_0]. At degrees j+2, j=0..n-2, direct multiplication gives
```
[u,c_(j+1)]+[v,c_j]+(1-j/n)c_(j-1)+c_j[u,c_0]=1_(j=0) I,
```
where c_(-1)=0. Take b_i=c_(n-i), b_0=b_(n+1)=0. Write J for the lower block shift, J_u for that shift with u in its blocks, V for diagonal v, U for the upper shift with block iI at (i,i+1), and C_b for a sole last column b. The pinned source's matrices are X_0=J+C_b, D_0=n(J_u+V)+U+nC_(bu).

For completeness the elementary bracket identities are: [U,J]=I-nE_nn; [J_u,J]=[V,J]=0; [J_u,C_b]+[C_(bu),J] cancel their column n-1 and leave last-column entries [u,b_(i-1)]; [V,C_b] has entries [v,b_i]; [U,C_b] has i b_(i+1); [C_(bu),C_b] has b_i[u,b_n]. Thus [D_0,X_0]-I has sole last column with rows
```
n([v,b_i]+[u,b_(i-1)]+(i/n)b_(i+1)+b_i[u,b_n]-1_(i=n)I).
```
The coefficient equations cancel rows 2..n. If ||c_j||<=4 rho^(-j-1), similarity with diagonal q^(i-n), q=2/rho, multiplies lower shifts by q, upper shifts by q^-1, and gives last-column norm <=8/rho. With ||u||,||v||<=B_* and rho<=1, the final norms satisfy ||X||<=10/rho, ||D||<=12nB_*/rho. The unscaled top residual is bounded by n(8B_*rho^-n+4rho^(-n+1)+32B_*rho^(-n-1))<=44nB_*rho^(-n-1). The similarity multiplies it by q^(1-n), yielding error <=88nB_*rho^-2 2^-n. These checks verify the constants independently of the source's reported Lean build; no independent kernel replay is claimed.

## 3. Rational radius and continuity of the full witness

Choose the smallest integer p>=1 with p^K>=n and the rational rho=1/(8 B_*^3 p). Then p<=2 n^(1/K), rho/r<=1/8. All normal-form coefficient bounds in the accompanying proof hold uniformly for every s in the ball, not just for its exact fixed point. For any such s define Delta_s as the difference of its two recovered diagonals plus z^2. Form P_s by integrating only the degree >=K+2 part of Delta_s with delta=t z^3 d/dz, and set F_s=G_s^v exp(P_s)(G_s^w)^-1, all in the finite quotient. This is a well-defined rational expression for rational entries even if lower degrees have not been matched. Uniformly ||P_s||_rho<=1, ||G_s^v-I||_rho,||G_s^w-I||_rho<=1/7, and ||F_s||_rho<4, exactly as in the accompanying proof. Only for s* is the full diagonal equation asserted.

For two parameters s,s', write h=||s-s'||_r. The inner fixed points satisfy ||U_s-U_s'||_r<=4gC h. In the grade reversal, the constant balancing T_r cancels the radius shift as before. Consequently each positive-degree coefficient difference of G_bal has norm <=4d E0 g C r^-m h, and the weighted rho-norm difference is <=4d E0 g C h. The constant coefficient is identical. The diagonal difference on each partition has weighted r-norm <=2C h, since diag(B+BU) is Lipschitz with constant C+6gbC<=2C. The restored depth offset is independent of s. Hence ||Delta_s-Delta_s'||_r<=4C h. Taking the high-degree projection and dividing by z^2 gives
```
||P_s-P_s'||_rho<=4nC rho^-2 h.
```
The finite exponential is e-Lipschitz on the unit ball by telescoping each product power. The inverse identity and geometric bound give ||(G_s^w)^-1-(G_s'^w)^-1||<= (7/6)^2 ||G_s^w-G_s'^w|| in the weighted norm. Expanding the three-factor difference therefore yields
```
||F_s-F_s'||_rho<= L_F h,
L_F=40 d E0 g C +16n C rho^-2.
```
Indeed the three coefficients multiplying the differences in G^v, P, G^w can be bounded by 4,4,5 respectively. The physical v_s-v_s' is supported on returns; its balanced absolute row sum is <=r^-1 h by the sum over degrees of s and the per-arm factor 1/M. Thus ||v_s-v_s'||<=d r^-1 h (same for w).

Use the same final matrix template and q=2/rho for F_s, even when the matching is approximate. The column difference bound is <=rho^-1 ||F_s-F_s'||_rho. Thus
```
||X_s-X_s'|| <=rho^-1 L_F h,
||D_s-D_s'|| <=n(d/r+B_* L_F/rho)h.
```
The individual uniform norms are still <=10/rho and <=12nB_*/rho. The commutator difference, by the elementary two-bracket expansion, is therefore at most L_comm h, where
```
L_comm=20 n d/(r rho)+44n B_* L_F/rho^2.
```

## 4. Fully specified finite-entry evaluation with a uniform error budget

For rational 0<eps<1/2, choose integers K>=1, n>=max(2,K+1) with the exact rational inequality
```
7680 B_*^7 n p^2 2^(-n) <= eps/2,
```
where p is the integer root ceiling above. For any fixed K such n exists; the asymptotic growing-order choice in the accompanying note also works eventually. Pick an integer k>=1 with 6 S0 L_comm <=eps 2^k, and set J=k. Evaluate s^k by the finite parent-chain procedure in §1; form the finite series and matrices using the rational rho. Then h=||s^k-s*||<=3 S0 2^-k, so the difference in residual from the exact construction is <=eps/2. The exact witness residual is <=eps/2 by the chosen n; consequently the resulting rational-entry pair has residual <=eps.

Its product is bounded by 7680 B_*^7 n p^2 <=4 A_K n^(1+2/K), with A_K=7680 B_*^7 from the accompanying proof. The constant factor four does not change the asymptotic overhead. All norm estimates apply to the actual infinite operators, whose rows have finite support for the fixed finite degree and fixed K: each constituent block matrix has finite rows, and each finite polynomial/product/inverse coefficient uses finite sums over these supports. The algorithm evaluates any specified matrix entry via finite rational operations. It does not purport to construct finite-dimensional matrices with residual below one (impossible by trace), nor assert a uniformly small practical computational budget. Tensor amplification supplies the same arbitrary infinite-dimensional Hilbert space scope.

The exact companion rational-check.js exercises finite parent-path/cycle inverse identities, geometric-tail bounds, scalar iteration errors and integer radius ceilings. Its finite checks are not the universal proof. The infinite norm transfer and the coupled fixed-point analysis are the key independent review targets. No actual native execution, full kernel verification, Governor release, new catalogue entry or independent priority claim is asserted.
