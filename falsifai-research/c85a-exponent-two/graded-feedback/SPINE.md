# Scalar-inheritance all-column attempt and coherent-state obstruction

Zach Sparks, falsIF.ai; GPT-6.2 derivation, 2026-12-16. Scoped research note following graded-feedback/NOTE.md at 0d13550e9ae2b9ce53cc9c3eb4cfdf57070d1169; no catalogue improvement or independent/native/kernel certification.

Use that note's Fock V, positive a_j,s_j, a_j²+s_j²=1, n>=3. Put u_1=1, u_j=product_(i<j)s_i, B_j=sum_(l=j)^n u_l²/u_j², lambda_j=sum_(l=j+1)^n u_l²/(u_(j+1)u_j). Thus 1+s_j lambda_j=B_j, lambda_(j-1)=s_(j-1)B_j for j>=2, lambda_(n-1)=s_(n-1). Define W_1=e_1, W_j=e_j-s_(j-1)V e_(j-1) for j>=2; V*W_j=0 and ||W_j||=a_(j-1) for j>=2.

On the vacuum spine, D e_1 Omega=0, D e_j Omega=-lambda_(j-1)e_(j-1)Omega, D e_1 U_j Omega=B_j W_j Omega/a_j solve the first n-1 rows on that spine exactly, including offdiagonals; terminal error is a_(n-1). The fast rational profile's individual controls are O(n) because a_(j-1)/a_j<4 and B_j<=n-j+1. This is not a global bounded operator witness.

To extend to all spines test D e_1=A, A Omega=0, D e_j=-lambda_(j-1)e_(j-1)+gamma_j V^(j-1)A for j>=2, arbitrary complex scalar gamma_j, gamma_1=1. Exact first n-1 block columns [D,V]e_j=e_j are equivalent to
A U_j=C_j+beta_j V^j A, C_j=B_j W_j/a_j, beta_j=(gamma_j-s_j gamma_(j+1))/a_j.
Equivalently A=C+L(A), C=sum C_j U_j*, L(A)=sum beta_j V^j A U_j*. The telescoping constraint is sum u_j a_j beta_j=1-u_n gamma_n. The terminal error is exactly -W_n-gamma_n V^n A, orthogonal-range summands since V*W_n=0.

**Theorem.** For the spectral root r in (0,1) given by sum u_j² a_j² r^(-2j)=1, every bounded A satisfying these exact equations obeys
||A|| |gamma_n| >= sqrt(1-r²)/r.
Thus gamma_n=0 is impossible. Full error <=eps forces
||D|| >= n(1-r²)^(3/2)/(r eps).
For the rational profile r<3/8 this exceeds 2n/eps. This excludes only the scalar-inheritance exact-first-columns ansatz, not general graded matrices or approximate first columns.

Proof: for 0<z<r put q²=sum u_j² a_j² z^(-2j)>1, b_j=u_j a_j z^(-j)/q². Then sum b_j²=1/q²<1. The nonzero Fock coherent vector xi=sum_words (product b along word)|word> converges and U_j*xi=b_j xi. Put R_j=sum_(i>=j)u_i² a_i² z^(-2i)/q² (R_1=1,R_n=0), h_j=z^(j-1)R_j/u_j, g=sum e_j h_j xi. Directly a_j b_j+s_j h_(j+1)=z h_j, hence V*g=z g.

Adjoint the A equation on g and pair with xi. The left coefficient multiplying <A*g,xi> is, up to conjugation convention, 1-(1-u_n conjugate(gamma_n))/q². The right divided by ||xi||² is
sum b_j B_j/a_j (h_j-s_(j-1) z h_(j-1))
=[sum_(j=1)^(n-2) R_j+B_(n-1)R_(n-1)]/(z q²),
using h_1 for the first term and s_j² B_(j+1)=B_j-1. The numerator is at least one. Cauchy-Schwarz implies
||A|| sqrt(sum h_j²) |q²-1+u_n conjugate(gamma_n)| >= 1/z.
Let z increase to r; all finite scalar terms continuous and u_n sqrt(sum h_j(r)²)<=1/sqrt(1-r²). This proves the first inequality without taking an infinite coherent vector at r or assuming Neumann convergence. Also A U_1 Omega=(B_1/a_1)e_1 Omega, and ||V^n e_1 Omega||=sqrt(1-u_n²)>=a_1 by the previous exact power identity. Thus ||V^n A||>=B_1>=n u_n²>=n(1-r²), the last inequality from the root equation and r^(2j)<=r². Orthogonality of terminal errors gives |gamma_n|<=eps/[n(1-r²)]. Combine. The numerical constant 55 sqrt(55)/192>2 follows by squaring.

**Linear-map radius.** rho(L)=sqrt(sum |beta_j|² r^(2j)). L^m(A) is a sum over words of m letters with coefficient beta_word, factor V^(sum letters), A and U_word*. Orthogonal word domains and ||V^k||<=C_delta(r+delta)^k give the upper bound on mth roots. For the lower, group by total letter sum k (at most m(n-2)+1 groups). For one group take A rank one from vacuum to a unit vector nearly maximizing ||V^k||. On those word vectors L^m(A) is rank one with squared norm ||V^k h||² sum |beta_word|². Since ||V^k||>=r^k, maximizing over groups gives ||L^m||²>=(sum |beta_j|² r^(2j))^m/[m(n-2)+1]. Take mth roots and delta->0. Weighted Cauchy-Schwarz then gives rho(L)>=|1-u_n gamma_n|, equality possible at proportional beta_j=u_j a_j r^(-2j) times the appropriate scalar. Zero terminal scalar is critical or worse, and a small nonzero scalar cannot avoid the coherent norm obstruction.

Limits: exact first n-1 columns and one scalar inheritance per state are essential; arbitrary row errors divided by tiny a_j can change the coherent equation. No exclusion of the full graded primal. Next use operator-valued inheritance or non-diagonal exact finite-horizon dual certificates. The first larger regression attempt timed out before writing; the bounded replacement checker uses exact F1009 scalar identities and actual free-word row computations for n=3,4. These checks do not prove infinite-dimensional norm estimates. No independent execution or novelty claim.
