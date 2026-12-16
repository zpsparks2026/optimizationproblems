# Companion-symbol transfer, logarithmic endpoint criterion, and a rational connection obstruction

Zach Sparks (falsIF.ai), 2026-12-16. Mathematical derivation and deterministic exact algebra checks with GPT-6.2. Amendment C scoped analytical note: no new catalogue bound, independent verification, native execution, Lean certification or Governor release. Continues the [full selfadjoint dual and mixing analysis](https://github.com/zpsparks2026/optimizationproblems/tree/ba631897fee2eafb36442470e4887dec7f56d332/falsifai-research/c85a-exponent-two/full-selfadjoint-dual). No novelty claim. The two-scale construction below is conditional; its second condition is actually impossible for the specific pure geometric model in Section 5.

## 1. Definitions and exact companion similarities

Let H0 be a complex Hilbert space carrying countably many orthogonal isometries U_j, and let 0<c_j<=4^(-j). Put C_j=c_j U_j. On K=direct sum_(j>=1) H0 let V_j embed the j-th block, J V_j=V_(j+1), and define the bounded infinite companion
G=J+sum_(j>=1) V_1 C_j V_j*.
Let P_n project onto the first n blocks and let G_n=P_n G P_n - V_1 C_n V_n*; its last column is zero. All finite compressions are regarded as operators on their own spaces. This includes the fast rational profile of the previous note, c_j=a_j p_j. For any such c_j set p_1=1, p_(j+1)^2=p_j^2-c_j^2, a_j=c_j/p_j, s_j=p_(j+1)/p_j. Since sum c_j^2<=1/15, p_j>=sqrt(14/15)>24/25. The partial isometry F_n has first-row entries a_j U_j and successor entries s_j I for j<n, zero last column, F_n* F_n=P_(n-1), ||F_n||=1. For S_n=diag(p_j I) one has G_n=S_n^(-1) F_n S_n and ||S_n||||S_n^(-1)||<25/24. This is a uniform similarity, not a finite-dimensional approximation of B(H0).

Write z for the lower-shift symbol; define the exterior functions and upper triangular Toeplitz operators
h(z)=I-sum_(j>=1) C_j z^(-j),  w(z)=h(z)^(-1)=sum_(j>=0) w_j z^(-j),
H=I-sum_(j>=1) C_j (J*)^j,  W=H^(-1).
Coefficient operators act identically on each block. The series converge absolutely on |z|=1, with sum c_j<=1/3, ||H||<=4/3, ||W||<=3/2, sum ||w_j||<=3/2. Both symbol series converge on 1/2<|z|<1 as well, by the geometric majorant. The convolution recurrence for w_j holds with multiplication in the indicated order on either side of h.

Exactly G W=W J. Indeed the j-th column of W has blocks w_(j-i) for i<=j and zero below, w_0=I. The lower rows of G W shift that column; the first row is sum_(k=1)^j C_k w_(j-k)=w_j. Thus G is uniformly similar to an ordinary unilateral shift. W and W^(-1) preserve finite block support.

There is also an exact finite similarity. W_n=P_n W P_n has inverse P_n H P_n (upper triangular truncation). Then
W_n^(-1) G_n W_n=J_n+sum_(i=2)^n V_i C_(n+1-i) V_n*.       (1)
For j<n use the infinite column identity. For the last column, G_n W_n V_n=P_n W V_(n+1)-V_1 C_n. Apply W_n^(-1): the missing V_(n+1) component in H W V_(n+1) contributes C_(n+1-i) in row i, and the subtracted V_1 C_n cancels row 1. Thus the finite source is precisely a reversed feedback last column, with the same uniform similarity constant <=2. No commuting assumption on the C_j is used.

## 2. Laurent transfer for every bounded analytic coefficient

For a bounded operator-valued analytic function b(z)=sum_(k>=0) b_k z^k on the open unit disc, let B be its lower triangular Toeplitz operator, B_ij=b_(i-j) for i>=j. Its norm is <=M=sup_(|z|<1)||b(z)||. This follows by Parseval on each radius applied to b(z) times a vector polynomial and passage to radius 1; finite vectors are dense. Conversely a bounded lower triangular Toeplitz operator determines such an analytic function with M<=||B||, by testing B* against geometric eigenvectors of J* (or the same Hardy-space multiplier identity). The analytic series converges in operator norm at every interior point. Define
T(b)=W B H,  ell(z)=w(z)b(z)h(z)=sum_(k in Z) ell_k z^k.
T(b) commutes with G and ||T(b)||<=2M. Every bounded operator commuting with G is of this form: H T W commutes with J, whose block equations give exactly the lower triangular Toeplitz form.

No operator-norm boundary values of b on the circle are required. The bilateral Laurent extension of B on direct sum_(j in Z) H0 is bounded by ||B||: translate any finite vector and finite set of tested output coordinates into positive indices and use the unilateral bound. The bilateral extensions of W,H are absolutely summable with the bounds above. Their product has coefficients ell_k (the coefficient sums are absolutely convergent, and the Laurent series agrees on the stated annulus). Let L be its compression to positive indices. With P_+ the positive projection and P_- its complement, the only missing term between T(b) and L is P_+ W_bilateral B_bilateral P_- H_bilateral P_+, because P_+ W_bilateral P_-=0. Consequently, for every column j>=1,
|| (T(b)-L) V_j || <=(3/2) M sum_(k>=j)c_k <=2 M 4^(-j).      (2)
In particular the asymptotic block symbol of T(b) is exactly ell, with a uniform exponentially small column discrepancy even for noncommuting analytic coefficients and arbitrary offdiagonal structure. This is not a claim of compactness on the underlying infinite-dimensional Hilbert space.

## 3. Necessary leading symbol at any linear norm budget

Suppose on this fixed H0 and fixed profile there is a sequence n->infinity of D_n with ||D_n||<=C n and ||E_n||=||[D_n,G_n]-I||=eta_n->0. Extend D_n/n by zero to K. By weak operator compactness take a subnet with limit T, ||T||<=C. Since G_n and G_n* converge strongly to G and G*, [T,G]=0. The same conclusion for varying H0 and U_j can be obtained by taking an operator ultraproduct of every fixed block along a free ultrafilter on the sequence, using its uniformly bounded finite sections to define T and the limiting orthogonal isometries; no purity of an ultraproduct is implied. The fixed model suffices below.

Here is the exact finite algebra before any limit. Write b_i=(D_n)_(i,1), x_l=(D_n)_(1,l). For j<n,
D_(i,j+1)=(G_n D_n)_ij+delta_(i,j) I-c_j b_i U_j+E_ij.
For i>=j, iterate the lower-row identity:
D_ij=b_(i-j+1)-sum_(k=1)^(j-1)c_k b_(i-j+1+k) U_k
       +sum_(k=1)^(j-1) E_(i-j+1+k,k).                    (3)
For i<j put l=j-i+1>=2. Then
D_ij=x_l+(i-1)delta_(l,2) I
       -sum_(k=2)^i c_(l+k-2) b_k U_(l+k-2)
       +sum_(k=2)^i E_(k,l+k-2).                         (4)
The terminal identity is E_(i+1,n)=-D_(i,n)-delta_(i+1,n) I. Substitute i=n-l+1 into (4):
x_l=-(n-l+1)delta_(l,2) I+sum_(k=2)^(n-l+1)c_(l+k-2)b_k U_(l+k-2)
       -sum_(k=2)^(n-l+1)E_(k,l+k-2)-E_(n-l+2,n).       (5)
All residual terms are retained; their sum divided by n is bounded by eta_n. For fixed l, weak limits of the weighted sum follow from its uniform geometric tail, not from norm convergence of D_n/n. Set beta_i=T_(i,1), ||beta_i||<=C. Equations (4),(5) give, for every i<j,
T_ij=-delta_(j,i+1) I+sum_(k>i)c_(j-i+k-1) beta_k U_(j-i+k-1).    (6)
The sum has norm <=(4C/3)4^(-j), independently of i. Lower diagonals from (3) tend to gamma_r=beta_(r+1)-sum_(k>=1)c_k beta_(r+1+k) U_k for r=i-j>=0, with tail <=(4C/3)4^(-j).

By (2), since T=T(b_1) for some analytic b_1 with M_1<=2C, its negative Laurent coefficients must satisfy the exact necessary equation
                  w b_1 h = g_1 - z^(-1) I             (L)
for an analytic g_1 on the disc. The nonnegative coefficients of g_1 are bounded in norm by 2M_1, so the analytic series is well defined. This conclusion uses the full terminal residual and all early cross-supported coefficients; it is not a scalar-inheritance ansatz, a finite-horizon relaxation, or a claim that (L) is sufficient for finite witnesses.

## 4. Sufficient two-symbol criterion for the actual endpoint

Let U denote the unbounded weighted upper shift on finite block support, U V_j=(j-1)V_(j-1), with U V_1=0. Then [U,J]=I on that domain. The conjugate W U H=U+K_0, with K_0 bounded upper triangular Toeplitz and symbol
k_0(z)=-w'(z)h(z)=w(z)h'(z).                            (7)
Indeed [(J*)^k,U]=k(J*)^(k+1), and the series for the commutator converges absolutely; sum k c_k<=4/9 gives ||K_0||<= (3/2)(4/9)=2/3 via w h'. All these operators preserve finite support, and [U+K_0,G]=I there.

In addition to (L), suppose there is another bounded analytic coefficient b_0, norm M_0, satisfying
                  w b_0 h = g_0 - k_0                   (S)
for analytic g_0. Both equations are required as exact operator-valued Laurent equalities on 1/2<|z|<1. Define the actual finite witness
D_n=P_n ( n T(b_1)+T(b_0)+U+K_0 ) P_n,
M=n M_1+M_0.
Then ||D_n||<=n+2M. On finite support the uncompressed D has commutator I with G, because both T's commute. Let Q_n=I-P_n. Exact compression, including the removed feedback, gives
[D_n,G_n]-I_(P_n)= -P_n D V_(n+1) V_n*
                   +P_n G Q_n D P_n
                   -[D_n,V_1 C_n V_n*].                (8)
The upper part of column n+1 of nT(b_1)+T(b_0) cancels the entire column of U+K_0 by (L),(S), except for the exponentially small error in (2). In particular the sole U entry nI is canceled by the negative coefficient -n z^(-1) I, not just asymptotically. Thus the first term has norm <=2 M 4^(-(n+1)). For the second term, ||P_n G Q_n||<=sum_(j>n)c_j<=4^(-n)/3 and Q_n(U+K_0)P_n=0, so the bound is (2/3)M 4^(-n). The third has norm <=2(n+2M)4^(-n). Combining proves
||D_n||<=n+2M,  ||[D_n,G_n]-I|| <=(2n+6M)4^(-n).        (9)
This is a full operator-norm bound on all rows and columns, conditional only on the two analytic equations. Uniform similarity to F_n costs at most 25/24 in both norms. If (L),(S) held for fixed bounded b_1,b_0 on a separable infinite-dimensional H0, (9) would imply m_H(epsilon)=O(log(1/epsilon)) on every infinite-dimensional complex H by choosing n proportional to log(1/epsilon), and amplifying and identifying H0^n with H as appropriate. This would strengthen the exponent-only endpoint, but neither existence of b_1 nor joint solvability is asserted. The next section actually excludes this two-scale mechanism for a natural special profile.

## 5. Exact obstruction to the connection correction in a geometric pure model

Consider the special permitted c_j=t^j, 0<t<=1/4. Choose a Cuntz pair A,B on H0 with A pure, i.e. intersection_(m>=1) A^m H0={0}. Put U_j=A^(j-1) B. These are orthogonal isometries; the construction of F_n in Section 1 remains valid. This special model is not identical to the prior Pythagorean rational weights.

Put a=A*, b=B*, s=a+b; then aA=bB=I, aB=bA=0, AA*+BB*=I. By purity sum_(k>=0) A^k B B* a^k=I strongly. In the coefficient-adjoint convention (take adjoints of operator coefficients, leave the formal variable z unchanged), the exterior h becomes
H_a(z)=I-sum_(j>=1) t^j U_j* z^(-j)
      = (zI-t s)(zI-t a)^(-1)=S(z) R(z)^(-1).
This identity is valid on 1/2<|z|<1 and more generally on |z|>t where the right inverse of R exists. The coefficient-adjoint of (7) has the order reversed; the correction equation becomes an analytic connection equation.

**Obstruction.** For any scalar lambda, there are no operator-norm analytic f,g on the unit disc satisfying on that annulus
H_a f + H_a' = (g-lambda z^(-1)I) H_a.                   (10)
No uniform norm bound on f,g is assumed. In particular the derivative correction (S) is impossible (lambda=0). More generally no bounded commuting Toeplitz correction can cancel the combined exact upper symbol -lambda z^(-1) I-k_0(z), even with lambda-dependent coefficients. This does not imply a lower bound greater than linear for arbitrary finite-n D.

Proof: define T(z)=R^(-1) f R - R^(-1). Multiply (10) on the right by R, using H_a' R=I-S R^(-1), to obtain
R T=f R-I,    S T=(g-lambda z^(-1)I) S-I.               (11)
The Laurent series of T exists on the annulus. Write T_m for its coefficients. For m<=-1 the first equation gives T_(m-1)=t a T_m. The second gives T_(m-1)-t s T_m=0 for m<=-2 and =lambda t s for m=-1. Thus b T_-1=-lambda s and b a^k T_-1=0 for every k>=1. The strong orthogonal decomposition from purity implies T_-1=B b T_-1=-lambda B s; hence a T_-1=0 and every further negative coefficient vanishes. Therefore T=T_-1/z+T_+(z) with T_+ analytic on the disc.

From the constant and positive coefficients of the first equation of (11),
t(a T_0-f_0 a)=T_-1+I,   f_k=T_k-t a T_(k+1)+t f_(k+1) a  (k>=0).
Iteration of the latter is norm convergent: take a radius r with t<r<1, use Cauchy bounds of both analytic positive series and ||a||=1, and let the final remainder go to zero. Set X=sum_(k>=0) t^(k+1) T_k a^k, a bounded operator. Substituting the resulting expansion of f_0 into the constant equation gives exactly
[a,X]=t(a T_0-f_0 a)=I-lambda B s.
But [a,B-A]=-B a-(I-AA*)=-B(a+b)=-B s. Subtract lambda(B-A) from X: the bounded operators would satisfy [a,X-lambda(B-A)]=I, contradicting Wintner (or iterate [a,Y^k]=kY^(k-1) to get the standard factorial norm contradiction). This proves (10).

To check the connection to Section 4 explicitly, applying coefficient-adjoint to w b_0 h = g_0 - lambda z^(-1) I - k_0 gives H_a f H_a^(-1)=g-lambda_bar z^(-1) I-H_a' H_a^(-1), since k_0=-w' h. This is (10), with conjugated lambda immaterial. The derivative term is essential: omitting H_a' makes the constant equation [a,X]=-lambda B s, which is already a bounded commutator; at lambda=0 the zero functions satisfy that homogeneous equation. Thus this proof does not exclude (L) alone or non-Toeplitz n-dependent boundary corrections. The exact geometric coefficients and purity are essential hypotheses of the pole argument; neither may silently be transferred to the Pythagorean profile or to a nonpure limit representation.

## 6. Evidence and disposition

Run node check.js. It uses deterministic exact F1009 arithmetic with arbitrary noncommuting 2x2 blocks, not finite-dimensional Cuntz isometries. It verifies (3)-(5), both inverse orders of W_n, (1), the derivative commutator (7), the complete compression algebra (8) before imposing commutator identities, the missing-negative-index Laurent convolution in (2), and the positive-coefficient telescoping identity in Section 5. Two deliberate omissions (terminal residual and missing Laurent indices) are rejected in each case. Infinite-dimensional compactness, analytic convergence, purity and Wintner are justified analytically above, not by finite samples. results.json is the actual exact checker output. Also re-read C030 proof blob a519ff3530de769d84485ccd122347beb81db779: TL, weighted point-source invariant ball, 1040/4096 contraction, final-column identity and arbitrary-cardinal similarity reviewed without new gap; 124749 exact weighted scalar row checks rerun. Full operator kernel and independent review remain pending.

Catalogue rechecked 2026-12-16: [85a](https://teorth.github.io/optimizationproblems/constants/85a.html) lists C85<=2* (PR681 merged 2026-12-11), unstarred upper 4 and lower 1. [Roehrig PR803](https://github.com/teorth/optimizationproblems/pull/803) remains open; it claims exponent 1 by every fixed K, not O(log). Targeted Feng search found no same-scope result; not exhaustive. No new A-eligible universal improvement. This note supplies an exact conditional construction and a rigorous obstruction within a special model, not a record. Native source-specific independent admission, included authorized host and actual execution remain unconfirmed; no release claimed.

Next: do not iterate bounded exact connection correction in the pure geometric pencil model. For the actual Pythagorean profile investigate whether its nongeometric analytic tail changes the connection range, or construct genuinely n-dependent off-sibling corrections not assumed to have a bounded second-scale limit. Any approximate analytic route must control the full finite compression error in (8), including top feedback, and its norm budget. Continue source-matched C048/C039/C047/C030 certification independently, without duplicate dispatch.
