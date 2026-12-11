# Commutators close to the identity: an exponent-two bound

Zach Sparks (falsIF.ai), 10 December 2026. Mathematical derivation developed with GPT-6.2; independent coordinator algebraic review and exact scalar checks with GPT-6.2. **Public, provisional analytical proof for review; not refereed, third-party verified, Lean-certified, or Governor-released.** Full claim-specific native falsIF.ai execution has not been obtained; native integration and formal certification remain in progress. No automated release or native validation of the complete claim is asserted. This note is an independently expressed derivation, not a redistribution of third-party source code.

## Theorem

For any infinite-dimensional complex Hilbert space H and integer n >= 3 there exist bounded operators D,X on H with

$$\|[D,X]-I\|\le 65n\,2^{-(n-1)},\qquad \|D\|\|X\|\le 50000 n^2.$$

Hence, for 0 < epsilon <= 1/2,

$$m_H(\varepsilon)\le 22050000\log^2(1/\varepsilon),\qquad C_{85}\le 2.$$

Here m_H and C_85 are as defined in [catalogue 85a](https://teorth.github.io/optimizationproblems/constants/85a.html). This is an upper bound, not the conjectured equality C_85=1.

## 1. Right inverse in a weighted norm

Choose isometries u,v on H with u*u=v*v=I, u*v=v*u=0 and uu*+vv*=I (adjoints denoted by stars). Such a pair exists by splitting an orthonormal basis into two equicardinal parts. Set h=1/(4n), a_i=1/2+ih for 1<=i<=n, and c_i=1-a_(i+1) for i<n; put c_n=0. For x=(x_2,...,x_n) set x_1=x_(n+1)=0. On tuples b=(b_1,...,b_n) define

$$ (Tb)_i=[v,b_i]+[u,b_{i-1}],\quad 2\le i\le n,\qquad
 (Lx)_i=-a_ix_iv^*-c_ix_{i+1}u^*. $$

Since a_i+c_(i-1)=1, expansion shows TL=I-E. Under the unitary H -> H direct sum H given by (v*,u*), the i-th operator E_i has block matrix

$$\begin{pmatrix}a_ix_i&c_ix_{i+1}\\a_{i-1}x_{i-1}&c_{i-1}x_i\end{pmatrix}.$$

Let d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i) for i<n. All d_i>=1 and the adjacent ratio is at most sqrt(3)<2. Use the norm ||z||_d=max_i d_i||z_i|| on either finite tuple space; this is complete. In the weighted coordinates the four block norms in row i are bounded by ||x||_d times a_i, sqrt(a_i c_i), sqrt(a_(i-1)c_(i-1)), c_(i-1) respectively (omit the zero boundary blocks). For a two-by-two operator matrix with block norms at most s_j M the operator norm is at most M sqrt(sum_j s_j^2), by scalar Cauchy–Schwarz applied to the norms of the input components. In an interior row the squared sum is exactly

$$a_i^2+(1-a_i)^2+a_i(1-a_i-h)+(a_i-h)(1-a_i)=1-h.$$

At i=2,n it is no greater (the missing positive terms are dropped). Therefore ||E||_d <= sqrt(1-h) <= 1-1/(8n). For L, the orthogonal domain columns v*,u* give squared coefficient sum a_i^2+a_i c_i=a_i(1-h)<=1 for i<n; at n use a_n<=1. Thus ||L||_d<=1 and R=L(I-E)^(-1) is a right inverse of T of weighted norm at most 8n.

For the special source s with s_n=nI and all other entries zero, ||Rs||_d<=16n: at the last row the squared coefficient sum is 13/16-h/4 <= (15/16)^2; the ball ||x||_d<=16n is consequently invariant under x -> s+Ex, since n+(15/16)16n=16n and all other rows contract. Iteration from zero converges by the contraction estimate, then apply L.

## 2. Nonlinear system

Set b_(n+1)=0 and N_i(b)=-i b_(i+1)-b_i[u,b_n]. On the ball of weighted radius M, using the adjacent ratios <=2 and d_n=1,

$$\|N(b)\|_d\le 2nM+2M^2,\qquad
\|N(b)-N(c)\|_d\le(2n+4M)\|b-c\|_d.$$

The latter follows by adding and subtracting c_i[u,b_n] and using ||[u,z]||<=2||z||. Choose M=32n, delta=1/(4096 n^2). Then b -> Rs+delta R N(b) maps the ball into itself, with norm bound (16+8*2112/4096)n <32n, and Lipschitz constant <=8*130/4096<1. Banach's fixed point theorem gives b satisfying Tb=s+delta N(b) on every row 2 through n. Also max_i ||b_i||<=32n since d_i>=1. No bound on the total distortion of the weights is required.

## 3. Operator matrices and scaling

On H^n let J be the lower shift with identity blocks, J_u the lower shift with blocks u, V the diagonal with blocks v, U the upper shift U_(i,i+1)=iI. Denote by C_b the matrix with last column b and all other columns zero. Write C_(bu) for the last column b_i u. Put

$$X_0=J+\delta C_b,\quad D_0=\delta^{-1}(J_u+V)+U+C_{bu}.$$

The commutator is I+C_r where, setting b_0=b_(n+1)=0,

$$r_i=[v,b_i]+[u,b_{i-1}]+\delta i b_{i+1}+\delta b_i[u,b_n]-nI\,1_{i=n}.$$

Indeed [J_u+V,J]=0; [U,J]=I-nE_nn; the penultimate-column terms in [J_u,C_b]+[C_(bu),J] cancel, leaving [u,b_(i-1)] in the last column; [V,C_b], [U,C_b] and [C_(bu),C_b] give the other terms displayed. The fixed-point equation makes r_i=0 for i>=2, while ||r_1||<=2M+delta M+2delta M^2<=65n.

Let S=diag(2^(-(n-i))I) and take D'=2SD_0S^(-1), X'=(1/2)SX_0S^(-1). Lower shifts scale by 2 under similarity, the upper shift by 1/2, and the diagonal is unchanged. Last columns acquire factors 2^(-(n-i)), whose sum is less than 2. Thus ||X'||<=1+delta M<=2, ||D'||<=6delta^(-1)+n+4M. The product is at most 49152n^2+258n<=50000n^2 for n>=3. The only error block, (1,n), has norm <=65n 2^(-(n-1)). Identify H^n unitarily with H using an orthonormal basis. This is valid also for nonseparable infinite-dimensional H.

For k=ceil(log_2(1/epsilon))>=1 choose n=2k+10. The inequality 65(2k+10)<=2^(k+9) follows by induction from 780<=1024, since the left increases by 130 and the right doubles. This yields the desired error <=2^(-k)<=epsilon. With natural logarithm L=log(1/epsilon)>=log 2, n<=2L/log 2+12<=14L/log 2<21L using log 2>2/3. Thus the claimed product bound follows from 50000*21^2=22050000. Taking the catalogue limsup gives C_85<=2.

## 4. Reproduction and review boundary

The argument is analytical and has no numerical witness, external data or unproved construction premise. For supplementary finite exact checks, run the following original Python 3 code (not a substitute for the proof):

~~~python
checks = bad = 0
for n in range(3, 501):
    den = 4*n
    for i in range(2, n+1):
        a, c = 2*n+i, den-(2*n+i)
        v = a*a+c*c+(a*(c-1) if i<n else 0)+((a-1)*c if i>2 else 0)
        assert v <= den*(den-1)
        if 2<i<n:
            assert v == den*(den-1)
            assert a*a+c*c+2*a*c > den*(den-1)
            bad += 1
        checks += 1
    assert 49152*n*n+258*n <= 50000*n*n
    checks += 1
for k in range(1,513):
    assert 65*(2*k+10) <= 2**(k+9)
    checks += 1
print(checks,bad)  # 125759 123753
~~~

An equivalent independently implemented arbitrary-precision integer check returned these counts on December 10. The constant-weight control fails the strict contraction estimate, as expected. The finite checks do not certify the operator identities; these are justified by the universal derivations above. External mathematical review and source-matched native/Lean certification of the complete theorem are pending.

## Prior work

The nonlinear system and matrix template are inherited from Terence Tao, *Commutators close to the identity*, J. Operator Theory 82 (2019), 369–382 ([arXiv:1805.11131](https://arxiv.org/abs/1805.11131)); see also Krishna–Johnson ([arXiv:2104.02035](https://arxiv.org/abs/2104.02035)). The closest previously identified bounds are Boris Bilich's [exponent four](https://bilichboris.github.io/blog/2026/gpt-5-6-sol-improved-tao-bound/) and Jacob's [provisional exponent three](https://github.com/Jac0xb/c85a-norm-bound-lean/tree/7c12274da164abad86083eacdfd0a8f87063189d). The refinement here is the row-dependent lift with adjacent-weight balancing and the weighted boundary-source invariant ball. As of the December 10 catalogue check no stronger same-scope public claim was identified; this is not a guarantee of global priority. Popa's lower exponent one remains open as an upper-bound target.
