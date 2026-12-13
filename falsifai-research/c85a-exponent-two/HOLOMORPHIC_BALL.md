# Strict invariant balls and a sharper exponent-two coefficient

Zach Sparks (falsIF.ai), December 13, 2026. Derived with GPT-6.2. Public provisional analytical companion to the existing catalogue 2* (PR 681). Same exponent, not an additional catalogue record, independent external verification, full native falsIF.ai validation, Lean certification or Governor release.

## Result

For every infinite-dimensional complex Hilbert space H and every nonzero unital complex C*-algebra A with properly infinite unit, with the original definition of m, we obtain

    m_H(eps) <= 30381 log^2(1/eps),
    m_A(eps) <= 38450 log^2(1/eps),     0<eps<=1/2,
    limsup_(eps->0+) m_H(eps)/log^2(1/eps) <= C <190,
    limsup_(eps->0+) m_A(eps)/log^2(1/eps) <= C <190,

where C=(93/2)(21/10)sqrt(1+(21/10)^2)/(log(21/10)+A0)^2 and A0=int_0^1 atanh(13x/20) dx. This improves the earlier provisional constants 52695, 66692 and asymptotic bound 405, not the exponent or its lower bound.

## 1. Strict ball instead of norm-Lipschitz contraction

Use the exact operator identities and nonexhaustive-isometry convention from [WEIGHTED_RESIDUAL.md](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md). In a nonzero unital complex C*-algebra B with orthogonal isometries u,v, fix n>=3, k=13/40, h=k/n, a_i=1/2+ih, beta_i=1-a_i, c_i=beta_(i+1) for i<n and c_n=0. Set z_1=z_(n+1)=0; p_i=-a_i z_i v* -c_i z_(i+1)u*. With W eta=(v*eta,u*eta), WW*=I in a faithful unital representation, and

    (Tp)_i=z_i-E_i(z), E_i=W* [[a_i z_i,c_i z_(i+1)],
                               [a_(i-1) z_(i-1),beta_i z_i]] W
    (Tp)_i=[v,p_i]+[u,p_(i-1)]   (2<=i<=n).

This follows by expanding the products and using u*v=v*u=0. No assumption uu*+vv*=1. Set d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i) for 2<=i<n, weighted tuple norm max d_i||z_i||. This is a complex Banach space. Put A=33/40, B0=7/40. The squared Frobenius comparison of the four weighted block norms in an interior row is

    a_i^2+beta_i^2+a_i c_i+a_(i-1) beta_i=1-h.

Boundaries omit positive terms. At n it is at most 1-A B0=(37/40)^2. Hence nonterminal row E norm <=1-h/2 and terminal <=37/40. Weighted p_i row norm for i>=2 is <=sqrt(a_i^2+a_i c_i)<=sqrt(A), with the terminal using a_n alone. The adjacent weight ratio <=sqrt(A/B0), and c_i d_i/d_(i+1)=sqrt(a_i c_i)<=1/2. As p_n u=0 and p_i u=-c_i z_(i+1), the ordered nonlinear map is

    N_i=-(i/n)p_(i+1)-p_i u p_n, N_n=0.

On the ball of weighted radius M=67/5, the linear term is bounded by (A/sqrt(B0)) M < 2M (since A^2<4B0), and the quadratic by (A/2)M^2. Take K=93/2, delta=1/(K n^2), lambda=n delta, s_n=1, s_i=0 otherwise. Define F(z)=s+E(z)+lambda N(z). The exact nonterminal relative margin is at least

    [k/2-(2+A M/2)/K]/n = 23/(37200 n) > 1/(2000 n).

The terminal absolute margin M(1-37/40)-1=1/200 exceeds M/(2000n) for n>=3. Thus the entire CLOSED ball maps into radius (1-eta)M, eta=1/(2000n). We do not assert ordinary norm contraction for this larger delta.

## 2. Elementary constructive existence lemma

For any complex Banach space and continuous polynomial F of degree at most two mapping its closed radius-M ball into radius (1-eta)M, eta>0, define P_0(t)=0, P_(l+1)(t)=t F(P_l(t)), vector-valued polynomials in a complex scalar t. Choose R=1+eta/2; R(1-eta)<1. Induction gives ||P_l(t)||<=M for |t|<=R. The difference P_(l+1)-P_l is divisible by t^(l+1): for l=0 it has the factor t; the induction follows because a polynomial of degree <=2 is a constant plus a bounded linear map plus a bounded bilinear map evaluated twice, and differences of its values each contain a difference of inputs. Thus G_l(t)=(P_(l+1)(t)-P_l(t))/t^(l+1) is polynomial and ||G_l(t)||<=2M/R^(l+1) on |t|=R. The same bound holds at t=1 by applying scalar maximum modulus to every norm-one functional and Hahn-Banach. Consequently P_l(1) is norm Cauchy, with a geometric tail, and its limit z lies in the closed ball and satisfies z=F(z) by continuity. This directly proves existence for the actual ordered noncommutative polynomial map, not just for scalar or finite matrices. The general strict-interior holomorphic fixed point principle is classical (Earle-Hamilton); the elementary polynomial argument above is included so that no unstated theorem hypotheses are needed. See Lawrence A. Harris, Fixed Points of Holomorphic Mappings for Domains in Banach Spaces, https://www.ms.uky.edu/~larry/paper.dir/fixed_pt.pdf for related background.

Set b_i=n p_i. Then Tb=s*n+n lambda N; equivalently the full nonlinear equations [v,b_i]+[u,b_(i-1)]+delta i b_(i+1)+delta b_i[u,b_n]=n*1_(i=n) hold for every i>=2.

## 3. Exact matrix transfer

Use Tao's inherited J,J_u,V,U,C_b,C_(bu) matrix template from the pinned earlier proof, X_0=J+delta C_b and D_0=delta^(-1)(J_u+V)+U+C_(bu). Direct multiplication gives [D_0,X_0]=I+C_r, where r_i is the left-hand side of the preceding nonlinear equations minus its right-hand side. All r_i vanish for i>=2. As ||b_1||<=Mn/(2d_2), ||b_2||<=Mn/d_2, ||b_n||<=AMn, b_n u=0,

    ||r_1|| <= (Mn+M/(K n)+A M^2/(2K))/d_2 <=14n/d_2.

The last inequality follows by dividing by n and checking n=3, since the remaining terms decrease. For q>1 set S=diag(q^(i-n)1), D_q=q S D_0 S^(-1), X_q=q^(-1) S X_0 S^(-1). The lower shift scales by q and the last column by q^(i-n). The weighted row estimates imply the unweighted bound ||b_i||<=Mn for every i, including i=1. Summing the geometric column factors, using J_u* V=0, gives

    error <=14n q^(-(n-1))/d_2,
    ||X_q||<=1+M/(K n(q-1)),
    ||D_q||<=K q sqrt(q^2+1)n^2+[1+M q^2/(q-1)]n.

At q=2, 2sqrt(5)<9/2; the product is <=(9K/2)n^2+(1+17M/2)n+(1+4M)M/K <=226n^2 for n>=7 (divide by n^2 and check n=7).

The exact weight has log d_2 >= sum_(i=2)^(n-1) atanh(2ki/n) >= k(n-1)-2k/n >=k(n-2). Since log(4/3)<=1/3-1/18+1/81<k, error at q=2 is <=(56/3)n(3/8)^(n-1). At n=7 this is 11907/32768<1/2; the ratio for the next n is <=(3/8)(8/7)<1/2. Hence n=ceil(log_2(1/eps))+6, and n+1 as well, yield error <=eps. Writing L=log(1/eps)>=log 2>69/100, we have n<=800L/69, n+1<=900L/69. The claimed all-eps constants follow by exact rational comparison.

For asymptotics put g(x)=atanh(2kx), A0=int_0^1 g(x) dx. The increasing-function Riemann bound yields log d_2 >= n A0-2g(1) (omit i=0,1), exp(2g(1))=33/7. Therefore error <=66qn exp[-(log q+A0)n]. Set n=ceil((L+2log(L+1))/(log q+A0)); both sizes meet eps for sufficiently large L. The leading normalized product coefficient is <=Kq sqrt(q^2+1)/(log q+A0)^2. At q=21/10, the first ten positive terms of log q=2 sum_(j>=0)((q-1)/(q+1))^(2j+1)/(2j+1) plus the integrated atanh series A0 yield log q+A0>1094/1000. Also sqrt(q^2+1)<2326/1000. The resulting rational upper bound is strictly less than 190. No numerical minimizer is needed.

## 4. Arbitrary-dimensional and properly infinite transfer

For every infinite-dimensional complex H use an orthonormal basis partition to identify H^n with H and obtain orthogonal isometries. This includes nonseparable H. For properly infinite A use the independently checkable unital embedding M_n(q0 A q0) direct_sum M_(n+1)(A) -> A constructed in Section 4 of the pinned [WEIGHTED_RESIDUAL.md](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md). Its two summands have orthogonal isometries, and the proof here works without exhaustive ranges. Reciprocal rescaling equalizes the individual norms in each nonzero pair, so their direct-sum product equals the maximum of the two products; the unital isometric embedding preserves the maximum residual. This is why the n+1 estimate is used for A. No finite-dimensional model is substituted for B(H).

## 5. Reproduction and limitations

Run the following original Python 3 checker. It verifies the scalar norm-envelope inequalities, including intentionally failed stronger sufficient conditions; the analytic proof, not sampled checks, gives universal quantifiers. Expected result: 124749 row checks, 13 scalar inequality groups, 3 negative controls. Local exact run completed December 13, 2026.

```python
from fractions import Fraction as F
k,A,B,M,K=F(13,40),F(33,40),F(7,40),F(67,5),F(93,2)
q,r=F(21,10),F(37,40)
checks=0
for n in range(3,501):
    den=40*n
    for i in range(2,n+1):
        a=20*n+13*i; b=den-a; c=b-13 if i<n else 0
        value=a*a+b*b+(a*c if i<n else 0)+((a-13)*b if i>2 else 0)
        assert value<=den*(den-13)
        if 2<i<n: assert value==den*(den-13)
        if i==n: assert 1600*value<=1369*den*den
        assert a*a+a*c<=den*den
        if i<n:
            assert 4*a*c<=den*den
            assert 7*a<=33*c
        checks+=1
assert 1-A*B==r*r and A*A<4*B
assert k/2-(2+A*M/2)/K==F(23,37200)>F(1,2000)
assert M*(1-r)-1==F(1,200)>M/F(6000)
assert M+M/(9*K)+A*M*M/(6*K)<14
assert F(1,3)-F(1,18)+F(1,81)<k
assert F(56,3)*7*F(3,8)**6<F(1,2)
assert F(3,8)*F(8,7)<F(1,2)
assert F(9,2)*K+(1+F(17,2)*M)/7+(1+4*M)*M/(49*K)<226
assert 226*F(800,69)**2<30381 and 226*F(900,69)**2<38450
assert sum(2*F(1,3)**(2*j+1)/(2*j+1) for j in range(3))>F(69,100)
z=(q-1)/(q+1); t=2*k
lo=sum(2*z**(2*j+1)/(2*j+1)+t**(2*j+1)/((2*j+1)*(2*j+2)) for j in range(10))
assert lo>F(1094,1000)
assert q*q+1<F(2326,1000)**2
assert K*q*F(2326,1000)/F(1094,1000)**2<190
assert k/2-(2+A*M/2)/46<0
assert F(40,3)*(1-r)-1==0
assert K*q*F(2326,1000)/F(1094,1000)**2>189
print('row checks:',checks,'; scalar inequality groups: 13; negative controls: 3')
```

Inherited: Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131; Krishna–Johnson, https://arxiv.org/abs/2104.02035; credit Bilich and Jacob as listed in https://teorth.github.io/optimizationproblems/constants/85a.html. Catalogue checked December 13, 2026: lower 1, established upper 4, Jacob 3*, Sparks 2*, PR 681 merged December 11. Targeted Feng search did not identify a stronger same-scope claim; not an exhaustive literature/priority finding. This is an improved quantitative companion within the already listed exponent, not a new catalogue entry or a request to remove the asterisk. No third-party data redistributed. Source-specific independent native admission, full theorem execution and kernel certification remain pending. Local checks are not a native receipt.
