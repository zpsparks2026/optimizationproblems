# A rank-independent pentagon-neighborhood exclusion for five-dimensional kissing configurations

Zach Sparks (falsIF.ai). Frozen result: December 8, 2026. Public research note: December 21, 2026 UTC. GPT-6.2 assisted derivation and exact arithmetic; Claude independently re-derived the original argument and replayed the rational margins, and observed that the regular pair design does not require an adjacency hypothesis. This is a conventional mathematical proof of a **restricted** theorem, not an unrestricted kissing-number record, a refereed publication, or a full Lean/kernel certificate. Fresh native falsIF.ai independent admission, execution and Governor disposition for this theorem are outstanding; no native verification or automatic release is asserted.

## Theorem
Let a set of unit vectors in R^5 have all distinct-point inner products at most 1/2. It cannot contain 18 distinct antipodal pairs and five further distinct points r_0,...,r_4 under either of these separate hypotheses:
1. For some regular unit pentagon p_0,...,p_4 in a two-dimensional linear plane, ||r_j-p_j|| <= 43/1000 for every j (after relabeling).
2. The 5-by-5 Gram matrix G of the r_j differs entrywise by at most 19/10000 from the regular pentagon Gram matrix G_* (after relabeling).

Neither statement assumes the five residual vectors are planar. Neither excludes all 41-point codes, or even all 41-point codes with 18 antipodal pairs.

## Proof

Write x_i for one representative of each of the 18 antipodal pairs. Both |x_i·x_k| for distinct i,k and |x_i·r_j| are at most 1/2.

Define g(t)=t²/4-t⁴, b=5/12, and the symmetric rank-four tensor
H_v = v^⊗4 - (1/9) sym_6(I⊗v⊗v) + (1/63) sym_3(I⊗I)
for unit v, where sym_6 and sym_3 are sums of all six distinct index placements of the first Kronecker delta and all three pairings of four indices, respectively. Contracting any pair of indices in the three terms before the scalar factors gives vv^T, 9vv^T+I, and 7I. Thus H_v is traceless. In the Euclidean tensor inner product this implies
<H_v,H_w>=<H_v,w^⊗4>=(v·w)^4-(2/3)(v·w)^2+1/21.
Indeed every trace term of H_w vanishes upon contraction with H_v. Consequently h(t)=b t²+<H_v,H_w>=1/21-g(t).

For any 20 unit vectors, F=sum vv^T and K_20=sum H_v, expanding squares gives
b||F-4I||_F²+||K_20||²+sum_{v≠w} g(v·w)=5/7,
where the sum is over ordered positions. The constant is 20h(1)+380/21-80b. This identity does not require absolute inner-product constraints.

Apply it to the 18 representatives together with each of the five adjacent pairs (r_j,r_{j+1}) in cyclic order. Average the identities. Set M=sum_i x_ix_i^T+(2/5)sum_j r_jr_j^T and K=sum_i H_{x_i}+(2/5)sum_j H_{r_j}. The mean-plus-variance identity for the combined feature (sqrt(b) vv^T,H_v) gives, after dropping only the nonnegative g terms involving the representatives,
5/7 >= B(G)+b||M-4I||_F²+||K||²,               (1)
where B(G)=9/10+(8/25)sum_{j<k} g(G_jk).
For clarity, the residual feature variance plus averaged residual ordered-pair penalties is
2h(1)+(2/5)sum_edges(h+g) -(4/25)sum_{j,k}h(G_jk).
Using h+g=1/21, this equals B(G). Hence adjacency need not satisfy |r_j·r_{j+1}|<=1/2.

Let P be any orthogonal rank-two projector, p(v)=v^TPv, and J the mean of H_u over unit u in ran(P). Elementary circle moments give E[(u·v)^2]=p/2 and E[(u·v)^4]=3p²/8. Thus <J,H_v>=f(p)=3p²/8-p/3+1/21 and ||J||²=f(1)=5/56. Convexity gives f(p)<=5/56 on [0,1].

If p(x_i)<=T<=1/3 for all i, write z=sum_i p(x_i). Then 0<=z<=18T<=6, tr M=20 and tr(PM)<=z+2. For the traceless matrix M-4I, Cauchy-Schwarz on its 2- and 3-dimensional diagonal blocks implies ||M-4I||_F² >= (5/6)(6-z)². Also p(x_i)^2<=Tp(x_i), so
<J,K> <= u+cz, with u=29/28 and c=3T/8-1/3.
Cauchy-Schwarz gives ||K||² >= (56/5) min(u+cz,0)^2. Therefore
5/7 >= B(G)+L(T),                            (2)
where L(T)=min_{0<=z<=18T} [a(6-z)^2+d min(u+cz,0)^2], a=25/72 and d=56/5.
For the two T values below, z_0=-u/c and z_*=(6a-dcu)/(a+dc²) obey 0<=z_0<=z_*<=18T<=6 and u+cz_*<0. The first branch is decreasing up to z_0 and the second convex quadratic is minimized at z_*. Hence L(T)=a(6-z_*)²+d(u+cz_*)². These inequalities and both numeric margins are exact rational checks in the appendix.

### Spectral tangent bound

Let G_* have entries cos(2π(j-k)/5), and C_3 have entries cos(6π(j-k)/5). Let Q=(2/5)G_*, Q_3=(2/5)C_3, and U the all-ones 5-by-5 matrix. The elementary finite geometric-series identity for fifth roots of unity shows Q,Q_3,U/5 are mutually orthogonal projectors summing to I. Put D_jk=g'((G_*)_jk). Since 4cos³θ=3cosθ+cos3θ,
D=-(5/2)G_*-C_3,
D+(25/4)I=(15/4)Q_3+(25/4)U/5 >=0,
and the latter annihilates G_*. Every actual Gram matrix G is PSD with diagonal 1, so tr D(G-G_*)>=0. This proves that the entire first-order unordered off-diagonal Taylor contribution is nonnegative, regardless of rank.

The exact scalar remainder is
g(y)-g(x)-g'(x)(y-x)=(y-x)^2(1/4-3x²-2xy-y²).
If |x|<=m and |y-x|<=e, this is >=-C_m(e)e² with C_m(e)=3m²+2m(m+e)+(m+e)²-1/4 for the m used here. The five adjacent and five nonadjacent ideal inner products are (sqrt(5)-1)/4 and -(sqrt(5)+1)/4, with magnitudes below .31 and .81. Their g sum is -5/4, by direct substitution in Q(sqrt(5)); hence B(G_*)=1/2. Combining the tangent and remainder,
B(G)>=1/2-E(e), E(e)=(8/5)[C_.31(e)+C_.81(e)]e².   (3)

### Vector neighborhood

Assume ||r_j-p_j||<=s=43/1000, so e=2s by the triangle inequality on inner products. Let P project onto the ideal pentagon plane. The five unoriented ideal lines are equally spaced by π/5, so for each unit x some |x·p_j|>=cos(π/10)sqrt(p(x)), where cos(π/10)>951/1000 (square both sides and use sqrt(5)>2.236).

If |x·r_j|<=1/2 and t=p_j·r_j>=1-s²/2>1/2, decompose p_j=t r_j+w with ||w||=sqrt(1-t²)<=s. Then |x·p_j|<=t u_x+sqrt(1-t²)sqrt(1-u_x²), u_x=|x·r_j|. This function of u_x is nondecreasing on [0,1/2] since u_x<=t (differentiate, or use the angle formula). Thus |x·p_j|<=1/2+(867/1000)s, since 867/1000>sqrt(3)/2.
Choose T=3207/10000. The exact positive difference
(951/1000)^2 T-(1/2+(867/1000)s)^2 =1370527739/10^12
forces p(x_i)<T for each representative.
Equations (2) and (3) now give a contradiction, because
L(T)-3/14-E(2s)=243117645719280649/200553055878906250000>0.
This proves the first assertion.

### Gram neighborhood without alignment

Assume e=19/10000 and |G-G_*|<=e entrywise. Use an ideal 2-by-5 matrix P_* with columns p_j, and actual 5-by-5 matrix R with columns r_j. Put Delta=G-G_*, A=(2/5)RP_*^T. Then P_*P_*^T=(5/2)I, Q=(2/5)P_*^TP_*, and ||Delta||_op<=4e (row sums and symmetry).
For H=A^TA, ||H-I||_op<=8e/5, so ell=1-8e/5>0 and A has rank two. Let P project onto ran(A).

Set d_j=(I-Q)e_j (e_j the coordinate unit vector) and v_j=R d_j=r_j-Ap_j. Since Q is a projector and has diagonal 2/5, ||d_j||²=3/5. Direct substitution of the pentagon entries gives ||d_j||_1=(3+2sqrt(5))/5<3/2. Since G_* d_j=0 and Delta has zero diagonal, ||v_j||²=d_j^T Delta d_j<=e(||d_j||_1²-||d_j||²)<=(33/20)e. Similarly ||A^Tv_j||=||(2/5)P_*Delta d_j||<2e, using ||P_*||=sqrt(5/2), ||d_j||=sqrt(3/5) and ||Delta||<=4e. Thus ||Pv_j||<=2e/sqrt(ell), by the least singular value of A restricted to its range.

For unit x put q=||Px||². Since ||A^Tx||>=sqrt(ell)sqrt(q), choose the closest ideal line to A^Tx. Splitting v_j into parallel and perpendicular components gives
|x·r_j| >= [(951/1000)sqrt(ell)-2e/sqrt(ell)]sqrt(q)-sqrt(33e/20)sqrt(1-q).
The bracket is positive; the right-hand side is nondecreasing in q. At T=16663/50000 it exceeds 1/2 by more than 0.0002485, using the directed rational square-root bounds in the appendix. Thus every p(x_i)<T.
Again (2) and (3) contradict each other: L(T)-3/14-E(e)>0.0002738 by exact rational computation. This proves the second assertion. QED.

## Exact arithmetic appendix

Save the following as check.py and run Python 3 (standard library only). The analytic proof above establishes the universal geometric transfer; the code checks only constants and branch conditions, not a sampled approximation to the geometry.

```python
from fractions import Fraction as F
from math import isqrt
def sqrt_bounds(x,scale=10**18):
    k=isqrt(x.numerator*scale**2//x.denominator)
    l,u=F(k,scale),F(k+1,scale)
    assert l*l<=x<u*u
    return l,u
def L(T):
    a,d,u=F(25,72),F(56,5),F(29,28)
    c=3*T/8-F(1,3)
    z0=-u/c
    z=(6*a-d*c*u)/(a+d*c*c)
    assert c<0 and 0<=z0<=z<=18*T<=6 and u+c*z<0
    val=a*(6-z)**2+d*(u+c*z)**2
    assert val<=a*(6-z0)**2
    return val
def E(e):
    def C(m): return 3*m*m+2*m*(m+e)+(m+e)**2-F(1,4)
    return F(8,5)*(C(F(31,100))+C(F(81,100)))*e*e
def vector(s,T):
    return F(951,1000)**2*T-(F(1,2)+F(867,1000)*s)**2,L(T)-F(3,14)-E(2*s)
def gram(e,T):
    l,_=sqrt_bounds(1-F(8,5)*e)
    q,_=sqrt_bounds(T)
    _,w=sqrt_bounds(F(33,20)*e*(1-T))
    A=F(951,1000)*l-2*e/l
    assert A>0
    return A*q-w-F(1,2),L(T)-F(3,14)-E(e)
assert F(2236,1000)**2<5<F(224,100)**2
assert F(951,1000)**2<(5+F(2236,1000))/8
assert F(867,1000)**2>F(3,4)
assert 20*(F(1,21)+F(3,4))+F(380,21)-80*F(5,12)==F(5,7)
V=vector(F(43,1000),F(3207,10000))
G=gram(F(19,10000),F(16663,50000))
assert V==(F(1370527739,10**12),F(243117645719280649,200553055878906250000))
assert min(V)>0 and G[0]>F(2485,10**7) and G[1]>F(2738,10**7)
assert max(vector(F(45,1000),F(32,100)))<0
assert gram(F(2,1000),F(16663,50000))[0]<0
print(V,G)
```

The wider-radius controls fail the sufficient inequalities; they are not counterexamples to the theorem.

## Context and limitations

- T. Tao's catalogue (https://teorth.github.io/optimizationproblems/constants/29a.html) lists 40–44. T. S. Tomar, *The kissing numbers in dimensions five, six and seven are at most 43, 76 and 132*, https://www.mefyi.com/papers/kissing-numbers-five-seven/ and https://doi.org/10.5281/zenodo.23638108, reports an exact unrestricted upper certificate of 43. No unrestricted improvement is claimed here.
- U. Nyam-Osor, *A formally verified three-point bound: a kissing configuration in dimension five with at least 43 points has at most five antipodal pairs*, https://aixiv.online/abs/2611.01607 and https://doi.org/10.5281/zenodo.24286088, gives related antipodal structural bounds. Its November 20 updated supplement (https://zenodo.org/records/24383942) was identified in the original internal review as containing a related pentagon result; the exact comparator could not be independently retrieved at this release. We therefore assert no radius record, priority or novelty. See also Alec Kriebel's related five-cycle and antipodal analysis https://aleckriebel.github.io/Math/research/kissing-number-5/.
- H. Cohn and S. Rajagopal, *Variations on Five-Dimensional Sphere Packings*, https://doi.org/10.1007/s00454-026-00841-x, explain noncongruent 40-point configurations; a generic symmetry assumption would be invalid.
- The proof and small arithmetic appendix are original research-note material; no external certificate files, data archives or code have been copied. Native execution and formal certification remain separate obligations. The note is public for review, not a catalogue submission or independently accepted theorem.