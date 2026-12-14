# Collatz G105 — conditional proof simplifications, 14 December 2026

Zach Sparks, falsIF.ai research campaign; mathematical derivations and exact local checks AI-assisted by ChatGPT (GPT-6.2). **Conditional research note. Not a verified record, not a proof of the Collatz conjecture, not a native falsIF.ai verification receipt, and not a Governor release.** Independent review and native admission are pending. No assertion that the complete physical and analytic source chain has been independently certified.

## 1. Elementary simplification of the Heegner-point route

Retain the elliptic curve E: y²=x(x-A²)(x-B²), A=1024, B=729, and the conductor-one Heegner construction over K=Q(sqrt(-191)) in the [frozen G105 argument](https://github.com/zpsparks2026/optimizationproblems/tree/e6f95f6d7e45ff3dd7ebbaab4396fd12b859eaf8/research-artifacts/falsifai-collatz-g105). Retain as premises the specified rational parametrization phi:X0(N)→E, N=24822480, phi(infinity)=O, with root number -1 and Manin factor at most 8, the CM trace relation and Gross–Zagier height identity with the normalization specified below, and the requisite positive L-value enclosures.

The Fricke involution w_N has eigenvalue +1 on the associated weight-two form. Therefore phi∘w_N−phi is a constant T in E(Q), with 2T=O. The CM conjugation/Fricke relation for the conductor-one trace P gives sigma(P)−P=h_K T (up to the choice of equivalent orientation; the sign is immaterial for 2-torsion). In particular this difference is 2-torsion. At 191 the roots of the Weierstrass cubic reduce to 0,79,177, all distinct, so E has good reduction. The quadratic field K is ramified at 191 and conjugation acts trivially on its residue field. Reduction of sigma(P)−P is consequently O. All nonzero 2-torsion points are rational and reduce to distinct finite points at 191, hence sigma(P)=P. This proves rationality of the specified trace without a rank theorem or a Kummer-descent enumeration. Non-torsion follows from the stipulated positive Gross–Zagier height.

For any non-torsion rational point of E, x>0. For v_p(x)<0, all three factors have the same valuation, so v_p(x) is even. For v_p(x)>0 at p not dividing AB, the other two factors are units, so again v_p(x) is even. Thus the positive rational square class of x belongs to {1,2,3,6}. At p=5 and 59, A²≡B² is a nonzero square modulo p. If v_p(x)=0, either x≡A² already or the equation y²≡x(x−A²)² forces the residue to be a square. For positive valuation, the leading unit of (x−A²)(x−B²) is a square. For negative valuation, the two factors after removing x² have unit residue 1. Hence the square class of x is a quadratic residue at both primes. Of {1,2,3,6}, the admissible classes are {1,6} at 5 and {1,3} at 59. Their intersection is {1}. Therefore x is a rational square without any 2-descent table or rank calculation. Translate by (0,0) if necessary, so 0<x<B²; this preserves the square class and canonical height.

With the G105 width construction and duplication-height bound, the conservative factor |c|≤8 suffices. In the original Gross–Zagier convention (unnormalized K-height attached to 2Theta), the height is four times the absolute canonical height defined by lim h_x([2^j]P)/(2*4^j); the norm of the minimal differential is twice the full complex period-lattice area. With this normalization and the stipulated rational enclosures, the absolute canonical height is less than 116130431 and the G105 filter width satisfies log2 H<335100000. The conditional tail starts at t=log2 m≥2186000000, since 23t>150 log2 H. Combined with the G090 separation exponent 102/25 and G105 centered-filter bound Lambda<H^6/m^5 this is sufficient for the tail, if all these premises hold. The earlier stronger leaf-specific bound is not needed for overlap with the existing finite mesh.

Exact scalar guard (standard Python 3):
~~~python
from fractions import Fraction as F
A,B=1024,729
assert sorted({0,A*A%191,B*B%191})==[0,79,177]
assert [[c for c in (1,2,3,6) if pow(c,(p-1)//2,p)==1]
        for p in (5,59)]==[[1,6],[1,3]]
Q=1329227995784915872903807060280344576
Lp=F(15188841138683641528852256162358699581,Q)
Ld=F(1205,1000)
sqrtD=F(13821,1000)
assert sqrtD**2>191
# Lower lattice-area bound, using a positive elliptic-integral series.
from math import comb
def ab(x,n):
    s=sum(((-1)**i*x**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
    t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(s,t),max(s,t)
pi=16*ab(F(1,5),24)[0]-4*ab(F(1,239),8)[1]
def kl(z):
    return pi/2*sum((F(comb(2*n,n)**2,16**n)*z**n for n in range(17)),F(0))
mu=F(B*B,A*A)
assert 4*kl(mu)*kl(1-mu)/(A*A)>F(1311,10**8)
h=8*sqrtD*Lp*Ld/F(1311,10**8)
assert h<116130431
lo2=2*sum((F(1,(2*i+1)*3**(2*i+1)) for i in range(5)),F(0))
assert lo2>F(69314,100000)
assert 2*h/lo2+143<335100000
assert 23*2186000000-150*335100000==13000000
~~~
The two L-value enclosure inputs are inherited numerical premises, not produced by this small guard; their full conventional regeneration and source transfer need review.

Sources: Gross–Zagier, *Heegner points and derivatives of L-series*, Invent. Math. 84 (1986), ch. I §4, ch. II §2, ch. V §2, [original paper](https://doi.org/10.1007/BF01388809); Watkins, [Some remarks on Heegner point computations](https://magma.maths.usyd.edu.au/~watkins/papers/heegner.pdf), theorem 2.8; Česnavičius, [The Manin constant in the semistable case](https://arxiv.org/abs/1703.02951); Castella et al., [Gross–Zagier formula reference (2022)](https://web.math.ucsb.edu/~castella/Eisenstein-print.pdf) (use the cited Gross–Zagier formula on p. 572, not surrounding unrelated hypotheses). These are references for the indicated ingredients, not claims that their authors endorse this application.

## 2. Middle-band fourth-order filter with no resultants

Let m≥2^20 and coprime integers k,m satisfy 1.584≤k/m≤1.585 and 0<Lambda=k ln2−m ln3<1. Put beta=435618001/10^9 and B=floor(beta*m). Assume the physical primitive rank lift of G073/G103: integral positive y, f=1+e with e binary and supported on ranks 1..B, T^m=2I, T^k y=3y+f. Here (Tv)_i=v_(i−1) for i≥1 and (Tv)_0=2v_(m−1). The rank permutation of T^k is primitive by gcd(k,m)=1. Put lambda=2^(1/m), eta=729/512, r=6k−9m, H=54.

P(X)=(X^27−1)^2 and S(X)=X^3(X^16−1)(X^32−1). Their signed moments through order three are (0,0,1458,118098) and (0,0,1024,82944), proportional by eta. Define Q(X)=P(X)−X^r S(X). Since .504m≤r≤.510m, B+H<r and r+B+H<m. Shifted f entries occurring in either stencil are 1 or 2, and P(T)f and T^r S(T)f have disjoint supports contained in [0,B+H] and [r,r+B+H]. Each stencil has positive and negative coefficient mass 2, giving |Q(T)f|≤2 coordinatewise.

Let W(v)=sum_i lambda^i v_i. W(Tv)=lambda W(v); nonzero Q has degree less than m, hence Q(lambda)≠0 by Eisenstein for X^m−2. The integral g=Q(T)y is nonzero and obeys T^k g=3g+Q(T)f. A positive coordinate forces the next coordinate along the primitive permutation positive (3g+forcing≥1), and likewise for a negative coordinate. All coordinates have the same strict sign. Therefore |W(g)|≥W(1) and
3Lambda/m ≤ (lambda^k−3)|W(g)|/W(1) = |Q(lambda)| W(f)/W(1) ≤ 2|Q(lambda)|.

Taylor expansion through order three and moment cancellation yield |P(lambda)−eta S(lambda)|<H^4/m^4, using 4(1+eta)*2/24<1 and exp(H/m)<2. Expansion through order one gives |S(lambda)|≤4H²/m². Also lambda^r=eta exp(6Lambda/m), so |lambda^r−eta|<11Lambda/m by exp(t)−1≤t/(1−t). Consequently 3Lambda/m<2H^4/m^4+88H² Lambda/m³. Since 88H²/m²<1,
**Lambda < H^4/m³ < 2^24/m³.**

The [staged finite separation note](https://github.com/zpsparks2026/optimizationproblems/tree/399458c1391d78cf667fdf87c9298cffb2e106d5/research-artifacts/falsifai-collatz-staged-separation-20261213) proposes Lambda>m^(-7451/2500) on 16777216≤log2 m<50000000. If its finite bracket certificate and transfer hold, this contradicts the displayed filter because (3−7451/2500)*16777216−24=205505896/625>0. No entropy or denominator-resultant calculation is needed on this interval.

Exact scalar guard:
~~~python
from fractions import Fraction as F
P={0:1,27:-2,54:1}; S={3:1,19:-1,35:-1,51:1}
eta=F(729,512); H=54; m0=2**20; beta=F(435618001,10**9)
for j in range(4):
    assert sum(c*i**j for i,c in P.items())==eta*sum(c*i**j for i,c in S.items())
assert 4*(1+eta)*F(2,24)<1
assert (F(504,1000)-beta)*m0>H
assert (1-F(510,1000)-beta)*m0>H
assert F(H,m0)<F(1,2) and 6*eta/(1-F(6,m0))<11
assert m0*m0>88*H*H and H**4<2**24
assert (3-F(7451,2500))*16777216-24==F(205505896,625)>0
~~~
These guards check the scalar inequalities; the preceding mathematical argument, not a finite mask sample, gives the conditional universal transfer.

## Status and limitations

The target shortcut-cycle amplitude remains 4057470207/10^9 with the prior floor on the minimum. This note does not establish it unconditionally. The full physical rank/entropy and finite Farey/separation coverage, modular parametrization, Heegner trace and normalization hypotheses, and analytic height/width chain need an end-to-end source-matched proof review. Native falsIF.ai certification and external independent verification have not occurred for these simplifications. No new catalogue submission or record claim. No claim about divergence or the full Collatz conjecture.

Prior campaign results and third-party comparison retain their attribution and scope; in particular the reported Woods discrepancy-span result (aiXiv:2612.00005, December 2026) is not an independently verified comparator. No third-party data or executable source is redistributed here. This is a dated conditional mathematical note only.
