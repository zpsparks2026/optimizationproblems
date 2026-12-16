# Weighted negative-edge subcode constraints in dimension five

15 December 2026 (US Central). Zach Sparks, falsIF.ai; GPT-6.2 discovery and exact local checking. Supplementary necessary conditions, not an unrestricted bound or a claim of novelty. Related earlier campaign result: [disjoint edge moments](https://github.com/zpsparks2026/optimizationproblems/tree/aa288c2d343b3e37c148fdc579c31db7d30af8b3/research-notes/tao-029-disjoint-edge-moments). Previous iteration reported 61 candidate weighted inequalities; their coefficient data were not recovered, so overlap is unresolved. The present three exact examples and their transfer are independently reconstructible.

## Statement

Let C be N unit vectors in R^5, distinct inner products <=1/2. Define
w(t)=sum_{a in {60,65,70,72,73}} 1{100t < -a} and W(C)=sum over unordered pairs e of w(t_e). Then:

| N | W(C) >= | Sum of earlier separate edge-count lower bounds |
|---|---:|---:|
| 43 | 102 | 52 |
| 41 | 76 | 30 |
| 39 | 51 | 17 |

In particular for N=43, the sum over ordered disjoint unordered edges (e,f) of w(t_e)w(t_f) is at least 7752. The analogous ordered three-edge matching weighted sum is at least 395352. Each pair of disjoint edges leaves a 39-point complement; each single edge leaves a 41-point complement. All weights are nonnegative. The old product bound based only on the summed individual edge floors is 1560 for two edges. The new two-edge weighted row is nearly five times that lower bound; these are weighted sums, not counts of distinct matchings. The unordered weighted sums are half and one sixth respectively.

## Mathematical proof

The normalized Gegenbauer polynomials for S^4 satisfy P0=1, P1=t, (k+3)P_(k+1)=(2k+3)t P_k-k P_(k-1). The classical spherical addition formula (Delsarte, Goethals, Seidel, Spherical codes and designs, Geometriae Dedicata 6 (1977), 363–388) gives sum_{x,y in C} P_k(x·y)>=0. For any polynomial f=sum c_k P_k with all c_k>=0, summing gives N f(1)+2 sum_e f(t_e)>=N^2 c_0. If f<=w on [-1,1/2], then W(C)>=ceil(N(N c_0-f(1))/2). Here the three exact rational coefficient vectors are listed in executable form below; coefficients have common denominator 10^9. Exact interval root exclusion proves f-w<=0 on every piece. Both endpoints of each closed interval are checked against that piece's constant weight, so the smaller value at a strict threshold is included. No interpolation or sampled-grid inference is needed.

For a fixed first edge e, the total weight over the 41-point complement is at least 76. Multiply by w(t_e)>=0 and sum over e, giving 76 W(C)>=7752. Similarly, append a third disjoint edge from a 39-point complement with total weight at least 51, giving 395352. Each ordered pair is counted exactly once; in a quartet measure the two-edge functional is the sum over all six ordered assignments of complementary unordered edges, and its expectation on a normalized unordered quartet measure is >=7752/binom(43,4). No pointwise nonnegativity of a dual residual is implied. Explicit threshold partitions or proved polynomial relaxations remain required for continuous SDP use.

## Reproduction

Python 3 with SymPy, exact rational polynomial coefficients and Sturm root counts. This is the compact replay of the three all-ones certificates; the wider exploratory local run checked 107 weighted certificates over 642 intervals by Sturm independently of the discovery Bernstein method. This note publishes only the three explicit certificates and their aggregate consequences.

```python
from sympy import Poly, Rational as R, symbols
from math import ceil
x=symbols('x')
P=[Poly(1,x,domain='QQ'),Poly(x,x,domain='QQ')]
for k in range(1,10):
    P.append((P[k]*Poly((2*k+3)*x,x)-k*P[k-1]).mul_ground(R(1,k+3)))
certs={
  43:([536264444,1260253280,5059818277,3302098424,5848913911,0,0,0,0,2243135363,81480800],102),
  41:([529776870,1226700308,4958795236,3183305080,5742412657,0,0,0,0,2217344218,201639408],76),
  39:([517922938,1178192026,4804215433,3020795736,5578420594,0,0,0,0,2140746741,350485633],51),
}
T=[-R(a,100) for a in [60,65,70,72,73]]
E=[R(-1)]+sorted(T)+[R(1,2)]
for N,(ints,B) in certs.items():
    c=[R(a,10**9) for a in ints]
    assert min(c)>=0
    f=sum((p.mul_ground(a) for p,a in zip(P,c)),Poly(0,x,domain='QQ'))
    for a,b in zip(E,E[1:]):
        cap=sum(1 for t in T if (a+b)/2<t)
        g=f-Poly(cap,x)
        assert g.eval(a)<0 and g.eval(b)<0
        assert g.count_roots(a,b)==0
    bound=R(N,2)*(N*c[0]-sum(c))
    assert ceil(bound)==B
    assert R(40,2)*(40*c[0]-sum(c))<=100
    print(N,bound,B)
assert 102*76==7752 and 7752*51==395352
```

The D5 40-point code has 20 antipodal pairs, every other dot >=-1/2, hence W=100; it is a sanity control, not a 43-point witness. All exact calculations are local, not native falsIF.ai or Lean certification. Native admission, substantive execution, Governor decision and independent external verification are outstanding. No global upper bound or catalogue submission. Tao catalogue still lists 40–44 (https://teorth.github.io/optimizationproblems/constants/29a.html); Tomar's October 2026 preprint reports 43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/). No source data from third parties redistributed. No same-scope stronger Feng claim was found in a limited search; novelty not established.
