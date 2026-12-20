# Uniform log-linear M3 inequality, beyond the rungs
Zach Sparks / falsIF.ai — GPT-6.2 author-side mathematical extension, 2026-12-20. Conventional proof proposal for review; no claim of human/independent external verification, native execution, Governor release, catalogue acceptance, or novelty priority. No new Collatz search. This is a scope extension, not an improvement to the previously frozen stronger rung constant 575/576.

## Claim
For a least-period positive odd integer Syracuse cycle with r>2^36 odd states, minimum X, total halving count s, theta=log_2 3, delta=s-r theta>0, Lambda=delta ln 2, put
  B_r(delta)=sum_{0<=t<r} min(1, 2^(floor(t theta+delta)-t theta)).
Then
  **640 * 3 X Lambda < 639 B_r(delta).**
The bound holds for every such r and s, not merely strict upper-error rungs or s=ceil(r theta). It requires no prior convergence verification for the large-period scope. The stronger exact factor 575/576 on strict rungs with s=ceil(r theta) remains unchanged. With the previously published 2^68 verification floor and exact Farey argument in the parent proof, the new log-linear bound also covers all hypothetical nontrivial positive integer cycles; that separate all-period corollary retains the published computation dependency, not independently rerun here.

## Inherited result, precisely scoped
[WEIGHTED_ALL_PERIODS.md](WEIGHTED_ALL_PERIODS.md), steps 1–6, proves for r>2^36 and X<256r^(143/10):
  3X (exp(Lambda)-1) < (575/576) W,
  W=sum_{t<r} 2^(floor(t theta+delta)-t theta).
[SEARCH_FREE_M3_AUDIT.md](SEARCH_FREE_M3_AUDIT.md) discharges the cap without convergence search using Simons–de Weger (2005) Lemma 12 (Rhin) for X>=2^68 and elementary comparison below that threshold. These inherited universal mathematical arguments are not replaced by the small checks below.

## 1. Uniform rotation quadrature, 0<delta<1
Take p=301994, q=190537. The rational log enclosures in the executable certificate prove gcd(p,q)=1 and |theta-p/q|<1/q^2. This is not a statistical assumption about the trajectory.
For a block of q successive terms of u_t={t theta+delta}, match to the rotated uniform grid {u_start+j p/q}, 0<=j<q. Their circular distances are strictly less than 1/q. For any arc [0,v), the grid count differs from qv by at most one; a membership change requires a grid point at circular distance less than 1/q from one of its two endpoints. Each endpoint has at most three such grid points, so the actual count differs from qv by at most seven, including boundary cases. This works for every starting phase. For a nonincreasing function on [0,1) of variation at most 1/2, integrating the sublevel or superlevel interval counts (layer cake, equivalently Stieltjes integration) bounds the difference between its block mean and Lebesgue integral by 7/(2q). The final incomplete block has error at most 1/2 because its values and the integral lie in the same range. Splitting the r terms into blocks proves a uniform mean error
  E=7/(2q)+q/(2r)<1/40000.
The inequality follows at r=2^36 by exact integer cross multiplication, and is strict for r>2^36.

Write y=exp(Lambda)=2^delta in (1,2), c=Lambda/(y-1) in (0,1). Let f(u)=2^(-u), g(u)=min(1,y f(u)). Both are nonincreasing with variation at most 1/2. Thus W/r=y times the empirical mean of f; B_r(delta)/r is the empirical mean of g. The respective integrals are
  A=1/(2 ln 2),
  H=delta+(1-y/2)/(ln 2)=(Lambda+1-y/2)/(ln 2).
The continuous comparison c y A<=H follows exactly: multiply by 2 ln 2 (y-1)>0; right minus left equals
  (2-y)(y-1-Lambda)>=0
by exp(Lambda)>=1+Lambda. This includes the limiting endpoint equality; we do not divide by zero at delta=0, which cannot be a cycle defect.
Since c<1 and y<2, the discrete comparison is
  cW/r <= c y A+2E <= H+2E <= B_r(delta)/r+3E.
Since g>=1/2, B_r(delta)>=r/2, so c W <= (1+6E) B_r(delta) < (20003/20000) B_r(delta).
The inherited strict exponential theorem implies
  3 X Lambda < (575/576)(20003/20000) B_r(delta) < (639/640) B_r(delta).
Both rational factor comparisons are exact.

## 2. Excess halving count, delta>=1
In this case B_r(delta)=r, because floor(t theta+delta)-t theta>=0. No rotation quadrature needed. On the nontrivial cycle X>=3 (a cycle containing 1 is the single-state odd cycle). Mark a state small if x_i<11X/9. If its valuation a_i>=2 then
  x_(i+1)=(3x_i+1)/2^a_i < (11X/3+1)/4 <= X,
contrary to minimality. Thus a_i=1 and x_(i+1)>3X/2>11X/9. Small states are not cyclically adjacent; there are at most r/2 of them. Every other state has X/x_i<=9/11, and every small state has X/x_i<=1. From the product identity and ln(1+u)<u for u>0,
  3X Lambda < sum_i X/x_i <= (10/11)r < (639/640) B_r(delta).
This also proves a stronger separate bound for excess-halving cycles and completes the all-s log-linear claim. No assumption about integer cycles existing is made.

## 3. Rational counterexample, exact comparator and limitations
The explicit large-rung positive rational witness in SEARCH_FREE_M3_AUDIT.md has normalized log-linear ratio >1-10^-12, hence also violates the new factor 639/640. The [Polson–Sokolov results index](https://vsokolov.org/books/collatz/results.html) (read December 20, 2026) states the sharp log-linear comparator in Theorem 18.3 and lists M3/R10 as open. The present proof compares exactly to that log-linear B_r(delta), not the different unclipped exponential envelope W or a discrepancy span. The 575/576 exponential result is retained separately. The all-s log-linear scope is stronger than the question's large-rung scope; its factor is numerically weaker than the previous rung-only factor. Woods et al., aiXiv:2612.00005v1 (December 1, 2026), concern a different discrepancy/excess statistic; a full priority comparison remains open. No cycle exclusion or divergent-orbit conclusion follows from the constant gap alone. No third-party code or data redistributed.

## 4. Exact certificate (Python 3 standard library)
```python
from fractions import Fraction as F
from math import gcd
def log_interval(n,N=64):
    u=F(n-1,n+1)
    l=2*sum((u**(2*k+1)/(2*k+1) for k in range(N)),F(0))
    return l,l+2*u**(2*N+1)/((2*N+1)*(1-u*u))
p,q=301994,190537
l2,h2=log_interval(2); l3,h3=log_interval(3)
assert gcd(p,q)==1
assert F(p*q-1,q*q)<l3/h2<=h3/l2<F(p*q+1,q*q)
R=2**36
E=F(7,2*q)+F(q,2*R)
assert E<F(1,40000)
assert E>F(1,60000) # deliberately over-tight bound rejected
assert 1+6*F(1,40000)==F(20003,20000)
assert F(575,576)*F(20003,20000)<F(639,640)
assert F(10,11)<F(639,640)
assert F(11,3)+F(1,3)<=4
assert F(3,2)>F(11,9)
assert F(1,2)*(1+F(9,11))==F(10,11)
print("all 10 exact scalar assertions passed")
```
These are exact finite scalar certificates for constants only. The interval-count, integral comparison, combinatorial weighted theorem and inherited linear-form argument supply the universal mathematical proof. The native full theorem remains unadmitted and unexecuted; prior staged weighted cases do not cover this additional rotation lemma.
