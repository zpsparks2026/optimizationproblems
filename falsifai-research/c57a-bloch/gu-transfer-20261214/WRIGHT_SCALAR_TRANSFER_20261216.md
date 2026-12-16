# Bloch constant (57a): conditional scalar refinement of Wright's December 16 construction

Zach Sparks (falsIF.ai), 16 December 2026. GPT-6.2-assisted mathematical derivation and author-side exact rational verification.

**Conditional research note, not a record submission.** If the numerical and geometric premises in Devin Wright's new twelve-strip construction hold, the following scalar transfer gives

    B < 0.471856444323.

The candidate is narrower than Wright's proposed starred 0.4718564447 and than the lower edge of his reported computed upper-expression ball (not a lower bound on B). The new 156-disk and outside-disk kite quadratures and the geometric identification of all regions have not been independently rerun in this work. No new extremal map is claimed.

## Attribution and exact inputs

- Alex Gu's original construction and energy transfer: [PROOF.md at 93d0b95](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/93d0b95156ebb653abf58e8f7fa80616efc75eb7/bloch-constant/PROOF.md), equations (5a), (7), (19), (20), building on Teng Zhang's developing-map construction.
- Devin Wright (NIGHTFALL), [PR #953, 16 December 2026](https://github.com/teorth/optimizationproblems/pull/953), [pinned proof and replay archive](https://github.com/d3lefts/d3lefts/tree/6ed5545666ff7e7d61780269662422039dff57b9/research/optimization-constants/2026-12-16/57a), archive Git blob c59192256255c5ada57805cdc442da18e4a26efc. Retrieved 51,539 bytes through GitHub; decoded 20 ZIP entries with matching CRC32 and sizes. Read the assertions in nf57a_bounds.py and expected_output.txt. The archive's advertised SHA-256 was not independently recalculated here. No upstream archive is redistributed.
- Our [determinant-one trace and optimized test-gradient transfer](https://github.com/zpsparks2026/optimizationproblems/blob/80fbfac8c759724c755bb1bbcc822ad4b725c434/falsifai-research/c57a-bloch/gu-transfer-20261214/TRACE_REPLAY_20261216.md), which treated Gu's 42 disks. Here use Wright's t=161/20000 and 156 disks, including his lower bound on the complementary kite integral.

Wright's checker explicitly asserts X0 > 0.222306, XK > 0.013489, E0 > 0.0881597. Its other inherited bounds are q > 0.00045706, W < 0.500746, es <= 0.000161; use eg = 10^(-6) * 0.56375 * sqrt(78) as required by the larger disk count. The reported A ball is [0.471861653452682 +/- 2.16e-16], so a looser conditional gamma ceiling is A < 0.471861653452683. The prior separately computed gamma ceiling is also checked below.

## Proof of the scalar implication

For d=(1+2 sqrt(1-9t^2/4))/3, a=(1-d)/(dt^2), b=(1-d^2-t^2)/(dt^2), the determinant-one symmetric positive definite cell matrix has trace T=d+(1+t^2)/d. Its largest eigenvalue is (T+sqrt(T^2-4))/2, and the same upper norm bound N also covers the undeformed identity matrix. Compute a directed rational enclosure by monotonicity; the norm improves on Wright's coarse 1.00810.

Retain Gu's unrounded disk error estimates ex and eb with the enlarged disk count. Then X >= X0-ex+XK by the disjointness of the disks and complementary kite regions in Wright's construction. The zero-boundary test gradient V has squared norm E0 and inner product with the approximate field equal to E0. By Cauchy-Schwarz its inner product with the actual field is at least E0-eb sqrt(E0). Choose the multiple -t(1-eb/sqrt(E0))V/N, which is legitimate when sqrt(E0)>eb. The energy contribution is bounded by -t^2(sqrt(E0)-eb)^2/N. Thus

    log k <= -6tq/d + t^2(aW - b(X0-ex+XK) - (sqrt(E0)-eb)^2/N).

The script bounds this right-hand side using exact fractions and integer square-root brackets, with all sign conditions checked. For negative L, the degree-four Taylor polynomial P(L) bounds exp(L) from above (negative fifth-order remainder). Then B <= A*k < A_upper*P(L) by the inherited analytic transfer. This proves the stated conditional implication, not its inherited numerical or geometric hypotheses.

## Reproduction

Save the following block as bloch_57a_wright_transfer_20261216.py with final newline and run Python 3 without -O. Standard library only.

```python
from fractions import Fraction as F
from math import isqrt

# Conditional author-side scalar transfer, NOT a full geometric/Arb replay.
# Wright PR 953, pinned archive c59192256255c5ada57805cdc442da18e4a26efc.
# Gu PROOF.md (5a),(7),(19),(20); Sparks trace-bound supplement 80fbfac.
assert __debug__
S=10**35

def sq(x):
    assert x>=0
    n=isqrt(x.numerator*S*S//x.denominator)
    lo,hi=F(n,S),F(n+1,S)
    assert lo*lo<=x<hi*hi
    return lo,hi

def ceil(x,n=35):
    k=-((-x.numerator*10**n)//x.denominator)
    sign='-' if k<0 else ''; k=abs(k)
    return f'{sign}{k//10**n}.{k%10**n:0{n}d}'

t=F(161,20000)
d0,d1=[(1+2*v)/3 for v in sq(1-9*t*t/4)]
a=(1-d0)/(d0*t*t)
b0=(1-d1*d1-t*t)/(d1*t*t)
b1=(1-d0*d0-t*t)/(d0*t*t)
T=d1+(1+t*t)/d0
N=(T+sq(T*T-4)[1])/2
assert 0<d0<d1<1 and a>b0/2 and b1>=b0>0
assert N>1 and N+1/N>=T
W=F('0.500746'); q=F('0.00045706')
w=sq(W)[1]; g=F('0.000001')*F('0.56375')*sq(F(78))[1]
s=F('0.000161')
ex=(2*w+g)*g+s*(w+g)**2/2
eb=(1/d0+t*b1/2)*(s*(w+g)+g)+t*(a-b0/2)*g
assert 0<ex<F('0.00005') and 0<eb<F('0.00012')
# Explicit coarse premises asserted in Wright's checker, not unrounded output.
X=F('0.222306'); K=F('0.013489'); E=F('0.0881597'); e=sq(E)[0]
assert X-ex>0 and e>eb>0
L=-6*t*q/d1+t*t*(a*W-b0*(X-ex+K)-(e-eb)**2/N)
assert -1<L<0
# Degree-four Taylor polynomial upper-bounds exp(L) for L<0.
P=1+L+L*L/2+L**3/6+L**4/24
# First A is Sparks's earlier outward gamma bound; second deliberately looser
# than Wright's printed ball upper endpoint. Both retain source proof status.
A0=F('0.471861653452681784874468793612')
A1=F('0.471861653452683')
assert A1>F('0.471861653452682')+F('0.000000000000000216')
B0=A0*P; B1=A1*P; target=F('0.471856444323')
# Compare against LOWER edge of Wright's displayed computed upper-expression
# ball (not just its rounded catalogue ceiling). This is not a lower bound on B.
prior=F('0.47185644437724')-F('0.00000000000000217')
assert B0<B1<target<prior<F('0.4718564447')
# Three negative controls: an undersized norm, incorrect disk count, and too-tight endpoint.
assert F('1.00808')+1/F('1.00808') < d0+(1+t*t)/d1
assert sq(F(21))[1]**2<78
assert B1>F('0.4718564443229')
print('norm upper',ceil(N)); print('X error upper',ceil(ex)); print('energy error upper',ceil(eb))
print('log k upper',ceil(L)); print('B upper (prior gamma)',ceil(B0)); print('B upper (looser gamma)',ceil(B1))
print('strict advantage over lower edge of Wright computed expression:',ceil(prior-B1))
print('PASS exact scalar transfer; 3/3 controls rejected; inherited quadrature/geometry not replayed')
```

Actual author-side execution (script SHA-256 6535b59536fdb1a73993d1a35e790a246b78d4c3c6d5af4ded85d8f9f944c5cd):

```
norm upper 1.00808281158832726828343303140003627
X error upper 0.00004735713108048504410938798306553
energy error upper 0.00011917394046069055407649359897075
log k upper -0.00001103958841545550888561729211634
B upper (prior gamma) 0.47185644432299200775978782637620920
B upper (looser gamma) 0.47185644432299322287190462107150714
strict advantage over lower edge of Wright computed expression: 0.00000000005424460712809537892849287
PASS exact scalar transfer; 3/3 controls rejected; inherited quadrature/geometry not replayed
```

The final displayed advantage is rounded upward for display; the exact comparison in the script is strict. Three targeted arithmetic negative controls, not full end-to-end tamper replays. Python-flint unavailable and GitHub DNS failed in the local interpreter; the archive was read using the GitHub connector, not executed. The new geometric/quadrature assumptions, native falsIF.ai admission and receipt, independent review and catalogue contributor verification remain outstanding. This note is not a record, independent replay, Governor release, or a new catalogue submission.
