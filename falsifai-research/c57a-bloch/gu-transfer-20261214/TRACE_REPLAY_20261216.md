# Bloch constant (57a): exact rational trace-bound supplement

Zach Sparks — falsIF.ai, 16 December 2026. Mathematical derivation and author-side computational audit with GPT-6.2 assistance.

This supplements the [existing public proof](https://github.com/zpsparks2026/optimizationproblems/blob/e2ebc2fc55a7533adf081151601b83995629bd66/falsifai-research/c57a-bloch/gu-transfer-20261214/replay-20261215/PROOF_STATUS_20261215.md). It does not announce a new record or an independently verified result.

## Scope and sources

- [Gu's construction and proof](https://github.com/FireflySentinel/optimization-constants-llm-experiment/blob/93d0b95156ebb653abf58e8f7fa80616efc75eb7/bloch-constant/PROOF.md), particularly equations (5a), (7), (19), (20). The analytic construction, including the underlying Zhang developing-map and Ahlfors–Bers straightening arguments, is inherited; this note proves a sharper scalar transfer, not those analytic premises anew.
- [Kawane's independent replay of Gu](https://github.com/mrsoarer-rgb/optimization-constants-replays/tree/a4ce5befdbd2bd353710dbcfa1fcf08cb594b1e8/c57a-gu2026). The replay provides numerical premise bounds, including the explicitly asserted A < 0.471861654. This is not an independent replay of our refinement. Its rounded display of A is not used as a rigorous enclosure.

## Transfer

Write N for an upper bound on the largest eigenvalue of Gu's symmetric positive definite determinant-one matrix. The two eigenvalues are lambda and 1/lambda with lambda >= 1. Consequently lambda <= N follows from trace <= N+1/N for N>=1. With t=3/400 and d=(1+2 sqrt(1-9t^2/4))/3, the trace is d+(1+t^2)/d. Rational bounds in the script certify N=1.00752845670.

Gu's energy inequality (5a) permits a zero-boundary test gradient. With b=(L-I) grad(g)/t, where L denotes Gu's matrix, let V* denote the test gradient in (20), with squared norm E0 and inner product <b0,V*>=E0. Equation (19) gives ||b-b0|| <= eb. Cauchy–Schwarz yields <b,V*> >= E0-eb sqrt(E0). Choosing the multiple -t(1-eb/sqrt(E0)) V*/N in (5a) bounds log k above by J-t^2(sqrt(E0)-eb)^2/N, provided sqrt(E0)>eb.

Equation (7) gives J=-6t q/d+t^2(aW-b_c X), where a=(1-d)/(dt^2) and b_c=(1-d^2-t^2)/(dt^2); here b_c distinguishes the scalar coefficient from the vector b above. Equation (19) gives X>=X0-ex. The error expressions used are

- eg=10^-6 * 0.56375 * sqrt(21), es<=0.000161;
- ex=(2 sqrt(W)+eg)eg+es(sqrt(W)+eg)^2/2;
- eb=(1/d+t b_c/2)(es(sqrt(W)+eg)+eg)+t(a-b_c/2)eg.

The script uses exact rational outward estimates for these quantities, including q>0.00045706, W<0.500746, X0>0.21767 and E0>0.086738. For the resulting negative upper bound ell on log k, exp(ell)<=1+ell+ell^2/2. Multiplication by a positive upper bound for A gives an upper bound on the construction's Bloch value via Gu's analytic transfer B<=A k.

The author-side tight A enclosure corroborates B<0.471856745322. The coarser A premise from Kawane's replay yields B<0.471856745869, still smaller than Kawane's reported Gu replay ceiling 0.471856746242451 and Gu's catalogue bound 0.47185675. This weaker fallback is corroboration, not a separate record.

## Reproduction

Save the Python block below as trace_replay.py, with a final newline, and run python3 trace_replay.py (without -O). Standard library only. SHA-256 of the script: 3ee09d9b368e0f97c7f8916c83ffadcae458d275f295855a41d5e2b4586c907f.

```python
from fractions import Fraction as F

# Author-side alternative scalar audit of the already posted bound.
# Gu PROOF.md @93d0b95156ebb653abf58e8f7fa80616efc75eb7, (5a),(7),(19),(20).
# Kawane clean-room receipt @a4ce5befdbd2bd353710dbcfa1fcf08cb594b1e8:
# independent replay of Gu's numerical premises, not of Sparks's proof.
assert __debug__
t=F(3,400); d0=F('0.9999578111650766'); d1=F('0.9999578111650767')
a=F('0.75005537594'); b0=F('0.50003691728'); b1=F('0.50003691730')
N=F('1.00752845670'); W=F('0.500746'); q=F('0.00045706')
X0=F('0.21767'); E=F('0.086738'); w=F('0.7076341'); e=F('0.29451315'); r=F('4.582575695')
assert 0<(3*d0-1)/2<(3*d1-1)/2
assert ((3*d0-1)/2)**2<1-9*t*t/4<((3*d1-1)/2)**2
assert (1-d0)/(d0*t*t)<a
assert 0<b0<(1-d1*d1-t*t)/(d1*t*t)
assert (1-d0*d0-t*t)/(d0*t*t)<b1
# SPD determinant-one matrix: lambda_max <= N iff trace <= N+1/N for N>=1.
assert N>1 and d1+(1+t*t)/d0<N+1/N
assert w*w>W and e*e<E and r*r>21 and a-b0/2>0

g=F('0.000001')*F('0.56375')*r; s=F('0.000161')
ex=(2*w+g)*g+s*(w+g)**2/2
eb=(1/d0+t*b1/2)*(s*(w+g)+g)+t*(a-b0/2)*g
assert 0<ex<X0 and 0<eb<e
L=-6*t*q/d1+t*t*(a*W-b0*(X0-ex)-(e-eb)**2/N)
assert -1<L<0
strong_A=F('0.471861653452681784874468793612') # author gamma enclosure
coarse_A=F('0.471861654') # independently replayed Gu premise
strong=strong_A*(1+L+L*L/2); coarse=coarse_A*(1+L+L*L/2)
target=F('0.471856745322'); fallback=F('0.471856745869'); competitor=F('0.471856746242451')
assert strong<target<coarse<fallback<competitor
# Reject too-small norm, too-small sqrt(W), and false assertion that coarse gamma supports original target.
wrong=F('1.00752845')
assert d0+(1+t*t)/d1>wrong+1/wrong
assert F('0.7076340')**2<W
assert coarse>target

def ceil_decimal(x,n=30):
    k=-((-x.numerator*10**n)//x.denominator)
    sign='-' if k<0 else ''; k=abs(k)
    return f'{sign}{k//10**n}.{k%10**n:0{n}d}'
print('log k upper:',ceil_decimal(L))
print('strong-A upper:',ceil_decimal(strong))
print('coarse-A upper:',ceil_decimal(coarse))
print('PASS: existing ceiling corroborated with author gamma; conservative fallback beats Gu replay; 3/3 controls refused.')
```

Author-side exact execution, 16 December 2026:

```
log k upper: -0.000010401687058450809347156868
strong-A upper: 0.471856745320954244809083840790
coarse-A upper: 0.471856745868266766931428494318
PASS: existing ceiling corroborated with author gamma; conservative fallback beats Gu replay; 3/3 controls refused.
```

No floating-point acceptance, new Lean proof, native falsIF.ai receipt, Governor release, or independent verification of this transfer is claimed. Source materials are linked, not redistributed. The existing stronger result remains the submission target, subject to the catalogue's contributor verification and review requirements.
