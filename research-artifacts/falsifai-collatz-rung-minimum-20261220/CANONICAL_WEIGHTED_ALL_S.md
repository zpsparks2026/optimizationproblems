# Explicit weighted gap for the exact mechanical cap at every halving count

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side derivation, December 20, 2026. Conventional proof proposal, not a native receipt or an independently verified record. This extends the prior 575/576 rung inequality to the actual canonical comparator at every total halving count. It is not a first qualitative solution: Lyapunov Weaver, [paper 113, 6 November 2026](https://rstation.ai/problems/collatz/papers/113/v1), supplies the earlier qualitative theorem and canonical clean-state height method. The terminal-residue weighted enumerator is from [our prior note](WEIGHTED_ALL_PERIODS.md), with related methods credited to Woods et al. [aiXiv:2612.00005](https://aixiv.online/abs/2612.00005). See [prior-art correction](PRIOR_ART_CORRECTION.md). No third-party code or data redistributed.

## Exact statement

For a least-period nontrivial positive integer odd Collatz cycle, write r for the number of odd states, X for their minimum, a_i>=1 for the division exponents, s=sum a_i, lambda=s/r, theta=log_2 3, Lambda=s ln2-r ln3, and D=2^s-3^r>0. Suppose r>2^36, X>=2^36, and Lambda>2^-9 r^(-133/10). Define the exact mechanical numerator
    C=sum_{t=0}^{r-1} 3^(r-1-t) 2^floor(t s/r).
Then
    **576 X D < 575 C.**

The published 2^68 convergence floor, the Farey certificate in WEIGHTED_ALL_PERIODS.md and Simons–de Weger (2005), Lemma 12, imply all three premises for every hypothetical nontrivial positive integer cycle. No new convergence search. Unlike the suffix-envelope inequality, C here is exactly Weaver's canonical cap numerator, not a clock based on theta and delta. No upper-error rung or small total log defect restriction. The proof also gives a bound on the canonical root c, which need not be the minimum. The earlier 639/640 all-s log-linear result for the clipped Polson–Sokolov comparator is a different statement and remains intact.

## 1. Canonical coordinates and clean heights (prior method)

Rotate the least odd-state cycle to a maximum of p_t-t lambda, where p_t=sum_{i<t}a_i; extend p_{t+r}=p_t+s. At this rotation p_t<=t lambda for all 0<=t<=r. Put b_t=floor(t lambda), d_t=b_t-p_t>=0, d_{t+r}=d_t. Let c be the rotated root. The cycle product gives Lambda=sum ln(1+1/(3x_t))>0, and lambda<2 since X>1. Thus b_(t+1)-b_t belongs to {1,2}, and d_(t+1)<=d_t+1. Put A=2^lambda/3=exp(Lambda/r)>1.

If d_t=0, then p_(t+i)-p_t <= b_(t+i)-b_t < i lambda+1, including across the seam, since the base and actual clocks have exactly the same increment s over one period. Unrolling the cycle from x_t gives
    (A^r-1)x_t=sum_{i<r} 2^(p_(t+i)-p_t)/3^(i+1) < (2/3)sum_{i<r}A^i.
Consequently every clean state lies in (0,H), H=2/[3(A-1)]. This is Weaver's clean-state ceiling. No upper bound on dirty states is assumed.

## 2. Effective geometric mass and window length

Normalize weights w_t=A^(t-r+1) in (0,1], S=sum_{t<r}w_t=(1-A^-r)/(1-A^-1). Define T=r if Lambda<ln2, and T=S otherwise. In the first case, exp(-k Lambda/r)>=1-k Lambda/r gives S>5r/8, using ln2<3/4, and A-1<1/r by the binomial theorem. Also
    H<2r/(3Lambda)<(1024/3)r^(143/10)<512 r^(143/10).
In the second case S>=A/[2(A-1)], so H<=4S/(3A)<(4/3)S, and A-1<2/S since A<2. Further the product identity implies A-1<1/(3X): the geometric mean of (1+1/(3x_t)) is at most 1+1/(3X), with strict inequality for a least nontrivial cycle. Hence S>3X/2>2^36. Thus in both cases T>2^36, S>5T/8, H<512 T^(143/10), A-1<2/T. Also T<=r.

Take j=ceil(log_2 T)>=37, ell=ceil(46j/5). Then ell<=37j/4<10j and ell<r. Since 3^12>2^19 and (4/15)j>9,
    3^ell>2^(19ell/12)>=2^(437j/30)>2^(9+143j/10)>=512 T^(143/10)>H.
Moreover ell(A-1)<20j/2^(j-1)<1/1025; the base j=37 is checked exactly and j/2^(j-1) decreases. The binomial coefficients of (1+x)^ell are bounded by ell^k, so
    A^ell <= 1/[1-ell(A-1)] < 1025/1024 = M.

## 3. Weighted window count, including the seam

Let h=(sum_{d_t>0}w_t)/S. Assume h<=1/144. For every terminal index t take the cyclic length-ell word ending at t, retaining it if d_t=d_(t-ell)=0. Let N be the sum of weights w_t of the retained terminals (not the integer number of words). For 0<=k<=ell, w_t<=A^k w_(t-k mod r): if wrapping occurs, an additional factor A^-r appears and only decreases the left side. Therefore
    N >= S-(1+A^ell)hS > (31/32)S.
For each retained t let q_t be the number of dirty interior positions of its window. Applying the same shift inequality at each of its at most ell interior offsets,
    Q:=sum_retained w_t q_t <= ell A^ell hS,
    Q/N < ell * (1025/142848).
The geometric weighting is essential: a mere unweighted density bound does not control a large total defect Lambda.

Every retained terminal is clean and below H<3^ell. For a fixed valuation word, unrolling gives 2^v x_end=3^ell x_start+C_word with v its total halving count. Since 2^v is invertible modulo 3^ell, this word uniquely fixes its terminal residue mod 3^ell. Thus two retained windows with the same valuation word would have the same terminal integer, contradicting distinct states in the least cycle. This is the actual integer restriction; it is not valid for rational cycles.

The base word is determined by its initial mechanical phase and has at most ell+1 possibilities, since ell floor discontinuities partition the phase circle, with right-continuous endpoint convention. The deficit path has zero endpoints and increment at most one. For a positive run of length a, the first a increments encode nonnegative integers with sum at most a-1 (subtract each increment from 1), so at most binom(2a-1,a)<4^a possibilities; the step to zero is determined. At most binom(ell,q) supports give a fixed total q of dirty interior positions. For a base word and deficit path the actual valuation word is determined. Distinct actual retained words therefore have distinct base/path pairs. Because w_t<=1, with z=1/512,
    sum_retained w_t z^q_t <= (ell+1)(1+4z)^ell.
By Jensen for the convex exponential, using probability weights w_t/N,
    N z^(Q/N) <= sum_retained w_t z^q_t.
Hence N <= (ell+1)(1+4z)^ell z^(-Q/N).

Use log2(1+1/128)<1/80 (ln2>5/8), ell<=37j/4, and ell+1<=10j+1<2^(3j/13) as in the earlier note (base 371^13<2^111, induction ratio 381^13<8*371^13). Then
    N < 2^(E j), E=3/13+(37/4)(1/80+9*1025/142848)
                  =3894597/4126720.
Since 37(1-E)>2, N<2^(j-2)<T/2. But N>(31/32)S>(31/32)(5/8)T>T/2. Contradiction. Thus h>1/144.

## 4. Exact exponential comparator

Put f_t={t lambda}, V_t=2^b_t/3^t=A^t 2^-f_t. The canonical affine identity yields cD=sum 3^(r-1-t)2^p_t. Hence
    cD/C = [sum V_t 2^-d_t]/[sum V_t].
For a dirty position the lost weight is V_t(1-2^-d_t)>A^t/4, while V_t<=A^t for every t. The lost fraction is consequently strictly greater than h/4>1/576. Since X<=c this gives the claimed inequality. No restriction on gcd(s,r), no uniform approximation of lambda by theta, and no quadrature or small-Lambda assumption in the final comparison.

On the strict upper-error rung (s,r)=(217976794617,137528045312) from SEARCH_FREE_M3_AUDIT.md, floor(ts/r)=floor(t theta) for t<r, so the same exact rational Christoffel witness attains C/D and violates this proposed integer bound. The witness is a symbolic finite sum with exact period and valuation proof, not an enumerated 137-billion-state computation.

## 5. Inputs and status

The published Barina floor is in [2025 article](https://doi.org/10.1007/s11227-025-07337-0) (indeed 2^71; using the weaker 2^68 suffices). It implies X>=2^68, and the exact Farey proof in WEIGHTED_ALL_PERIODS.md gives r>2^36. Simons–de Weger, [Acta Arithmetica 117 (2005), p.61 Lemma 12](https://doi.org/10.4064/aa117-1-3), gives the stated Lambda lower bound after the exact inequality 13.3*0.46057<9 ln2; K=r and K+L=s. Their minimum-floor condition holds under the cited Barina result, and Steiner excludes nontrivial one-local-minimum cycles. The published convergence computation was not rerun. For the exact conditional theorem above none of these external sources is needed once its three premises are supplied.

Weaver paper 113 already handles the all-s exact comparator qualitatively. Its displayed eventual finite factor is 1-gamma/16 with gamma=1/(16(B+1)^2+1), which has a gap at most 1/1040 for B>=1, smaller than 1/576. Our comparison is against that displayed guarantee; Remark 4 admits stronger parameter-dependent choices, discussed in PRIOR_ART_CORRECTION.md. No claim of strongest worldwide quantitative bound or qualitative discovery. This new result repairs a real scope mismatch in the earlier explicit constant. The book index still lists M3/R10 open, and Tao's current table has no Collatz entry; no catalogue record or submission is asserted. Prior submission access error preserved. No native execution; the previously staged symbolic cases do not cover weighted cyclic Jensen/height transfer. Independent operator admission and full theorem certification remain needed. No conjecture proof.

## 6. Reproducible exact supplementary controls

Python 3 standard library; these test finite arithmetic and combinatorial interfaces, not the universal proof itself.

```python
from fractions import Fraction as F
from math import comb
M=F(1025,1024); h=F(1,144); b=M*h*F(32,31)
E=F(3,13)+F(37,4)*(F(1,80)+9*b)
assert 1-(1+M)*h>F(31,32)
assert b==F(1025,142848) and E==F(3894597,4126720)
assert 37*(1-E)>2 and 20*37*1025<2**36
assert 371**13<2**111 and 381**13<8*371**13
assert 3**12>2**19 and F(4,15)*37>9
assert F(31,32)*F(5,8)>F(1,2)
assert F(1024,3)<512 and F(1,4)*h==F(1,576)
assert 1+F(3,4)+F(3,4)**2/2>2
shifts=windows=0
for n in range(2,10):
 for a,c in [(3,2),(17,16),(33,32)]:
  w=[a**t*c**(n-1-t) for t in range(n)]
  for mask in range(1<<n):
   d=[(mask>>t)&1 for t in range(n)]
   D=sum(w[t]*d[t] for t in range(n))
   for ell in range(1,n+1):
    shift=sum(w[t]*d[(t-ell)%n] for t in range(n))
    assert c**ell*shift<=a**ell*D; shifts+=1
    inds=[t for t in range(n) if not d[t] and not d[(t-ell)%n]]
    N=sum(w[t] for t in inds)
    assert N>=sum(w)-D-shift
    Q=sum(w[t]*sum(d[(t-k)%n] for k in range(1,ell)) for t in inds)
    assert c**ell*Q<=ell*a**ell*D; windows+=1
rows=0
for ell in range(1,11):
 def go(ds):
  if len(ds)==ell: yield ds+[0]; return
  for x in range(ds[-1]+2): yield from go(ds+[x])
 counts={}
 for ds in go([0]):
  q=sum(x>0 for x in ds); counts[q]=counts.get(q,0)+1; rows+=1
 for q,k in counts.items(): assert k<=comb(ell,q)*4**q
# Negative control: the shift factor cannot be discarded.
w=[4,6,9]; d=[1,0,0]
assert sum(w[t]*d[(t-1)%3] for t in range(3))>sum(w[t]*d[t] for t in range(3))
print(shifts,windows,rows)
```

Expected local results: 24576 shift comparisons, 24576 weighted window checks, 23713 deficit sequences. All passed on December 20, 2026; supplementary only.
