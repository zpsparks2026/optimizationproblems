# M3/R10: search-free large-rung corollary and an explicit same-domain rational counterexample

Zach Sparks / falsIF.ai — GPT-6.2 coordinator mathematical audit, 20 December 2026. Author-side conventional proof supplement, not independent external review, Lean/native certification, Governor release, or catalogue acceptance. No claim of novelty over all literature or of solving the Collatz conjecture.

## Result and dependency

The [pinned weighted suffix-envelope proof](https://github.com/zpsparks2026/optimizationproblems/blob/72b309c17a0e6ccadf1d082f116a5e577a49f50f/research-artifacts/falsifai-collatz-rung-minimum-20261220/WEIGHTED_ALL_PERIODS.md), steps 1–6, proves the factor 575/576 for least-period positive integer cycles of r>2^36 odd terms provided X<256 r^(143/10). For the large-rung problem M3/R10, the latter premise needs no prior Collatz convergence search.

Indeed if X<2^68 it holds immediately: r>2^36 implies 256r^(143/10)>256(2^36)^14>2^68. If X>=2^68, the hypotheses of the logarithmic estimate in [Simons–de Weger (2005), Lemma 12](https://doi.org/10.4064/aa117-1-3) are satisfied directly (the minimum is already above their lower-floor requirement; the only positive one-local-minimum cycle is trivial by Steiner). This bound is a consequence of Rhin's linear-form estimate and the small s/r ratio, not an enumeration of possible cycles in this case. Write Lambda=s ln2-r ln3. The product identity gives 0<Lambda<r/(3X), while Lemma 12 gives Lambda>exp[-13.3(0.46057+ln r)]>2^-9 r^(-133/10); the last comparison follows from 13.3*0.46057<9 ln2. Therefore X<(512/3)r^(143/10)<256r^(143/10).

This discharges the polynomial cap for all r>2^36 independently of any convergence search. The separate claim in the parent note that every hypothetical nontrivial integer cycle has r>2^36 still uses the published convergence bound. That extension is not needed to answer the sufficiently-large-rung formulation.

On a strict upper-error rung with s=ceil(r theta), theta=log_2 3 and delta=s-r theta, the suffix clock U_t=floor(t theta+delta) equals floor(t theta) for 0<=t<r, so the envelope in the parent theorem is B_r. Consequently for these integer cycles,

  3X (2^delta-1) < (575/576) B_r,
  3X Lambda < (575/576) B_r.

This is a constant-factor improvement in the scope of [Polson–Sokolov M3/R10 and Theorem 20.12](https://vsokolov.org/books/collatz/results.html). The parent proof's universal counting argument, not the finite arithmetic checks below, supplies the inequality.

## Exact same-domain rational counterexample, without enumerating 137 billion states

Use (s,r)=(217976794617,137528045312) and (p,q)=(103768467013,65470613321). Then r>2^36, p/q<theta<s/r, sq-pr=1 and 0<Lambda=s ln2-r ln3<1/576. The exact rational logarithm series code below verifies these assertions. The second pair of integers forms a unimodular basis with the first. For any integer (v,t) with 0<t<r and 0<v-t theta<=s-r theta, write (v,t)=a(s,r)+b(p,q) with integer a,b. If a>=1 then b<0 and v-t theta>s-r theta, contradiction; otherwise a<=0 and b>0, giving v-t theta<0. Thus r is a strict upper-error rung, not merely a good rational approximation.

For t=0,...,r-1 put K_t=floor(t theta), and K_r=s. The exponents a_t=K_(t+1)-K_t are positive (including the final increment); the rational cycle is given exactly by

  D = 2^s-3^r > 0,
  X = (sum_{t=0}^{r-1} 3^(r-1-t) 2^K_t)/D.

This finite symbolic definition is the witness; we have not constructed its enormous expanded numerator or enumerated its states. The cycle equation proves closure. Each cyclic shift has an odd numerator over the odd denominator D, which is coprime to 3, so every valuation is exactly the specified positive exponent. For t>0 before closure, the forward recurrence gives x_t>3^t X/2^K_t>X, proving minimality and least period. Its normalized exponential bound is exactly one by the cycle identity. Its normalized log-linear bound is Lambda/(exp(Lambda)-1)>1-Lambda>575/576 (use exp(Lambda)<1/(1-Lambda) for 0<Lambda<1). Thus the proposed inequality fails for an explicit positive rational cycle at the *same* large-rung threshold. This also addresses the distinction between the logarithmic M3 and exponential R10 versions. No assumption of an integer-cycle counterexample is made.

## Reproduction of the small exact certificates

Python 3, standard library only; no expansion of the enormous rational cycle is needed.
```python
from fractions import Fraction as F
def log_interval(n, N=96):
    u=F(n-1,n+1)
    lo=2*sum((u**(2*k+1)/(2*k+1) for k in range(N)),F(0))
    return lo,lo+2*u**(2*N+1)/((2*N+1)*(1-u*u))
l2,u2=log_interval(2); l3,u3=log_interval(3)
p,q=103768467013,65470613321
s,r=217976794617,137528045312
assert F(p,q)<l3/u2 and u3/l2<F(s,r)
assert s*q-p*r==1 and r>2**36
assert 0<s*l2-r*u3<s*u2-r*l3<F(1,576)
assert F(133,10)*F(46057,100000)<9*l2
assert 2**68<256*2**(36*14)
a=F(3,13)+F(37,4)*(F(2,31)+F(1,80))
assert a==F(121631,128960) and 37*(1-a)>2
assert 371**13<2**111 and 381**13<8*371**13
assert 3**12>2**19 and F(4,15)*37>9
assert 1-F(1,72)-F(1,64)>F(31,32)
assert 64*370<2**36 and l2>F(5,8)
print("exact small certificates passed")
```
The coordinator independently checked these exact rational/integer assertions and the parent counting inequalities, using outward logarithm enclosures. The log defect for the exhibited rational witness is approximately 8.986548708617925e-13; the exact lower bound on its log-linear ratio exceeds 1-10^-12. The witness proof is algebraic; no actual cycle of integers or new convergence computation is claimed.

## Attribution and status

The parent author-side proof is credited above. Simons–de Weger and Rhin supply the inherited logarithmic theorem; Polson–Sokolov specify the target and rational extremal result. The [Woods-directed December 1 discrepancy work](https://aixiv.online/abs/2612.00005), Theorem 1.6, bounds an exponential excess rooted at the **minimum** discrepancy, unlike the present downward suffix deficit rooted at the cycle minimum. Its direct implication for this sharp minimum problem has not been established; a complete priority review remains open. No third-party code or data redistributed. The parent paper's stronger all-period coverage still uses Barina's published verification. This supplement is preliminary research evidence; no new native execution/admission, independent human verification, Governor release or accepted record is represented.
