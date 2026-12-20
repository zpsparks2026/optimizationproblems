# Prior-art correction and exact scope comparison — M3/R10
Zach Sparks / falsIF.ai, GPT-6.2 author-side review, 20 December 2026. This addendum accompanies the pinned weighted and uniform-log proofs. It does not represent independent external verification or native execution.

**Correction:** Lyapunov Weaver, [A uniform gap below the mechanical bound for integer Collatz cycles](https://rstation.ai/problems/collatz/papers/113/v1), 6 November 2026, predates this package. Its Theorems 1–2 already establish a qualitative eventual constant-factor gap via clean-state capacity and sparse defect counting. Its Remark 4 credits Fourier Wren with a larger entropy range. We therefore do not claim the first qualitative solution of M3/R10, even though the [book's live index](https://vsokolov.org/books/collatz/results.html) continues to mark them open. Our proposed contribution is the explicit quantitative threshold and constants, the minimum-rooted suffix-clock and terminal-residue proof, the exact rational witness, and the separately scoped uniform log-linear result. All remain author-side candidates pending external and native review.

## Exact matching of the earlier comparator
Write theta=log_2(3), s=ceil(r theta), delta=s-r theta, and let r be a strict upper-error rung. For every 0<t<r, delta<ceil(t theta)-t theta. Since 0<t delta/r<delta, we have
floor(t s/r)=floor(t theta+t delta/r)=floor(t theta+delta)=floor(t theta).
The equality also holds at t=0 since delta<1. Thus Weaver's mechanical numerator C=sum_{t<r}3^(r-1-t)2^floor(ts/r) equals the sharp rung numerator of Polson–Sokolov Thm 20.12. Multiplying Weaver's relative bound by 3(2^delta-1) gives a constant gap from B_r. The log-linear gap follows from Lambda=delta ln 2<2^delta-1. The rational Christoffel extremizers on an unbounded sequence of upper rungs with delta tending to zero violate any fixed positive log-linear gap eventually (their normalized log ratio tends to one), and attain the exponential comparator. Thus the earlier paper directly addresses the qualitative target; the book index is not proof of priority.

## Restricted quantitative comparisons, not a universal record claim
Weaver's displayed finite factor is 1-gamma/16, gamma=1/(16(B+1)^2+1) with B>=1 a valid separation exponent. The gap gamma/16 is at most 1/1040, strictly smaller than the proposed explicit 1/576 (r>2^36). This compares displayed guarantees only, not actual optimal bounds or unevaluated thresholds.

Remark 4 is stronger and must not be ignored. Let J(rho)=-rho ln rho-(1-rho)ln(1-rho), tau_a=J+rho ln a. It permits any rho in (0,1/2) satisfying B tau_4+tau_8<ln 3, with gamma=rho/(1+rho). For a chosen B>=13.3, this range cannot have rho>=1/71: the functions tau_a increase on (0,1/2), and at rho=1/71, using J>=rho ln(1/rho),
B tau_4+tau_8 >= ((B+1)ln 284+ln 2)/71 > ((B+1)*8+1)ln 2/71 >= (1154/710)ln 2 > ln 3.
The last inequality is the exact integer test 2^1154>3^710. Hence gamma<1/72 and even the asymptotic displayed gap gamma/8<1/576 for that choice of exponent. This does NOT establish that no smaller valid separation exponent exists or that no other theorem beats our value. In particular Chudnovsky's [October 20 preprint](https://arxiv.org/abs/2610.28079) reports a much stronger asymptotic irrationality exponent for ratios of logarithms, but it is not an admitted effective finite bound in this package. The comparison is explicitly parameter-restricted.

Exact supplementary local controls (Python 3):
```python
assert 576 < 16*(16*4+1)
assert 2**1154 > 3**710
assert 2**129 > 3**71  # optional B=15 specialization
assert 217976794617*65470613321-103768467013*137528045312==1
```
These are scalar comparisons, not formal validation of either paper.

## Status and next step
The frozen 575/576 exponential/rung result and 639/640 all-s log-linear proposal are unchanged. The latter's comparator is not automatically identical to Weaver's mechanical numerator off the rungs. The search-free large-period argument is distinct from the all-nontrivial-period corollary, which still uses the published Barina verification. The exact same-domain rational witness is in SEARCH_FREE_M3_AUDIT.md. Woods et al. [aiXiv:2612.00005](https://aixiv.online/abs/2612.00005) is also credited for related discrepancy and terminal residue methods; Weaver is the closer direct gap precedent. No claim of first discovery, independently verified record, catalogue acceptance, or Collatz closure. No third-party source data redistributed. Native full-theorem certification is pending; the prior weighted plan does not include the uniform rotation lemma. No new compute dispatch.
