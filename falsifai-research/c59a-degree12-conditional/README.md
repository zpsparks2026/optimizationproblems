# Conditional degree-12 bidisc Bohr radius transfer

13 December 2026 — Zach Sparks, falsIF.ai; GPT-6.2 assisted mathematical derivation and exact arithmetic. **Stage C research note, not a certified bound or catalogue submission.**

Let $K_2$ be the Bohr radius of the bidisc, as in [catalogue 59a](https://teorth.github.io/optimizationproblems/constants/59a.html). The new candidate is $K_2\ge 0.3028250263087687$, **conditional on the degree-12 coefficient-budget premise below**. It improves the proposed endpoint $2101/6938$ in [G. Du's PR #778](https://github.com/teorth/optimizationproblems/pull/778) by the exact rational $162651186203/34690000000000000000$. Du's PR remains open at posting. This is a scalar transfer, not a new SDP or independent verification of Du's witness.

## Conditional mathematical statement

Put $r_0=2101/6938$ and $B=4294959058/2^{32}$. Assume that every normalized Herglotz function $H=(1-f)/(1-a)$ obtained from a bidisc Schur function $f$ rotated so $a=f(0)\in[0,1)$, satisfies
$$
\sum_{n=1}^{12} A_n r_0^n\le B,\qquad A_n=\sum_{j+k=n}|H_{jk}|.
$$
The premise is identified in Du's [pinned degree-12 formalization](https://github.com/math-optimization-problems/c59a-bidisc-bohr/tree/f471853a0a46d3bf26b132b6d80ce0d8521d6351/lower-bound-lean). The 22 large matrix shards and universal assembly have **not** been independently compiled or replayed by us. This note does not assert that premise unconditionally.

For each $n\ge1$, the homogeneous polynomial $P(z)=\sum_{j=0}^n H_{j,n-j}z^j$ has modulus at most 2 on the unit circle by the one-variable Carathéodory coefficient estimate applied along radial disks. Choose a unit complex number $v$ aligning the two endpoint terms $H_{0,n}$ and $H_{n,0}v^n$ (if either is zero, any alignment suffices). The discrete Fourier transform on $v\omega^k$, $0\le k<n$, combines exactly those endpoints and leaves the remaining $n-1$ terms separate. Parseval gives a squared norm at most 4 for these $n$ combined coefficients, and alignment preserves their total absolute value. Cauchy–Schwarz gives $A_n\le 2\sqrt n$. This is the Newman slice argument; credit the earlier degree-10 weighted transfer and the Agler–Herglotz lineage, not novelty for this inequality.

For $r\ge r_0$, write $t=r/r_0$. The exact identity
$$
\sum_{n=1}^{12}A_n r^n=t\sum_{n=1}^{12} A_n r_0^n+\sum_{n=2}^{12}(t^n-t) A_n r_0^n
$$
has nonnegative correction weights. Bound the first term by $tB$ and the correction terms by $2\sqrt n$. For degrees 13 through 80 use upward rational square-root enclosures; for degree 81 onward use $\sqrt n\le n$ and sum the differentiated geometric series. If the resulting upper bound $U(r)<1$, then the coefficient majorant of $f$ at $r$ is at most $a+(1-a)U(r)\le1$. The constant case follows from maximum modulus.

## Exact scalar reproduction (Python standard library)

The coordinator executed this separate arithmetic calculation on December 13, 2026, using 24 decimal places for the upward square-root enclosure and an 80-term tail cutoff, rather than the original worker's 20-place, 60-term configuration. Copy this block into a Python file and execute without optimization:

```python
from fractions import Fraction as F
from math import isqrt
r0=F(2101,6938)
B=F(4294959058,2**32)
def U(r):
    t=r/r0
    S=10**24
    def a(n):
        return F(2*(isqrt(n*S*S)+1),S)
    return (t*B
            +sum((t**n-t)*a(n)*r0**n for n in range(2,13))
            +sum(a(n)*r**n for n in range(13,81))
            +2*r**81*(81-80*r)/(1-r)**2)
r=F('0.3028250263087687')
assert 1-U(r)>0
assert 1-U(r+F(1,10**16))<0
print(r-r0)
```

Actual exact sign checks: positive at the candidate (margin approximately 4.50326190867e-16), negative at the next grid point (approximately -8.75883599696e-17). The latter rejects only this sufficient scalar criterion, not the existence of a stronger bound.

## Scope and rights

No upstream matrix, source code or certificate bytes are included; the cited archive states CC-BY-NC-SA-4.0. Its source-use terms remain binding; this original scalar note does not claim permission to redistribute or use the third-party matrices in another context. Independent matrix verification, complete transfer qualification and native falsIF.ai validation/admission remain outstanding. Local exact arithmetic is not native validation. No Governor release, kernel certification, external independent verification, catalogue acceptance or NSF record increment is claimed. The older public [degree-10 result](https://github.com/zpsparks2026/optimizationproblems/tree/069aa2e28f6364489be6c663f10060eb5a5cf512/falsifai-research/c59a-bidisc-lower) is preserved as historical evidence.

Credit: G. Du (degree-12 source), Will Kirschenman and Bassem Abi-Farah (earlier certificate framework), Newman (slice estimate); the conditional weighted scalar transfer and separately evaluated arithmetic are the present work.
