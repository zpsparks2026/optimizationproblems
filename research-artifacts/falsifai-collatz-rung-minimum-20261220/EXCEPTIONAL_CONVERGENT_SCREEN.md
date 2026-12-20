# Exact exceptional-clock screen for the 95/96 mechanical-gap candidate
Zach Sparks / falsIF.ai, GPT-6.2-assisted author-side derivation, 20 December 2026. Scoped conventional proof supplement; no native execution, independently verified record, or solution of Collatz. No external code or data redistributed. This is a direct refinement of the sufficient hypothesis in [CONDITIONAL_HEIGHT_GAP.md](CONDITIONAL_HEIGHT_GAP.md), not a new optimized numerical coefficient. The earlier all-s 575/576 theorem is separate and unchanged.

## 1. Statement with no imported logarithmic separation theorem

Let a nontrivial least-period positive odd integer Collatz cycle have r distinct odd states, total division count s, minimum X, D=2^s-3^r and C=sum_{t<r}3^(r-1-t)2^floor(ts/r). Put theta=log_2(3), A=2^(s/r)/3, Lambda=r ln A, j=ceil(log_2 r), ell=ceil(5j/2). Assume j>=320.

If 96 X D >= 95 C, then all of the following are necessary:
* A^r<2 and H=2/[3(A-1)]>3^ell;
* 2^s 3^(ell*r) < (3^(ell+1)+2)^r;
* 0 < s/r-theta < 3^(-ell) < r^(-95/24);
* 6rX+2r > 3^(ell+1);
* after reduction, s/r is a continued-fraction convergent to theta from above.

In particular the proposed strict gap 96 X D < 95 C holds at every such period for every clock ratio that is not an upper convergent, without any external irrationality-exponent or computational convergence-floor premise. This does not exclude the exceptional convergents, which include the near-critical clocks central to Polson–Sokolov R10. It does not exclude any cycle without additional argument.

## 2. Proof of the exact screen

The canonical rotation, deficit path, clean-state ceiling and large-defect bound are as in [DEPENDENCY_AND_COMPARATOR_AUDIT.md](DEPENDENCY_AND_COMPARATOR_AUDIT.md), with the prior canonical method credited to [Weaver, paper 113/v1, 6 November 2026](https://rstation.ai/problems/collatz/papers/113/v1). The product identity gives Lambda=sum ln(1+1/(3x_t))>0 and s/r<2 for a nontrivial positive cycle. If A^r>=2, the credited large-defect argument gives loss>1/12, which is more than 1/96.

For A^r<2 the weighted window argument in CONDITIONAL_HEIGHT_GAP.md needs the height input only at the terminal-residue injection: clean terminal states are distinct positive integers strictly below H, and a fixed valuation word of length ell determines the terminal modulo 3^ell. Thus the direct hypothesis H<=3^ell suffices, including equality. All the other inequalities depend only on j>=320 and A^r<2: A-1<1/r, A^ell<33/32, S>5r/8. Assuming dirty weight fraction alpha<=1/24, both-endpoint-clean windows have total terminal weight N>(703/768)S>r/2>2^(j-2), and weighted dirty interior count Q satisfies Q/N<(33/703)ell<ell/21. The cyclic seam shift is accounted for by w_t<=A^i w_(t-i mod r).

There are at most ell+1 mechanical phases and at most binom(ell,q)4^q deficit paths with q dirty interior positions. Injectivity of the terminal residue binding, w_t<=1, and z=1/64 give U=sum_retained w_t z^q_t<=(ell+1)(17/16)^ell. The discrete supporting line at k=ceil(ell/21) gives U>=Nz^k. The inherited 42-base certificate shows (ell+1)(17/16)^ell 64^k<2^(j-2) for j>=320 by exact integer checks at j=320..361 and induction j->j+42: ell grows by 105, k by 5, the left side grows by <2^41 while the right side grows by 2^42. This contradicts the lower bound on N. So alpha>1/24 and the numerator loss is >alpha/4>1/96, as in the prior proof. No global height assumption H<=K r^(13/4) is needed for this implication.

Consequently a failure of the strict gap forces H>3^ell. Equivalently A<1+2/3^(ell+1). Raise the positive quantities to r and multiply by 3^(ell*r), using A^r=2^s/3^r, to obtain the exact integer predicate above. Also ln A<A-1 and ln2>2/3 (the first two positive atanh terms sum to 56/81), whence 0<s/r-theta=ln A/ln2<3^(-ell). Since 3^12>2^19 and ell>=5j/2, 3^ell>2^(95j/24)>=r^(95/24). If q is the reduced denominator of s/r then q<=r and r^(-95/24)<1/(2r^2)<=1/(2q^2), so the classical Legendre continued-fraction criterion implies that this is an upper convergent. No coprimality of the unreduced clock pair is assumed.

Finally the product identity gives Lambda>=ln(1+1/(3X))>1/(3X+1), while Lambda=r ln A<2r/(3*3^ell). Combining gives 6rX+2r>3^(ell+1), equivalently X>3^ell/(2r)-1/3.

## 3. Weaker external premise for eventual coverage

For irrational theta define its irrationality exponent in the usual sense using reduced rational approximants. Any unbounded sequence of violating periods would yield reduced upper approximants with error <r^(-95/24)<=q^(-95/24). Their reduced denominators must tend to infinity along a subsequence: the errors tend to zero, and there are finitely many bounded-denominator fractions in a bounded neighborhood of theta. Thus such a sequence implies mu(theta)>=95/24. It suffices to independently establish mu(theta)<95/24 (or just the analogous one-sided eventual upper-approximation exclusion) to obtain the eventual 95/96 gap. This is a weaker requested external hypothesis than mu(theta)<=3. It does not make the starting period effective.

If the reported [Chudnovsky arXiv:2610.28079v1](https://arxiv.org/abs/2610.28079v1), Theorem 11.1, is independently accepted, apply it directly to the swapped rational bases a=3, b=2. For sufficiently large r, the claimed exponent bound would imply |theta-s/r|>=r^(-13/4) for all integers s, including unreduced pairs. This yields Lambda>=ln2*r^(-9/4), and H<=2r/(3Lambda)<r^(13/4). In the earlier height notation one may therefore take K=1 eventually; the unknown starting threshold remains, and no finite-period claim is inferred. The external theorem has not been independently qualified here. No novelty or worldwide priority assertion; the prior qualitative result is credited to Weaver.

## 4. Exact finite controls

The following standard-library Python code reproduces the inherited 42-base arithmetic and an independent outward rational bracket check of the new exact integer screen on small relaxed clock pairs. These are not physical cycle searches or universal proof by sampling. The same computations were performed with local JS BigInt, including 2,872 independently bracketed pairs/windows (2,512 satisfying the screen and 360 failing, zero unresolved comparisons).

```python
for j in range(320,362):
    ell=(5*j+1)//2
    k=(ell+20)//21
    assert (ell+1)*17**ell*64**k < 2**(j-2)*16**ell
assert 17**105 < 2**10*16**105
assert 3**12 > 2**19
assert 56 > 54
B=2**48
yes=no=amb=0
for r in range(2,41):
    dr=3**r
    for s in range(r+1,2*r+1):
        sr=2**s
        if sr<=dr: continue
        lo,hi=B,2*B
        target=sr*B**r
        while hi-lo>1:
            mid=(lo+hi)//2
            if mid**r*dr<=target: lo=mid
            else: hi=mid
        for ell in range(1,9):
            d=3**(ell+1)
            pred=sr*3**(ell*r)>=(d+2)**r
            below=hi*d<=B*(d+2)
            above=lo*d>=B*(d+2)
            if not below and not above:
                amb+=1
                continue
            assert pred==above
            if pred: yes+=1
            else: no+=1
assert (yes,no,amb)==(2512,360,0)
print(yes,no,amb)
```

Status: author-side scoped conventional proof proposal; native falsIF.ai validation and independent human review pending. No Governor release, new numerical record, catalogue submission, or conjecture closure. The original conditional and explicit theorems remain separate, with their exact premises. The finite tests do not independently validate the full weighted-window proof.
