# An eventual 95/96 mechanical-minimum gap using a published 2018 separation theorem

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side conventional derivation and exact local arithmetic, December 20, 2026 Central. No native falsIF.ai execution, independent kernel certification, Governor release or record assertion. Earlier finite-band and explicit weaker bounds remain separate.

## Result and dependency

Let a least nontrivial positive integer Syracuse cycle have r odd states, s total divisions by two, minimum X, D=2^s-3^r, and C=sum_{t<r} 3^(r-1-t) 2^floor(ts/r). Then for every sufficiently large r, **96 X D < 95 C**, uniformly over s. The threshold of the new eventual statement is not numerically known. This removes dependence on the October 2026 Chudnovsky preprint from the unbounded eventual result, using a published 2018 theorem instead. It does not bridge all periods above 2^8192 to that unknown threshold.

The source is Bondareva, Luchin and Salikhov, *Symmetrized polynomials in a problem of estimating of the irrationality measure of number ln 3*, Chebyshevskii Sbornik 19(1), 15–25 (2018), [DOI](https://doi.org/10.22405/2226-8383-2018-19-1-15-25), [primary source](https://www.mathnet.ru/eng/cheb619), Theorem 1 p.18. Although the title mentions only ln 3, the theorem is a linear form in ln 2, ln 3 and an integer constant. For integers h1,h2,h, with B=max(|h1|,|h2|)>=B0, it supplies |h1 ln 2+h2 ln 3+h|>B^(-4.116201). The printed statement and exact exponent were checked against the page image, not inferred from an irrationality measure for ln 3. The numerical B0 is unspecified. The source was located through C. M. Hong, [How Many Least Periods Can Collatz Cycles Have?](https://hexagonmath.org/pdf/2612.04978v1), December 20, 2026. No use of Hong's new period-count theorem or redistribution of either source. The underlying 2018 proof has not been independently reconstructed or native-checked.

Set kappa=4116201/1000000, Lambda=s ln2-r ln3>0. Actual cycle multiplication gives Lambda=sum ln(1+1/(3x_t)), and nontrivial positive integer states imply 1<s/r<2. Take h1=s,h2=-r,h=0; for s>=B0, Lambda>s^(-kappa)>(2r)^(-kappa). Thus with A=2^(s/r)/3>1 and H=2/[3(A-1)], exp(y)-1>=y gives H<32 r^(1+kappa)<r^(21/4) for r>2^40: kappa<5 and 21/4-(1+kappa)>1/8. Hence for j=ceil(log2 r)>=1332 and r>=B0, set ell=ceil(10j/3). Then H<3^ell by 3^12>2^19 and 95/18>21/4.

## Weighted integer-window transfer with improved phase denominator

Use the exact canonical rotation, notation and proof in [DEPENDENCY_AND_COMPARATOR_AUDIT.md](DEPENDENCY_AND_COMPARATOR_AUDIT.md) and [CONDITIONAL_HEIGHT_GAP.md](CONDITIONAL_HEIGHT_GAP.md), including Weaver's prior canonical method and large-defect argument ([paper 113/v1](https://rstation.ai/problems/collatz/papers/113/v1), November 6). In detail lambda=s/r, p_t cumulative valuations, b_t=floor(t lambda), d_t=b_t-p_t>=0 at a maximizing centered cut, c its integer root; X<=c. For clean indices d_t=0 the rotated affine identity gives x_t<H. The actual relative loss is
  1-cD/C = sum_{t<r} V_t(1-2^(-d_t))/sum_{t<r} V_t,
  V_t=A^t 2^(-{t lambda}).
If A^r>=2 the inherited proof gives loss>1/12; assume 1<A^r<2. Normalize w_t=A^(t-r+1), S=sum w_t>5r/8 (Lambda<ln2<3/4 and exp(-y)>=1-y). Bernoulli gives A-1<1/r. As ell<=4j and 4100j<2^(j-1) for j>=37 by elementary doubling induction, ell(A-1)<1/1025, so A^ell<M=1025/1024; ell<r. Let alpha=sum_dirty w_t/S.

Assume alpha<=1/30. Retain cyclic windows of ell odd departures whose two endpoint deficits are zero; write N for retained terminal weight and Q for the weighted sum of dirty interior positions q_t. For shifts i<=ell, w_t<=A^i w_(t-i mod r), even across the seam. Consequently N>=S[1-(1+M)alpha]>r/2>2^(j-2) and Q/N<ell*1025/28671<10ell/279. The inequalities use only exact rational comparisons. Each valuation word fixes its terminal modulo 3^ell by iterating 2^a x_next=3x+1 and inverting the power of 2. Distinct least-cycle clean terminals lie in (0,H) and H<3^ell, hence retained words are distinct. There are at most ell+1 mechanical phases; each support of q positive interior deficits gives at most 4^q paths (each positive run of length a has increments <=1 and the first a increments encoded as a nonnegative list with sum <=a-1, count binom(2a-1,a)<4^a; the final return to zero is determined). Thus at z=1/128,
  U=sum_retained w_t z^q_t <= (ell+1)(33/32)^ell.
The discrete supporting line z^q>=z^k[1+(1-z)(k-q)] at k=ceil(10ell/279) yields U>=N z^k. For all j>=1332,
  (ell+1)33^ell 128^k < 2^(j-2)32^ell.
The 837 integer base cases j=1332,...,2168 were checked. Under j -> j+837, ell grows by 2790 and k by 100, and the ratio on the left after dividing by 32^ell is <2*(33/32)^2790*128^100<2^825, using 33^2790<2^124*32^2790 and ell+2791<2(ell+1). The right ratio is 2^837. Induction on residue classes supplies every subsequent j. Contradiction; alpha>1/30.

**New denominator improvement:** do not upper-bound the denominator by S alone. For A^r<2, 19/12<lambda<19/12+1/300: the lower follows 3^12>2^19; the upper follows 3^200<2^317, lambda<log2(3)+1/r and r>2^36. Write epsilon=lambda-19/12 in (0,1/300). In a complete block of 12 consecutive t, with initial phase f, the phases {f+i lambda} can be compared to the equally spaced grid g_i={f+11epsilon+19i/12}. Since {g_i-(11-i)epsilon}>=g_i-(11-i)epsilon, their sum is >=11/2-66epsilon>132/25. The grid sum is >=11/2, since 19 and 12 are coprime. Convexity of 2^(-x) on [0,1] bounds it by the chord 1-x/2, so the unweighted block average is <39/50. Weights within each block differ by at most A^11<M. Partition the indices into complete 12-blocks and a residual of at most 11 entries of weight <=1. Then
  sum w_t 2^(-{t lambda})/S < (39/50)M+11/S <4/5,
the latter by S>5r/8 and r>2^36. Every dirty numerator term contributes strictly more than w_t/4 in the corresponding normalized numerator. Therefore 1-XD/C >= 1-cD/C > (alpha/4)/(4/5)>1/96. This completes the eventual transfer from the published separation theorem. No claim that finite sampled tests imply the universal induction.

## Exact supplementary reproduction

Python 3, standard library; no third-party data or code. Scalar base/step/guard checks were executed in JS BigInt with identical integer formulas; the phase grid bound is analytical. The negative control j=1331 fails this sufficient scalar inequality, not the theorem.

```python
def test(j):
    e=(10*j+2)//3
    k=(10*e+278)//279
    return (e+1)*33**e*128**k < 2**(j-2)*32**e
assert all(test(j) for j in range(1332,2169))
assert not test(1331)
assert 33**2790 < 2**124*32**2790
assert 1025*279 < 28671*10
assert 3**12>2**19 and 3**200<2**317
assert 39*1025*5*2**36+50*1024*88 < 40*1024*5*2**36
assert 4100*37<2**36
assert 4*(30*1024-2049)>3*30*1024
assert 5*(30*1024-2049)>4*30*1024
assert 21*1000000-4*(1000000+4116201)>500000
assert 95*4>21*18
print("837 bases, strict induction and scope guards passed")
```

## Status and comparison

This is an author-side conventional proof of an eventual inequality from published prior work, rather than a candidate whose proof requires the more recent Chudnovsky theorem. The 2018 source is an ordinary literature dependency, not an independently replayed native theorem. The explicit finite proof for 2^36<r<=2^8192 remains [separate](FINITE_CF_BRIDGE.md); no verified upper bound on B0 has been obtained. The earlier 575/576 explicit large-period theorem still supplies its own coverage. The qualitative eventual gap belongs to Weaver; the comparison to that paper's optimized displayed family remains restricted to its specified exponent/parameter family, not all possible later results. Polson–Sokolov [M3/R10](https://vsokolov.org/books/collatz/results.html) still lists the unrestricted problems as open. The new theorem is not a proof of Collatz, not a finite-cycle exclusion, not a record claim, and not an accepted catalogue entry. The Tao optimization catalogue has no Collatz slot, and the previous book-repository submission was rejected with HTTP 403. Native operator admission/full-theorem certification and independent review remain required; no Governor release. No NSF record increment.
