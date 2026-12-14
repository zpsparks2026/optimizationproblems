# Explicit finite-clock Collatz descent: an author-side research note

14 December 2026 — Zach Sparks, falsIF.ai; mathematical development by GPT-6.2 with a separate GPT coordinator proof review. Provisional scoped conventional proof, not a solution of the Collatz conjecture, catalogue record, peer-reviewed publication, native falsIF.ai verification receipt, Lean certificate, or Governor release. No human mathematical review is attested. Independent native integration/validation of this precise claim remains outstanding.

## Claim and comparison

Let T(x)=x/2 for even positive integers and T(x)=(3x+1)/2 for odd positive integers. For every integer M>=1, let B(M) consist of the integers 0<x<2^M with T^i(x)>=M^198 for every integer 0<=i<=108M. Then

    |B(M)| <= 2^16 * 2^M / M^6.

This is a strengthening of the explicit finite-clock corollary of Akram Younso, [Individual first landings and joint passage times for the Collatz map](https://hexagonmath.org/pdf/2612.01860v1), 14 December 2026, §9, eq. (15) and its corollary (threshold M^256, coefficient 2^31, identical clock). The penalized running minimum and parity coding originate in that comparison; our refinement sums the multiplicity across odd counts geometrically and uses a different exponential weight. This is not a claim to the strongest asymptotic Collatz descent estimate. In particular, it does not compare directly to results with a different observation clock or implicit constants; see [Shaik, Polylogarithmic Descent for Almost All Collatz Orbits in Natural Density](https://shaikidris.github.io/polylog/paper/).

## Derivation

Put Y=2^M and H=M^198. M=1 is immediate. If H>=Y there are no eligible starts. Otherwise M>=2, H>=107M, and n=floor(log2 H) satisfies 1<=n<M.

For an eligible x choose t minimizing 2^i(T^i x)^107 for i=0,...,108M, and set r=T^t x. By comparison with i=0 and positivity, t<107M, H<=r<=x<Y, and all earlier states are at least r (a strictly smaller earlier state would have strictly smaller penalized value). There are at least n subsequent steps in the observation window.

Let k count the odd steps in the next n iterations starting at r. Expanding the affine iterations, every additive numerator term at index j is bounded above by 3^k*2^j, giving T^n(r)<3^k(r+2^n)/2^n<=2r*3^k/2^n. The minimization gives T^n(r)>=r*2^(-n/107). Since 243^107<2^848, we have 3^(5/8)<2^(106/107). If k<=5n/8-1, then 2*3^k<3^(5n/8)<2^(106n/107), which contradicts these bounds. Thus k>5n/8-1.

On a dyadic shell [2^h,2^(h+1)) with n<=h<M, all length-n shortcut parity words occur equally often. Indeed, a parity prefix of length j determines one residue class modulo 2^j; its two lifts modulo 2^(j+1) differ in their next parity because the affine numerator has odd slope. Weight words by z^k with z=5/3. The sum of weights over all words is (1+z)^n. Therefore the fraction of labels with k>5n/8-1 is at most

    z*((1+z)/2)^n / z^(5n/8) = (5/3)*rho^(n/8),
    rho = 65536/84375.

The same upper count applies to the eligible subset r>=H in the shell.

Now fix a possible label r and arrival time t. Partition its sources by k', the number of odd inputs before t. For a class, the affine relation is r=a*x+B, a=3^k'/2^t. Every odd correction equals one third of its inclusive suffix multiplier. That multiplier is <=1 since the corresponding earlier input is at least r, and all affine corrections are nonnegative. Thus 0<=B<=k'/3. In a nonempty class, ax>=r-k'/3>=2r/3 because k'<=t<=107M<=r; also x<Y. Consequently 1/a<=3Y/(2r). The class contains at most 1+k'/(3a) integer sources, from the interval [(r-k'/3)/a,r/a]. Across nonempty classes the reciprocals 1/a form a subsequence of a decreasing geometric progression of ratio 1/3. Their sum is at most 9Y/(4r). There are at most t+1 additive unit terms, so the total at fixed r,t is bounded by

    (t+1)+(3/4)t*Y/r <= 2(t+1)*Y/r.

Summing t from 0 to 107M gives at most 108*109*M^2*Y/r per label. In each shell r>=2^h, so its rich-label count multiplied by that source bound is at most 108*109*M^2*Y*(5/3)*rho^(n/8). There are at most M shells.

Write p=65536, q=84375. The exact inequality q^198>2^72*p^198 and n>=198 log2(M)-1 imply rho^(n/8)<=rho^(-1/8)*M^(-9)<2*M^(-9), since q<256p. Hence

    |B(M)| <= 108*109*M^3*Y*(5/3)*rho^(n/8)
            < 4*108*109*Y/M^6
            < 2^16*Y/M^6.

This concludes the finite-scope derivation. It supplies no bound on eventual convergence for every initial integer.

## Reproducibility

No third-party data are redistributed. All constants can be checked with arbitrary-precision integer arithmetic; Python 3 standard library suffices. The following standalone checks validate the scalar inequalities and exact parity-word tail bound for the indicated finite controls. They are supplementary checks, not a replacement for the universal counting proof above.

```python
from math import comb
p,q=65536,84375
assert 243**107 < 2**848
assert q**198 > 2**72*p**198
assert q**197 <= 2**72*p**197  # adjacent exponent control
assert q < 256*p
assert 4*108*109 < 2**16
for n in range(1,513):
    kmin=(5*n-8)//8+1
    a=sum(comb(n,k) for k in range(max(0,kmin),n+1))
    assert a**8*3**8*q**n <= 2**(8*n)*5**8*p**n
print("scalar and 512 parity-tail checks passed")
```
The coordinator independently checked the four strict integer constants and adjacent exponent control using BigInt and reviewed the universal multiplicity argument. The earlier author-side worker reported additional exact finite checks; no external replay or native execution is claimed here. Source-dependent methodology is credited above; this is an original derivation note with no transferred external source files.