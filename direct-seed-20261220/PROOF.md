# Direct source-seeded extraction with a sharper quotient cost

20 December 2026. Zach Sparks / falsIF.ai; GPT-6.2 same-actor mathematical derivation and exact rational check. Conditional research supplement, not a new record, independent review, native receipt, kernel proof, human catalogue verification or Governor release.

## Source and scope

Lu, arXiv:2611.30110v2 (16 December 2026), Theorem 1.1 (https://arxiv.org/html/2611.30110v2), proves the strict lower bound s=2230431461/1000000000. Take that theorem as a mathematical dependency, so 1<s<Lambda without invoking our own candidate z=5576081/2500000. Credit Lu for the source construction and Tiruviluamala and Donahue for the inherited parameters and source bindings as in our original PROOF.md at f6680074b0938a4e4277363f0073d8ab125160e1. The previously published ancestor-loss supplement at 28433bdea99d4488a945965954082e66f3400bed establishes the loss estimate L(s)>=L(z)+(1/8)log(s/z) for the modified exact rate expressions. The clean packet replay at 63b5cf4574a822d9fbb857856a8c911ce0ab4c69 binds the exact lower margin M=L(z)+G-36log(z) (lower bound in the script below). No third-party data are republished.

## Sharper physical quotient transfer

At fixed height h and N chains, with W=207 dividing N, the adjusted packet factor A' is at least 1/3, regardless of score deductions. The common quotient construction of Lu Proposition 4.3 assigns each record x the integer dimensions k_j=max(0,floor(-log_3 product_P A'_{jP}(x))-c0). There are N/W packets; hence each k_j<=N/W and k=sum_{j=2}^h k_j<=N(h-1)/W. There are at most (1+N/W)^(h-1) groups, so this grouping contributes zero normalized logarithmic loss at fixed h as N grows. The exact same Markov, union bound, averaging and deepest-message injectivity/collision-exclusion proof as in Proposition 4.3 applies to the previously established modified score hypotheses. Use a cap of dimension k to restore the dimension after quotienting. Since s<Lambda, the finite product/padding lemma gives r_3(k)>=c_s*s^k uniformly for all k>=0. Write rho=s/z<=1. Then s^k=z^k*rho^k>=z^k*rho^(N(h-1)/W), replacing the weaker factor rho^(Nh). This does not assume the asymptotic capacity is attained, and requires no modification of the packet evaluator or code.

Combine this sharpening with the modified fixed-frequency count and the existing per-record packet lower bound. At fixed h, N grows along the denominator-clearing and complete-packet subsequence; the common quotient grouping and all fixed-height polynomial costs have vanishing normalized log. Then h grows, the terminal 7 coordinates per chain disappear from the rate, and the first three level boundary effects vanish. Consequently, conditional on the complete modified sparse-word and chain/quotient transfer, the strengthened inequality is

36 log Lambda >= L(s)+G+(1/W)log(s/z).

The published uniform loss bound then gives

36(log Lambda-log z) >= M-(1/8+1/W)log(z/s).

For positive x, log(1+x)<=x, so the right hand side is at least M-(1/8+1/W)*(z-s)/s. This uses the established seed directly rather than a contradiction at Lambda=z or 23 iterative seed amplifications. In fact even the earlier, weaker quotient loss coefficient 1 gives a positive margin with the new 1/8 rate-loss bound. We reserve an additional 10^-12 in both numerical comparisons, without asserting that an unverified physical loss is bounded by that number.

## Exact executable check (Python standard library)

Run the following as Python, without -O. The exact margin literals are copied from the prior raw-source replay, whose log SHA256 is 0781331f708e7df98df3ecc5900890fc26ecebd44e6fbc5fe50d876986e529d1. This invocation checked the source log in the existing clean packet archive and evaluated the same rational inequalities, not a new packet regeneration.

```python
from fractions import Fraction as F
s=F(2230431461,10**9)
z=F(5576081,2500000)
M=F(716596765850049900770748524633694975925284985314266564383913132517866167750575829,448225665566085632908982938764284107920865808310236671377408000000000000000000000000000)
bad=F(-727178538237804474856676420225035089749563361516325913875406552072602952249424171,448225665566085632908982938764284107920865808310236671377408000000000000000000000000000)
def lb(m,a,b,c):
    assert 1<a<=b
    return m-F(1,10**12)-c*(b-a)/a
ordinary=lb(M,s,z,F(9,8))
sharp=lb(M,s,z,F(1,8)+F(1,207))
assert M>F(159,10**8) and sharp>ordinary>0
assert lb(M,F(2),z,F(1,8)+F(1,207))<0
assert lb(bad,s,F(11152163,5000000),F(1,8)+F(1,207))<0
assert lb(M,s,z,F(15))<0
assert z-F(89217293,40000000)==F(3,40000000)
print(ordinary,sharp)
```

The respective conservative lower margins are approximately 1.1251209116792372e-6 and 1.5440818994770782e-6. All three adverse controls reject the claimed positive comparison: replacing the published seed with 2, using the failed larger endpoint with its own margin, or restoring the older loss exponent 14 with the original quotient cost. Failure of a sufficient test is not an upper bound or falsification of the corresponding mathematical endpoint.

## Remaining gate

This is a modular extraction refinement, not an independently reviewable closure of every modified physical hypothesis. The unchanged Lu construction is cited, but the full modified geometry, pooling, history-group count, and exact packet-to-physical interface still require integrated review; the earlier v1 six physical premises are not discharged. Current same-scope catalogue comparator on 20 December is 89217293/40000000 (2.230432325*, Tiruviluamala, 18 December). The old 2.2296496060029718 candidate is overtaken. No A-qualified submission, independent review, native admission, Lean certificate or Governor release is asserted. The catalogue's named-human verification requirement is not fulfilled by this autonomous computation. No new paid compute or existing job modification.