# A frame-variance exclusion for a 43-point code in dimension five

Zach Sparks — falsIF.ai; research and independent arithmetic replay assisted by GPT-6.2. 2026-12-14.

**Scope and provenance.** This is a public, self-contained conventional proof of the previously obtained internal S44 certificate (not a newly discovered bound, not an unrestricted kissing-number record). The rational polynomial coefficients are from the owner's archived S44 research, rechecked independently here. The checker is newly authored and does not require or redistribute the archived optimizer inputs. No claim of novelty or external verification. Native admission/replay and full Lean certification of this theorem remain outstanding; no Governor release is claimed.

## Theorem

Let x_1,...,x_43 be unit vectors in R^5, with inner products at most 1/2 for distinct vectors. Let M=sum_i x_i x_i^T, Q=tr((M-(43/5)I)^2), and C the number of unordered distinct pairs having inner product at most -99/100. Then

    Q + (56222271/100000000) C <= 381127963/31250000.

In particular C >= 6 implies Q <= 2205689639/250000000 = 8.822758556 < 9. Thus the high-variance/six-near-pair stratum is empty. Other strata remain unresolved, and this does not establish tau_5 <= 42.

## Proof

Use normalized Gegenbauer polynomials P_k for S^4, with P_0=1, P_1=t and P_(k+1)=((2k+3)t P_k-k P_(k-1))/(k+3). The classical spherical-harmonic addition theorem gives H_k=sum_(i,j) P_k(x_i dot x_j)>=0 for every k. P_2=(5t^2-1)/4, so H_2=5Q/4. (Expand the trace; sum_(i,j)(x_i dot x_j)^2=tr(M^2).)

Let c0=-2641199/25000000, w=56222271/100000000, and nonzero coefficients c_k as in verify.py. They are nonnegative. On -1<=t<=1/2 the following inequality holds:

    P_2(t)+sum_k c_k P_k(t)+(5w/8) 1[t<=-99/100] <= c0.

For its exact polynomial proof, on [-1,-99/100] subtract the left side with the indicator equal to one; on [-99/100,1/2] subtract it with the indicator zero. The stronger first case covers the threshold itself. The checker constructs rational Bernstein coefficients on a recursively subdivided closed cover. For a polynomial p(l+(u-l)s)=sum_j a_j s^j of degree d, its Bernstein coefficients are b_i=sum_(j<=i) a_j binom(i,j)/binom(d,j); because the Bernstein basis is nonnegative and sums to one on [0,1], min_i b_i>0 proves positivity on the entire interval. The checker establishes all coefficients positive on 22 leaves with exact Fraction arithmetic, checks cover continuity, and rejects an increased bonus via a threshold counterexample. It checks the numerical identities without relying on a sampled inequality.

Sum the displayed inequality over unordered distinct pairs. Since sum_(i<j)P_k=(H_k-43)/2 and H_k>=0, multiplication by 8/5 yields

    Q + w C <= (4/5)*43*(1+sum_k c_k) + (8/5)*binom(43,2)*c0
             = 381127963/31250000.

The last inequality follows by substituting C>=6, because w>0. This completes the conventional scoped proof.

## Reproduction

Run `python verify.py` (standard library only). The locally observed output was:

```
leaves 22 minimum Bernstein coefficient 125690438768572197782744590457471476327465397/495848480701312747438080000000000000000000000000000
U 381127963/31250000 Q cap at C>=6 2205689639/250000000 strict gap 44310361/250000000
```

Classical source: Delsarte, Goethals and Seidel, Spherical codes and designs (1977); Bachoc and Vallentin, New upper bounds for kissing numbers from semidefinite programming (2008), addition formula (4). For comparison, Tejasvi Singh Tomar's 2026 preprint reports an unrestricted upper bound 43; the Tao catalogue lists 40–44. This note claims neither a competitive unrestricted result nor a formal verification of the classical addition theorem.
