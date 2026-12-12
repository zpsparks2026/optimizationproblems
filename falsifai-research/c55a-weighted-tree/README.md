# Acyclic chromatic index: exact weighted-tree supersolution at gamma = 1.0477660839

**Conditional research note — 2026-12-12. Zach Sparks / falsIF.ai; AI-assisted author-side computation.** This is not an unconditional new bound, a catalogue submission, an independent external verification, a Lean proof, or a native falsIF.ai/Governor release. It preserves a finite calculation from the 2026-12-09 S001 research and adds a separately implemented coordinator replay. No third-party data or code is redistributed.

## Claim and scope

For the weighted unordered rooted-tree generating function in Rex's refinement of the Kirousis–Livieratos–Singh (KLS) witness-forest method, let T(z,A) count trees with every internal outdegree even and at least four, weighted by z per vertex and A per internal vertex. The following exact rational parameters establish T(z,A) <= y:

- gamma = 1.0477660839
- z = 0.614961326929781285297807452349
- A = 1.551986211833792603350480625940
- y = 1.2390251
- r = 69/100, N = 101, J = 90.

Write q = 1-exp(-1/gamma), a = 1/(gamma*q). The interval calculation verifies z > q, A > a, and z^4 A < r^4. Conditional on the KLS probability estimate and its applicability to the weighted unordered witness-forest transfer of Rex (including the palette/termination argument), this yields C_55 <= 2+gamma = 3.0477660839. It is exactly 1/10^10 smaller than Feng's registered certified endpoint 3.047766084*. This is a comparison of stated endpoints, not a claim about the optimum of Feng's method. The inherited combinatorial transfer has not been fully independently reviewed here; no unconditional record claim is made.

## Mathematical certificate for the generating-function statement

If t(n,i) counts the indicated trees, then each tree has n odd and i <= (n-1)/4. With p_j = T(z^j,A^j), the multiset cycle-index formula gives

T(z,A) = z(1 + A Psi(p_1,p_2,...)),

where Psi is the sum of the cycle indices of symmetric groups of even degree >=4. Equivalently, for E=sum_{even j>=2} p_j/j and O=sum_{odd j>=3} p_j/j,

Psi = exp(E) cosh(p_1+O) - 1 - (p_1^2+p_2)/2.

Its power-series coefficients in the variables p_j are nonnegative.

The finite counts through n=101 are computed from exact multiset enumeration. The original JS implementation uses the integer Euler-transform recurrence; the separate Python replay constructs the product of (1-u^n v^i)^(-t(n,i)) over already determined types, together with its parity-signed counterpart (1+u^n v^i)^(-t(n,i)). The half-sum selects even child counts; subtract the two-child multiset coefficient and add a root, with a single leaf as the starting case. This is inductive because children have fewer vertices than the parent.

For 2<=j<=J put
X_j = sum_{n<=N,i} t(n,i) z^(jn) A^(ji) + y r^((j-1)(N+2)).
For j>J put X_j = X_2 r^(j-2).
Under the induction hypothesis that the height-truncated T is at most y, the structural inequality i <= (n-1)/4 and z A^(1/4)<r bound each omitted size term, using n>=N+2 for odd n. They also bound every j>J term by the stated geometric expression. For the even/odd sums the tail starting at k is at most X_2 r^(k-2)/(k(1-r^2)). Consequently the map at p_1=y and p_j=X_j majorizes the next height-truncation evaluation. Nonnegative cycle-index coefficients justify this substitution. A positive supersolution margin proves the bound on each height truncation and hence by monotone convergence on T.

All interval calculations use integers at scale 10^45, with outward rounding on multiplication and division. For exp(x), 0<=x<=4, the first 101 Taylor terms (indices 0 through 100) are enclosed, and the omitted positive tail is bounded by twice term 101 since successive ratios are at most 4/102. For small z^j, grouping z^(jn) A^(ji) as (z^j)^(n-4i) ((z^j)^4 A^j)^i avoids severe interval inflation.

The coordinator's Python run returned:
```
counts 626 control {1: 1, 2: 1}
margin (147922619743886329173918317752725270, 147922834827490720527162119945837972) scale 1000000000000000000000000000000000000000000000 PASS True
```
Thus the lower margin exceeds 1.4792261974e-10. The upper endpoint is an enclosure of the deliberately relaxed supersolution calculation, not a sharp value of T. An initial independent run using ungrouped powers suffered interval inflation and was repaired by the exact monomial regrouping above; the final run completed.

## Conditional transfer and attribution

If the KLS witness-forest probability estimate holds in the needed form, each internal node of outdegree d contributes gamma^(-1) q^(d-1). For a tree, sum of outdegrees is n-1, so the product equals a^i q^(n-1). For any fixed number of roots, convergence of T(z,A) with A>a and z>q implies exponential decay of the weighted forest sum by the coefficient bound from T(z,A)^r (here the number of roots is fixed for the graph, not the geometric majorant r above). The remaining probability/algorithm transfer is exactly the cited KLS/Rex premise. This note establishes the new scalar/tree certificate, not an independent proof of those inherited assumptions.

- KLS, arXiv:2602.14859v1: https://arxiv.org/abs/2602.14859v1 (especially Lemma 7 and its algorithmic context).
- Rex, weighted tree method, pinned ef9e2301be6460972904ac895094855d99619411: https://github.com/rexmhall09/acyclic-chromatic-index-bound/tree/ef9e2301be6460972904ac895094855d99619411 (Lemmas A and C).
- Feng, 2026-12-08, pinned 9c7f4d3e0305c7063f2f15064fa77a30acb8915b: https://github.com/kelvinfkr/tao-55a-certificate-20261208/tree/9c7f4d3e0305c7063f2f15064fa77a30acb8915b; catalogue PR #623: https://github.com/teorth/optimizationproblems/pull/623.
- Catalogue: https://teorth.github.io/optimizationproblems/constants/55a.html (3.047766084* at review).

## Reproduction and status

Run `python3 check55.py` (without -O) for the multiset-product replay, or `node replay.js` for the original integer recurrence and stronger-threshold controls. Both are author-side code; the Python program was newly executed on 2026-12-12. The original JS code is the own research file preserved from private checkpoint 047050a70fb6c527dd7d002d0a58b3f7316bb799, not copied from a competitor. The locally executed Python file has SHA-256 403f5ee780193872fc3fbba6b60a656d497df7358a9aa19fb230d3ad06bd77e5. The source is provided without any private data, third-party certificate or credential.

No candidate-scoped native execution receipt, independent admission, formal kernel result, Governor release, third-party independent replay, or human catalogue-contributor verification is asserted. Initial unconditional record submission remains on hold for review of the inherited probability and algorithmic transfer and external contributor requirements. No upstream pull request was opened for this conditional note.
