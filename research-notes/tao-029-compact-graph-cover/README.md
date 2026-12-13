# Exact categorical cover for four-point kissing-number pricing

Zach Sparks — falsIF.ai. December 12, 2026.

**Scope.** This is a supplementary algorithmic certificate for a specified threshold partition of the four-point Gram domain, not an improved kissing-number bound or a solution of Tao catalogue problem 29. In particular, it does not establish that a 43-point code is impossible. Candidate generation and exact local replay used GPT-6.2; full native falsIF.ai admission, execution, independent external verification and Lean kernel certification are pending. No Governor release is asserted.

## Geometric transfer

For four distinct unit vectors from a kissing configuration, every off-diagonal inner product is at most 1/2. Write a=4312/5000 and b=87/100. Mark a weak edge if its inner product is at most -a and a strong edge if at most -b (strong edges are a subset of weak edges). These are inherited S47/S48 graph constraints, not a novelty claim.

* A weak vertex cannot have three weak neighbors: the squared norm of their sum is at most 6, while projection on the vertex forces it to be at least 9a²>6.
* A strong edge cannot share a vertex with any other weak edge: the squared norm of the two neighbors' sum is at most 3, while projection forces at least (a+b)²>3.
* A weak triangle would have squared sum at most 3-6a<0.
* A weak four-cycle would have squared sum at most 6-8a<0, using the two remaining pairwise inner products at most 1/2.

Thus in a four-vertex induced weak graph the components are paths, with strong edges only in isolated two-vertex components. Of the 3^6=729 assignments of no edge / weak only / strong to the six unordered pairs, exactly 49 pass these necessary conditions: one empty graph, 12 one-edge labels, 24 two-edge labels and 12 three-edge paths. This is a necessary combinatorial condition, not a sufficient Gram realizability condition.

## Continuous cover and exact finite certificate

Use denominator 10000 to specify the following cut endpoints for each real inner product, retaining the continuous domain [-1,1/2] rather than sampling it:

```
-10000 -9950 -9900 -9700 -9500 -9000 -8700 -8624 -5000 -4900 0 4000 5000
```

A category records the truth value of every comparison t <= cut/10000. There are 13 distinct categories on the full interval (including the singleton at -1). Adjacent point/open categories having the same comparison flags can be represented by the closed hull of their union. When pricing a polynomial, bounding it on that closed hull is sound; it may overestimate and cannot omit an actual point. The category is still interpreted using its own original flags, not the flag of a different category at an endpoint. The two graph cut endpoints are included, so every category has a fixed edge type.

For any rectangular six-coordinate box, count how many distinct comparison categories of each edge type meet each interval. Sum, over the 49 admissible labeled weak graphs, the products of the six appropriate category counts. This is an exact count of the remaining categorical states before further Gram PSD pruning. Subdividing a closed interval at a strict interior point yields two closed intervals whose union is the original interval. The supplied binary tree is checked by this rule at every split. Boundary duplication between leaves is allowed; no gap is permitted.

| Quantity | Exact result |
|---|---:|
| Full rectangular category count before graph pruning | 4,826,809 |
| After necessary graph pruning | 294,625 |
| Binary tree nodes / leaves | 513 / 257 |
| Maximum tree depth | 9 |
| Largest remaining count in a leaf | 4,032 |
| Sum of per-leaf counts (with boundary duplication) | 823,088 |

The attached certificate and standalone verifier establish that the entire continuous six-coordinate rectangle can be covered by 257 closed boxes with no leaf requiring more than 4,032 of these categorical states. A dual whose categorical thresholds are a subset of the specified thresholds and include the graph cuts can reuse the cover: coarsening flags cannot increase the count of states of any edge type. Additional threshold cuts require rechecking or refining the cover. This result does not assert that any of the leaves has a strictly separating dual, nor that the five unresolved fixed-cardinality branches are excluded.

## Replay

Run Node.js (BigInt support required):

```sh
node verify.js cover.json
```

The verifier uses only integer comparisons, exhaustive graph-label enumeration, and the explicit cover. It is separate from the generator and needs no optimizer or private data. The earlier continuum pricing architecture is documented at [the pinned supplementary note](https://github.com/zpsparks2026/optimizationproblems/blob/c76e60c77d688b4e57a1c04244cc5576d3e9a380/research-notes/tao-029-continuum-pricing/README.md). This package does not reproduce any third-party coordinate data or the private historical optimization archives. The current reported unrestricted upper bound remains Tomar's 43 ([preprint](https://www.mefyi.com/papers/kissing-numbers-five-seven/), first posted October 27, 2026); the catalogue [problem 29](https://teorth.github.io/optimizationproblems/constants/29a.html) still displays 44. No same-scope record or catalogue submission is claimed.
