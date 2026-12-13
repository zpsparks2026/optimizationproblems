# Exact matching-relaxation maximum and triangle-aware bound for a 7/15 pivot window

Zach Sparks, falsIF.ai; GPT-6.2 research assistance. 13 December 2026 UTC. Scoped ordinary integer-certificate result; independent review and native falsIF.ai/Lean certification pending. **Not a cap-set capacity bound or record.**

## Statement
Use the one-zero pivot coefficient of ZeHua Lu, arXiv:2611.30110v1, Appendix C.5, with deficit r=7 and width w=15. On the 15-element Boolean lattice, allow incidences H to U=H∪{t}, |H|≤7, with distinct lower and upper ends. Ignoring directed triangles, the exact largest coefficient is

117114398727290393675621794132745256960 / 2^128 (approximately 0.344168285259697).

For matchings excluding directed triangles as required by the construction in Appendix C.1, the coefficient satisfies

e_{7,15} ≤ 109564288708262507264062026573699612672 / 2^128 < 0.322.

The second number is an upper certificate, not the optimum of the triangle-free problem. It does not apply to other window sizes, modified physical recovery rules, reader acceptance probabilities, or asymptotic cap-set capacity.

## Integer edge weights
If k=|H|, the pivot-mask probability is the product of the pivot factors (2^(7-j)-1), j=0,...,k-1, and a dyadic denominator. Its exponent is the sum of row deficits, equal to (7-k)15+sum(H) because pivot h decreases subsequent deficits on 15-h rows. Writing U=H∪{t} and i=|{h∈H:h<t}|, the new-pivot factor is 255/256 times 2^(-t+i). Therefore the coefficient numerator of an incidence at denominator 2^128 is

W(H,U)=255 · ∏_{j=0}^{k-1}(2^(7-j)-1) · 2^(128-(7-k)15-sum(U)+i-8).

All exponents are nonnegative. The ranks separate because every incidence increases rank by exactly one, and the two roles of a vertex are distinct in this bipartite matching problem.

## Exact dual certificate
For each rank assign nonnegative integer lower prices A_H and upper prices B_U. Each edge obeying W(H,U)≤A_H+B_U has total matching weight at most sum(A)+sum(B), by uniqueness of endpoints. To attain equality in the unrestricted relaxation, scan the bits of H in increasing row order, pairing each 1 with the last unmatched previous 0 when available; match H to the upper obtained by changing the first unpaired 0 to 1. The checker exhaustively verifies injectivity and constructs prices using difference constraints B_V≥B_M(H)+W(H,V)-W(H,M(H)), starting from zero. The final lower price is max(0,max_U(W(H,U)-B_U)). Equality with this matching is checked in exact arithmetic at every rank; no theorem about optimality of the construction for other parameters is assumed.

For a forbidden directed triangle T of three edges with distinct lower/upper ends, at most two of the edges can be selected. Give each such triangle a nonnegative integer price L_T. If W(H,U)≤A_H+B_U+sum_{T containing (H,U)}L_T, then every triangle-free matching has weight at most sum(A)+sum(B)+2sum(L). This follows by summing the inequality over its chosen edges. Our certificate uses 601 nonzero upper prices and 336 nonzero triangle prices in rank 7, in units of 2^105. The verifier validates the actual triangle incidences, reconstructs all 51,480 rank-7 inequalities by integer residual maxima, and combines them with the unrestricted exact maxima for ranks 0–6. The other 148,620 rank-incidence inequalities are checked by the exact unrestricted proof. The certificate was discovered using floating-point sparse matching and LP dual search, then compressed by rounding prices down and recomputing lower prices exactly. Neither the solver nor its optimality status is trusted by the proof.

## Reproduction
Use Python 3.10 or later, **without** the -O flag. Run:

    python3 public_verify.py

The standard-library-only checker regenerates every possible incidence, checks both stated rational values, checks the compact data hash, and refuses six deliberately malformed dual certificates. It imports no original matching table, reader data, or third-party code. The expected relaxed numerator is 117114398727290393675621794132745256960; triangle-aware numerator 109564288708262507264062026573699612672; denominator 340282366920938463463374607431768211456. Compact decoded bytes SHA-256: 2a5a44568a1669c5a398ddb83e08808012fc1ff1e2d86e7e9c8ef74eb461eda6. The code and compact file were executed together locally with exact integer checks. No independent replay, native receipt, Governor release, or novelty claim is asserted.

Source: ZeHua Lu, [A Constructive Lower Bound for the Growth Constant of Ternary Cap Sets](https://arxiv.org/html/2611.30110v1), Appendix C.1 and C.5 (2026). This note derives and certifies a finite optimization relaxation of that framework and does not reproduce its supplementary tables. The certificate is independently generated from the mathematical formula.
