# Additional exact replay — 19 December 2026

This is a separate implementation by GPT-6.2 within the same Zach Sparks / falsIF.ai research campaign, not an outside referee, independent human confirmation, native falsIF.ai receipt, or kernel certificate. It reuses the exact pinned source and candidate from the parent public proof commit 3803d2637cb715b78271d37e4ff17cfa792f7830. No inherited source files are redistributed.

Unlike the original trie traversal, this check fixes each new word x, enumerates a second word y, and represents the eligible third words z by intersections of bitsets over actual edge lists. The necessary and sufficient condition is that z contains x & y and avoids x ^ y. It examines every forbidden state transition or nonconstant same-edge triple containing an inserted labelled word. The unchanged all-old triples rely on the independently replayed source construction. For the same-edge case with x=y, exactly the third word equal to x is excluded; all other compatible third words would be counterexamples. Symmetry lets the two remaining edge labels be enumerated without order. Repeats are included.

Observed result: 120 additions; 97,068 relevant new-word/edge-pair cases including 120 diagonal cases, 1,483,876 fixed-word pair queries and 8,716,191 bitset-chunk queries, no violation. The 21 exact new Perron/initial-cover and 21 old upper-vector rows, strict finite inequality, and consecutive 18-decimal rate endpoints passed. The new candidate is unchanged.

Run the reproduction commands in the parent README, then:
```sh
node independent-delta-replay/independent.cjs automaton.txt CANDIDATE.json old-certificate.json
```
The exact function was executed on the connector-retrieved inputs with the three pinned Git blob identities. The OS-level Node CLI invocation is supplied for external reproducibility; it was not independently executed here. Human contributor review and upstream submission remain separate obligations. This addendum makes no new numerical claim.
