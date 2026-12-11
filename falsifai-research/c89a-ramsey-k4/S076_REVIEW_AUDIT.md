# Reviewer-oriented archive binding, 11 Dec 2026

This supplementary author-side audit does not change the frozen exact bound or replace the full density calculation. It provides a short independent structural check of the public inputs and historical exact outputs.

Using the actual seven pinned upstream permutations, the audit independently reconstructed their 128 vertex orbits (64 of size 20 and 64 of size 40). Both colours' 128 stored representative sums were bound to their actual representative IDs and multiplicities. All 1,920 modes were matched in order to the eight public witness shards and stored correction records.

For a simple undirected book support with E nonzero edges, vertex degrees d(v), and k tips connected nontrivially to both centres, the number of ordered closed four-walks is 2E + 4 sum_v binom(d(v),2) + 8 binom(k,2). The terms count a repeated edge, a wedge, and an injective 4-cycle, respectively. There are k triangles when the centre edge is nonzero and zero otherwise. These support counts do not use either density evaluator's walk traversal. All actual support totals matched: 49,417 amplitudes, 23,728 triangles, 2,713,450 closed four-walks, 47,360 supplied capacity keys including zero entries, 27,609 active class-mode incidences and 1,859,836 weighted labels. The four mutation controls in the results were rejected. Six additional orbit-row mutations were rejected in a separate structural pass.

The archived exact base and correction totals give the unchanged rational endpoint and strict upward rounding to 0.03013883499930435. Cross multiplication matches Iqbal's exact base fraction.

Run from this directory after downloading the upstream automorphisms file as in README.md:

    node verify_archive.cjs automorphisms.json .

The standalone Node filesystem wrapper has not been executed; the exact computational function was executed on the actual public inputs using a connector-side JavaScript environment. It checks Git blob identities when run as a CLI. This is a fast archive and geometry sanity check, not a fresh base recount, a fresh per-edge capacity check against R, external independent verification, native falsIF.ai receipt, or full Lean certification. Use the original and S075 full evaluators for density verification. The catalogue asterisk remains necessary.
