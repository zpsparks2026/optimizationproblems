# Global regularity and exact guard supplement — 14 December 2026

Category C conditional research supplement by Zach Sparks, falsIF.ai, mathematical exploration and exact arithmetic by GPT-6.2. Credits G. Du and Gu for the base kernel and renewal construction. **Not a record submission or native/kernel verification.**

The new scoped global radius theorem and exact guards close the boundary regularity/Parseval seam without assuming differentiability from absolute summability. All 2048 original panel domains pass exact interval guards, after splitting the one coarse radial guard into two children. This verifies domain coverage, not derivative magnitudes. See PROOF.md.

Reconstruct using Du's checkout at ed68015ea7e61bdfcbac35adeb7af9b971d92245. No third-party source files redistributed. Run:

```sh
node guards.mjs /path/to/Du/upper-bound-exact > GUARDS.json
# Expected exit 2, exactly one coarse guard needs repair; other 2047 pass.
node repair.mjs /path/to/Du/upper-bound-exact GUARDS.json
python3 -I -B fallback_budget.py
```

The exact same-scope comparator is Gu's underlying expression, approximately 1.779668558033518943, not only its rounded published 1.77966856. The old fallback 1.7796685599 is **not** a competitive improvement over that expression. Use instead the conservative fallback K<1.7796685580 conditional on C4<=828056, still with complete actual head and derivative premises. Parent 1.7796685552 (827197) and tight 1.7796685465 (824529) remain unchanged. The separate exact rational budget calculation was executed locally using the same constants and exact comparator. The corrected direct_rms.py uses the new cap.

Only on an independently admitted existing execution route after recovering any already available receipts:
```sh
python3 -I -B direct_rms.py /path/to/Du/upper-bound-exact parent
python3 -I -B ../source_validate.py /path/to/Du/upper-bound-exact head --threads 1 --fresh-out fresh-head.json
node fresh_close.mjs /path/to/Du/upper-bound-exact fresh-head.json 827197
```
If fresh head intervals overlap but extend outside the stored hull, the fresh-only closure can avoid an unnecessary containment gate: once the actual fresh physical intervals are established, the exact bound is evaluated from those intervals alone. The existing source_validate.py saves fresh output before its separate containment check. If the source engine itself rejects disjoint intervals, inspect the discrepancy and do not claim acceptance. fresh_close.mjs records the supplied head SHA-256 and computes only conditional arithmetic; it cannot authenticate the origin or validity of the head file or derivative cap. It passed six tests using the two stored arrays separately as stand-ins and three caps; rejected parity and widened-head controls. No fresh numerical head or actual FLINT derivative execution has occurred here.

A source-matched fresh head, projected error E_head, 102 integral moments, 890 Loewner envelopes and exact aggregate derivative proof remain outstanding. No Governor release, record count, catalogue PR, paid resource or new execution admission. 
