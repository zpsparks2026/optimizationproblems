# Replay and native handoff

No third-party input data are required for these three independently authored checkers. The source definitions are linked and pinned in PROOF.md. Run with Python 3 and Node:

```
python3 -I -B verify_exceptional.py > replay-python.json
cmp replay-python.json result.json
python3 -I -B -O verify_exceptional.py | cmp - result.json
node verify_columns.cjs > replay-node.json
cmp replay-node.json result-columns.json
node verify_columns.cjs | cmp - result-columns.json
python3 -I -B lift_counterexample.py > replay-lift.json
cmp replay-lift.json lift-result.json
python3 -I -B -O lift_counterexample.py | cmp - lift-result.json
```

The normal/optimized Python and repeated Node local runs passed. All six shared summary fields of the Python and Node classification match. These are local exact computational checks, not native falsIF.ai receipts. The word-lifting script is callable with arbitrary valid coordinate sets; the default run uses representatives for each cardinality at width 131.

`TernaryInterface.lean` is an uncompiled arithmetic-core draft. On an independently reviewed/admitted existing full-project route, pin Lean 4.36.0 and Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, independently qualify the Mathlib import and exact proof profile, and execute `lake env lean TernaryInterface.lean` in the qualified project. Capture compiler output and every printed axiom set, fix failures if any; prove the list/word-to-count bridge and bind the actual C/L/U statements in the integrated source theorem. There is no local Lean/lake binary. Do not interpret local checks or an isolated arithmetic module as a native release or complete capacity proof. Preserve the actual full-project plan hashes and independent admission, budget and Governor scope; no dispatch was performed here.
