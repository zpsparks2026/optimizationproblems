# Finite scalar-height transfer supplement, 2026-12-15
Zach Sparks / falsIF.ai, with GPT-6.2 assistance. This is a scoped ordinary arithmetic proof and draft Lean formalization, not a native receipt or complete cap-set capacity proof. Original source-bound finite law, physical geometry, and macro trace remain distinct prerequisites. No third-party source tables included.

Reproduce with the exact previously published derived `direct_results.json` included here:

```
python3 check_cycle_ledger.py direct_results.json > cycle_results.json
python3 check_cycle_ledger.py direct_results.json > cycle_replay.json
cmp cycle_results.json cycle_replay.json
node replay_bottom_up.js direct_results.json cycle_results.json > bottom_up_results.json
sha256sum -c SHA256SUMS
```

For the separately admitted formal route only: use Lean 4.36.0 and Mathlib fc4f59e577feb1a4956671bc04ac18aaaf8cd842, qualify the Mathlib import, then `lake env lean FiniteScalarHeight.lean`. The module has **not** been compiled in this session. Its explicit weighted recursion premises must subsequently be discharged using actual source-bound cap constructions; neither compilation of this interface nor an axiom report would prove the full capacity endpoint by itself.

Source: https://github.com/zpsparks2026/optimizationproblems/tree/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite
