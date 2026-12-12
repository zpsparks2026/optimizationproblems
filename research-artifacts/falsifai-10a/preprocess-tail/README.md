# P161 localized tail research note — 2026-12-12

**Conditional research only; not a new Grothendieck record or a verified upper bound.** Zach Sparks / falsIF.ai, GPT-6.2 assisted. The comparator is Du's catalogue-listed 1.77966891* (Tao PR #717, merged 2026-12-12). See [Tao #10a](https://teorth.github.io/optimizationproblems/constants/10a.html). We use the same threshold as Bo Peng, [arXiv:2610.24417v1](https://arxiv.org/html/2610.24417v1), CC BY 4.0, crediting Junyu Ren's original construction. The degree-161 preprocessing polynomial is independently generated; the numerical head is not certified. No Du source/data is redistributed.

The conditional mathematical argument is in PROOF.md. The inputs are our earlier derived energy and allowance archives, not the original Peng ancillary array. Exact source-to-energy review remains an explicit hypothesis. No native/Lean certification or Governor release claimed.

## Reproduction
Fetch these three exact public inputs (retain raw bytes):
- [gate_input.json](https://github.com/zpsparks2026/optimizationproblems/blob/c53392969bab9f221e37f317ee2ea6362b14a43b/research-artifacts/falsifai-10a/fresh-panel/gate_input.json)
- [fresh_all70.tsv](https://github.com/zpsparks2026/optimizationproblems/blob/7e8e20c893797f9aa3661f764aacfee25d2c486f/research-artifacts/falsifai-10a/panel-bridge/fresh_all70.tsv)
- [FRESH_ANALYTIC_ALLOWANCE.json](https://github.com/zpsparks2026/optimizationproblems/blob/7e8e20c893797f9aa3661f764aacfee25d2c486f/research-artifacts/falsifai-10a/panel-bridge/FRESH_ANALYTIC_ALLOWANCE.json)

```
node near_replay.mjs gate_input.json fresh_all70.tsv FRESH_ANALYTIC_ALLOWANCE.json candidate161.json > regenerated_caps.json
python coarse_tail.py regenerated_caps.json
```
Use assertions-enabled Python. Alternatively run the latter command on the archived near_caps.json. The exact JS core and exact Python arithmetic were executed separately; the new OS adapters with full file input have not yet been tested together. The result concerns the entire tail after N, not the unknown coefficient objective through N. No catalogue submission requested.
