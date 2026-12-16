# Public source-linked heterogeneous replay package — conditional

16 December 2026 — Zach Sparks, falsIF.ai; GPT-6.2-assisted mathematical research. Target: (K_G^{\mathbb C}>4378/3125=1.400960). **Stage C, not a proven record, accepted catalogue entry, human-reviewed or native/kernel-certified theorem.**

This supplement removes the previously private-only code and source metadata dependency from the S154 heterogeneous replay driver. It contains author-side algorithms, a discrete route selection, and authored minimal analytic witness parameters. It does **not** contain the upstream recipe coefficient arrays, original source data, or private archived moment arrays. Every source node, cap, grid, penalty and donor locator needed by the driver is reconstructed locally from the pinned lawful upstream source and the already public compact selection.

Credit Steven Heilman, Chris Jones and Giulio Malavolta (arXiv:2609.25462) for the Gaussian price approach, and Ali Uyar (DOI 10.5281/zenodo.24869134) for the Round 3 method and original verifier. Uyar reports (1.40095<K_G^{\mathbb C}) on December 5, 2026; the earlier source-attributed conditional 1.400956 comparator is preserved. Exact numerical endpoint differences are respectively 1/100000 and 1/250000, **not** established record improvements. Uyar's pinned repository licenses software MIT and manuscripts CC BY 4.0; underlying HJN-origin data rights remain separate. Obtain the source from its custodian, not from this package.

## Reproduction (public objects only)

Obtain Node.js, Git, Python 3 and SymPy for the moment check. Clone the public repositories, not the private research repository. The exact public supporting objects at commits `08cdc9b349b7b62a05c725ba753d7ff5845e1f74` (S144 preparation) and `72fc71e28c23937c9d644155265facd958ede99a` (seven earlier source-linked dependencies) are required. Fetch those commits from the public fork if the full clone does not already contain them. All seven file paths and blobs at the latter commit were freshly read and matched. The source is the exact [Uyar verifier](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/verify_r3.py), blob `7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc`, SHA256 `c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2`.

```sh
git clone https://github.com/zpsparks2026/optimizationproblems.git
git clone https://github.com/aliuyar1234/verified-math-bounds.git
git -C optimizationproblems checkout research/10b-source-linked-heterogeneous-export-20261216
git -C verified-math-bounds show f1705f2ac851a82d3098014261ec5cca8ad899a8:142-complex-grothendieck/verify_r3.py > verify_r3.py
REPO="$(cd optimizationproblems && pwd)"
DRIVER="$REPO/research-artifacts/falsifai-10b/strong/composition/s154-public/reconstruct.mjs"
node "$DRIVER" "$PWD/verify_r3.py" "$REPO" "$PWD/preflight-new" --preflight
node "$DRIVER" "$PWD/verify_r3.py" "$REPO" "$PWD/analytic-new" --analytic
```

Use a fresh output directory each time. The source hash, two public bundle hashes, embedded code hashes, compact driver and prior input hashes are enforced. The new script includes `--keys=...` for an explicit set of nonanalytic keys and `--execute-all` for the whole selected replay; the latter is computationally expensive and should only be run on an authorized existing host after reconciling actual worker reservations and available resources. Do not use Python -O. Do not redistribute upstream data or raw outputs with unresolved rights.

## Actual evidence and remaining gates

- The exported [authored components](authored-components.json) and [analytic components](analytic-components.json) were read back byte-identically. The exact public reconstruction function was executed against the lawful source, and all 2,206 selected manifest keys and their required grid and donor identities matched the private historical manifest; all 16 analytic source node/cap/penalty identities matched. Omission, grid alteration, donor substitution and duplication were rejected.
- [Cover reconstruction result](COVER-RECONSTRUCTION-RESULT.json): actual fresh source-linked scalar cover and majorant computation via the public functions, then exact match of every selected cap, scale, node, weight locator and route with the reconstructed heterogeneous plan. 2,206 roots, 938 distinct physical weight tasks, seven increased and two decreased caps, 16 analytic routes; strict scalar slack 445731151101451/21890000000000000000000000. Five deliberately incorrect cover bindings rejected.
- [Analytic reconstruction result](ANALYTIC-RECONSTRUCTION-RESULT.json): actual exact replay of all 16 minimal authored analytic witnesses with the newly reconstructed source metadata. All exact prior interval endpoints matched; all 16 lowered-cap controls rejected. Minimum strict lower margin at least 202927727/10^15. The negative gap values constructed in the runner are selection sentinels only, not numerical evidence; the exact drivers establish the margins independently.
- Historical separate physical evidence accounts for 938 tasks and 2,190 selected price gates, with all selected numerical dependencies accounted for. This export does not repeat those calculations or treat component counts as a full theorem. The standalone filesystem CLI and its full physical execution have not been run in this invocation; the author-side pure functions have. Network DNS in the local execution environment blocked the public checkout. Native receipt and Governor disposition are absent.

The [earlier analytic composition](../README.md), [S138 mathematical review](../s138/COMPOSITION-REVIEW.md), and [S144 reduced-cover note](../s144/README.md) explain the universal moment/sector argument, scalar prices and finite-matrix transfer. The present selected proposition is (O_{sel}), not all 3,173 original prices; do not infer it merely from Uyar's reported final endpoint. A human contributor must review the actual interval enclosure and tail arithmetic, Schur implication, exact cover and all universal moment/sector/transfer hypotheses and verify sources before a catalogue submission under the current contribution policy. Genuine human review is not a new owner-authorization request or a blanket Lean gate. A starred bound requires a complete mathematical proof, not a stronger conditional number. No new qualifying NSF record or upstream PR is asserted.
