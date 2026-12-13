# Four-dimensional sphere packing — conditional research note

**Posted December 12, 2026. Work in progress; not a claimed mathematical record or a catalogue submission.**

Zach Sparks, falsIF.ai. GPT-6.2 assisted with mathematical derivations, independent source-pinned computational checking and assembly. Credit Kevin Li (Felpix-Studios/sphere-packing) for original scalar and typed radial certificates; Alexey Kravatskiy (alexlegeartis/SpherePackings) for inherited ridge geometry; Cohn, de Laat and Salmon for the established three-point literature. Earlier independent Claude checks were restricted to finite arithmetic and local lens derivations.

The target is unrestricted four-dimensional packing density below **0.627824214429**, conditional on full validated proof and reproducibility. The exact external provisional comparator is 953508762529962502477561014205553/1518750000000000000000000000000000 (approximately 0.62782469960820576); Tao's catalogue lists the Cohn/de Laat/Salmon degree-nine value 0.636107333 (display 0.636108). See https://teorth.github.io/optimizationproblems/constants/36a.html. The lower bound is pi²/16 from D4. This note does not assert priority over another mathematically verified result.

## Read and reproduce

Read proof-universal.md and its companion mathematical proofs. The no-special-credit route avoids the older special-credit dependencies. The exterior q is a cell-volume-weighted average, not a pointwise flag floor. All scripts and derived exterior reference output in this directory are independently authored materials; no third-party coefficient data are redistributed. The original source remains under its own terms.

Requirements: Node 22+ and Git. Obtain the original source lawfully at https://github.com/Felpix-Studios/sphere-packing, exact revision c575eb63575aa1634cbf98afc3a47627136a9fce. The verifiers reconstruct pinned Git blobs and check their hashes. Original ridge source: https://github.com/alexlegeartis/SpherePackings/blob/1cc7ad4f543d0efdd31a91181884f4fd85186869/research/d4-ridge-weighted-flags-20261202/README.md. Run:

```sh
node replay_all.cjs /path/to/upstream check
node replay_all.cjs /path/to/upstream all
```

Individual stages: psd, diagonal, onebody, pair, typed, assembly, exterior. Pair accepts far/low/inner/large/blend; typed accepts a pinned family filename, binding or extension. Do not treat a partial stage as full replay. The public package manifest checks byte identities and syntax.

## Evidence and outstanding limitations

Earlier actual-input component replays covered 30 typed families (192 signs, 481,886 subdivision nodes), 14 binding/extension signs (67,926 nodes), five scalar pair families (247,237 nodes), 14 scalar diagonal signs, 152 one-body endpoint checks, 69 scalar PSD blocks and 367 leading minors, and 32,316 exact finite assembly checks. This is not independent external full-theorem verification. The component functions were reexecuted, but the public standalone seven-stage dispatcher has not been executed in a clean checkout. Some companion proofs are edited extracts of earlier mathematical work; private operational records and obsolete alternative routes are omitted. Their linkage and the public reproducer require further review. Full substantive native falsIF.ai admission/execution, full Lean/kernel certification and Governor release have not been obtained for this theorem. No catalogue PR has been submitted for this conditional number; no established-record count is claimed.

This separate research-note branch is a temporary public review venue; it does not alter the catalogue's main branch or its bounds table.

## Bounded standalone replay and evidence capture

If the full command exceeds the available host window, use the new collector without altering any mathematical verifier. It derives **42 disjoint shards** from the pinned scope: five singleton stages, five scalar pair families, and 32 typed shards (30 families and two binding/extension adapters), totaling 206 required typed signs. Run on an authorized host with the original source checkout at the pinned commit and this clean package checkout. The collector runs the original `replay_all.cjs` in a real Node subprocess for each shard and retains stdout, stderr, exit code, timestamps, Git identities and SHA-256 hashes. It will not overwrite existing shard outputs. It checks exact expected endpoint and coverage fields; these integrity records are not authenticated native receipts or substitutes for inspecting the mathematical proof.

```sh
node replay_shards.cjs plan
node replay_shards.cjs selftest    # synthetic tests only
node replay_shards.cjs run /path/to/upstream /path/to/reports psd
# Repeat run with each key from plan; preserve completed outputs.
node replay_shards.cjs verify /path/to/upstream /path/to/reports
```

The 42-shard collector is independently authored replay infrastructure, not an additional certificate or an assertion that the actual upstream replay has succeeded. Its standalone CLI was tested with synthetic local Git repositories and synthetic stage outputs: 42 fixtures, 213 rejected internal mutations, plus rejection of tampered stdout, duplicate overwrite and missing shard in the CLI. No mathematical or native execution was inferred from those tests. No source coefficient data are included. Existing math source and script identities are unchanged.

## Public proof navigation

The universal assembly is in [proof-universal.md](proof-universal.md). Read [proof-typed-psd.md](proof-typed-psd.md), [proof-typed-soundness.md](proof-typed-soundness.md), [proof-onebody.md](proof-onebody.md) and [proof-extension.md](proof-extension.md) for the typed scope; [proof-scalar-psd.md](proof-scalar-psd.md), [proof-scalar-diagonal.md](proof-scalar-diagonal.md), [proof-scalar-tight.md](proof-scalar-tight.md), [proof-scalar-pair.md](proof-scalar-pair.md) and [proof-lens-derivatives.md](proof-lens-derivatives.md) for the scalar scope. The exterior chain is [proof-transition.md](proof-transition.md), [proof-extended-share.md](proof-extended-share.md), [proof-layer.md](proof-layer.md), [proof-moment.md](proof-moment.md) and [exterior-layer-reference.json](exterior-layer-reference.json). Historical names such as RESULT.json and verify.cjs in the proof excerpts refer to earlier internal audit artifacts; the public executable entry points and data are the files in PACKAGE_FILES.json. Historical six-family scalar PSD counts include an obsolete intermediate family; the live five-family dispatcher expects 69 blocks and 2,875 positive principal minors. This is a navigation and scope clarification, not new proof evidence.

## December 13 replay collector correction

Fresh source-pinned extraction and the public exact one-body verification function reproduced all 152 endpoint inequalities and the previously documented minimum positive margin. The original sharded collector's expected-margin literal had extra trailing zeros in its denominator and therefore rejected the correct one-body output, despite the synthetic tests passing. The literal is corrected; the old collector rejects the actual freshly computed output, the corrected collector accepts it and rejects the old value. All 30 finite assembly objective rows were also regenerated from the actual pinned source, and the exact assembly function reproduced all 17 branch ceilings and the same conditional endpoint. These were in-memory executions of the public computational functions using connector-fetched pinned source, not an actual clean-checkout Node/Git subprocess replay or native validation. No mathematical certificate or density claim changed. The note remains conditional; all 42 real standalone shards still require host execution.
