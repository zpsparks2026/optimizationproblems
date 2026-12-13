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
