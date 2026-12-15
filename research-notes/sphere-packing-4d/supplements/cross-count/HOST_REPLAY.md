# Executable 35-shard source-to-endpoint route (conditional research supplement)

December 15, 2026. Zach Sparks, falsIF.ai, with GPT-6.2 implementation and mathematical review. Inherited typed and scalar witnesses: Kevin Li (Felpix-Studios/sphere-packing). Inherited ridge geometry: Alexey Kravatskiy. This is the independently authored, source-pinned host adapter for the [cross-count proof](README.md) and [single-share cubic certificate](../single-share-cubic/README.md). It does not distribute third-party witness data. It is NOT an established density record, catalogue submission, complete fresh standalone run, native falsIF.ai receipt, Lean certification or Governor release.

Four scripts are copied byte-identically from the research evidence checkpoint; retain them together. They pin the original source files and require exact Git checkouts. A clean standalone host execution is outstanding; earlier function-level computational tests do not establish it.

## Reproduce on an ordinary authorized host

Requirements: Node.js >=22, Git, the already specified source checkouts, enough local CPU and disk. Choose one route; reuse genuine completed reports only after independent provenance and integrity checks. Do not duplicate active jobs. No native admission or platform authorization is conferred by these instructions.

Prepare four separate clean detached worktrees (absolute directory names below are examples):

| Directory | Repository | Commit |
|---|---|---|
| /work/base | https://github.com/zpsparks2026/optimizationproblems | c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1 |
| /work/upstream | https://github.com/Felpix-Studios/sphere-packing | c575eb63575aa1634cbf98afc3a47627136a9fce |
| /work/hybrid | https://github.com/zpsparks2026/optimizationproblems | f78301cde9a96d22c65f55aa5bd9a7015733d0d8 |
| /work/cubic | https://github.com/zpsparks2026/optimizationproblems | 65cac4f83be5833c863974276393f7898b6e3509 |

Use the package subdirectories, **not** the repository roots, for base, hybrid and cubic. From this supplement directory, run:

```sh
mkdir -p /work/reports
BASE=/work/base/research-notes/sphere-packing-4d
UP=/work/upstream
HYBRID=/work/hybrid/research-notes/sphere-packing-4d/supplements/hybrid-direct
CUBIC=/work/cubic/research-notes/sphere-packing-4d/supplements/single-share-cubic
node cross_host.cjs plan "$BASE" "$UP" "$HYBRID" "$CUBIC" /work/reports /work/fresh-output
node cross_host.cjs run "$BASE" "$UP" "$HYBRID" "$CUBIC" /work/reports /work/fresh-output
```

The final output directory must not exist. Preserve every actual stdout, stderr and receipt, the geometry outputs, direct assembly output and integrated-summary.json. A partial report or existing lock is an explicit blocker; reconcile actual job ownership before resuming and never steal a lock. Do not treat a hash-consistent report as proof that an execution actually happened: hashes and metadata check consistency, not independent provenance. Fresh execution on an independently observed host is preferred. The reports include source-derived projections; do not redistribute third-party data unless licensed.

Expected scope on a successful genuine run: 35 retained common shards, 186 typed signs, seven uniform signs, 33 type00 angular signs, ordinary000 complete tree, nine cross-count replacements, 15,485 finite profiles, 17 bounding classes, exact crop L=278863530999534667/85899345920000000, and strict conditional endpoint <0.627821604210. Omitting two typed families is valid only with the integrated substitutions; omitted signs are not marked passed.

The source/theorem review must still address full continuous coverage, sign directions, PSD/one-body, all count classes, exterior geometry and unrestricted density transfer in the linked proofs, as well as human contributor review required for catalogue submission. Current external reported benchmark (Dec 13, 2026): Hashimoto 0.6278220686657682, secondary listing https://leapsinbounds.org/constants/sphere-packing-4/; no independent confirmation of his primary proof here. No claim that a successful ordinary run itself confers native or independent certification.
