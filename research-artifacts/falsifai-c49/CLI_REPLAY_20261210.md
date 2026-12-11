# Author-side standalone CLI replay — 10 December 2026 (US Central)

This addendum updates the execution status in the original pinned computational proof at [299d5c0](https://github.com/zpsparks2026/optimizationproblems/tree/299d5c0aa9937e8c3c4b5fce71db942a59e25c5f/research-artifacts/falsifai-c49). It records the actual later standalone replay; the original proof, checker, delta and result file remain byte-for-byte unchanged.

The previously unexecuted file-reading and raw-source-pin wrapper was executed by the author-side research workflow in a local container, Node v22.16.0, with the exact upstream source retrieved from its original author via GitHub. All three input Git blob identities were independently checked before execution.

| Input | Bytes | SHA-256 |
| --- | ---: | --- |
| base-c49.json (original source, obtained separately) | 21414 | f7b72bce9e93dd3d06d15270594cec65e3ea8beb8a67c0450fe7b055f35087b4 |
| verify.cjs | 5207 | c06abaf43579a18ef70e7e4af1bd710b7a93c6ec49bbdb765153bb7cc9dc64a5 |
| delta.json | 5694 | 9b0d2626a51cd34431b3855680facb68b7109d14dfb5e924f55a5c4519bfb769 |

Original source: [Röhrig, pinned 812a0aa](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/812a0aa62e5ca32d6c3d09efa98045dca0bc6489/certificates/c49.json), Git blob 38bd6333b242a63ee301e3c09f71071bdb4c0308. No original source bytes are redistributed in this addendum.

Command (from original proof directory, with the separately retrieved source):
```sh
/usr/bin/time -f 'elapsed=%e seconds max_rss=%M KiB exit=%x' -o replay-time.txt timeout 120 node verify.cjs base-c49.json > replay.json 2> replay.err
```

Observed exit 0, elapsed 0.74 seconds, peak RSS 40332 KiB, empty stderr. Stdout SHA-256: ddcc420484cdcb017eddb6904101fb9b535f346db65dcf5c804f91422fba3dc3. All 15 result fields matched the published results exactly; full result includes 458 products, 20 pendants, 6142 half pairs, 127190 half-label triples, 104653 product pairs, 16116562 nonconstant product triples, port counts (4397947596,7212127346,7211954490,11504691990), total 30326721422, strict finite inequality true at 576460752303423489 blocks, and the stated exact rate bracket. Appending a newline to the upstream raw bytes failed with the source-pin mismatch; omitting the input argument failed with usage error (both exit 1).

This is an author-side replay, not an independent third-party verification, native end-to-end receipt, Lean kernel certification, or Governor release. The asterisk remains appropriate. The public upstream submission [PR #680](https://github.com/teorth/optimizationproblems/pull/680) was verified open and unmerged, with the original proof link intact. No change to the bound, attribution, or submitted branch is made here.
