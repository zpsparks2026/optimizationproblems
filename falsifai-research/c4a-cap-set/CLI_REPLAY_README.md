# Source-matched command-line replay supplement — 2026-12-11

Research candidate of Zach Sparks / falsIF.ai; GPT-6.2 assistance. This supplements the existing public proof-only archive at commit 45ca6d302cdbdca29ca7c763b647c5ae6bd156d4. It is not a new record claim, catalogue submission, independent human verification, full Lean certification or Governor release.

The two actual archived command-line programs were executed on the exact pinned external input, obtained through GitHub and not redistributed here:
https://github.com/Jacklinge12/capset-capacity-bound/blob/9e6632aea4ba76622e99885651350e9079aebe4c/certs/c3.json
Git blob 1d9d4ff8c875a97d1369a4a84d3115ce37a845ab; SHA256 f1b5180ef9ce3cdfb76ec1e84031510a8816590a4020072ab8b4cc7c660347d2; 4359 bytes.

In this directory, place that separately obtained file as c3.json, then run:
    node minimal-certificate.cjs c3.json
    node coordinator_replay.cjs c3.json

The original archived scripts were unmodified. Git blobs: independent-count.cjs b34426a786f315c4951b377784b2a70fb5ee4f0e; minimal-certificate.cjs e807ec4a95bcbfac0e8d6428b420085814fcc63e; coordinator_replay.cjs e602a1ff82ce3005067bd63f008c0f1e4290b2b6; INDEPENDENT_COUNT_RESULTS.json 1216c9f69b6493bd74c209e8a320edbf7bbf39be.

Both wrappers exited zero. First: 6.22 s, 77880 KiB maximum RSS, 660/660 coefficient agreement, 24/24 exact rational prices and 18/18 strict spectral comparisons, internal negative controls pass. Second: 0.67 s, 81080 KiB maximum RSS, independently counted 19656 ordered nonconstant triples, 186825 DP states, 660 coefficients, 24 prices and 18 spectral tests. See the raw JSON outputs and time logs. The first output's SHA256 is 98a4606e93c5fa306f26f22bb13d48aaeaeb6867f41b2112801d66571b940b76; second 370a92a8a9bfa659db866c8a8178c7ef0a4914f725ec8eb17dd5e03d9f4a81ee. Actual first-wrapper negative controls on scratch copies: appended newline to external source rejected with Error: source blob mismatch; changed one expected coefficient rejected with Error: histogram mismatch (both exit 1). No changes to archived inputs. The additional Python score/blocking-state reconstruction script in this supplement is for scratch-directory use only; it writes a reduced fixture, not a replacement for the archived fixture. Its canonical coefficient array SHA256 d9cfc8aae6e161ee4d5125003b146169e0a0b9448f65c9870847e516e673d7ce matched the original array.

The proposed strict endpoint is 11148248030014859/5000000000000000. The comparison with the pinned Linge recipe is a strict comparison of fixed-recipe rates, not a global upper bound. The ordinary amplification argument remains dependent on the cited Lu lemma and physical alphabet/geometry. Independent human mathematical and source-rights review is outstanding. This is a publicly archived, source-dependent research candidate under owner policy v1.3 C, not a certified or catalogue-accepted record. No native proof run was initiated by this replay. The external input is linked, not included. Preserve all prior credits and the distinction between author-side computational verification and independent verification.
