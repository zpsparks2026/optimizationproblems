# Offline reviewer replay — December 16, 2026

Zach Sparks / falsIF.ai, GPT-6.2 assistance. Amendment C supplement only. No new bound, human review, Governor disposition, native receipt or independent kernel certificate.

The network-restricted execution of the unified reviewer script has now passed three stages, using individually Git-blob-checked local cache inputs recovered from pinned GitHub sources or previous mounted evidence. The prior trace run used supplied coefficients; this time the C++ generator compiled and regenerated the full coefficient file from normalized source masks, and the independent split-trace checker then compared it byte-for-byte. No original third-party source tables are redistributed here.

Workflow: [pinned replay script](https://github.com/zpsparks2026/optimizationproblems/blob/8e997d8c6add9642e37fde03f32660a2a193f513/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/review-replay/review_replay.py). Recover source inputs as specified in SOURCES, check exact Git blob identities, and execute:

    python -I -B review_replay.py --out flags --cache cache --offline --stage flags
    python -I -B review_replay.py --out trace --cache cache --offline --stage trace --rows rows.txt
    python -I -B review_replay.py --out prices --cache cache --offline --stage prices --coefficients trace/coefficients.json

The executed price-stage input was the previously mounted coefficient file, whose SHA256 equals the freshly reconstructed trace output exactly. These are three separate stage invocations, not an all-stage PASS. The normalized rows were reconstructed from the ROWS literal of pinned alternate_standalone.py (blob ad387d93b3bcf19ff5e1786672296eabef102b91) with SHA256 57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65. The full row_source.py file was not cached. Flags source blob 57f231d7846da6195f0bce23b5779efb80757313 was retrieved through the GitHub connector, transferred locally and verified. The C++ source blob was 7633a37e064e496e77acbdb9b708ebf5e649efc5. No source bytes are bundled.

| Stage/command | Exit code | Actual SHA256 stdout |
|---|---|---|
| window | 0 | ee8df1a872c10ecb9156b80f20bab4ec79d6be108025575f0415a2535ec552a1 |
| prefix | 0 | 1539f4a9fd0365c42d9e3489ff06fac9f9a29167c5984b2b498a4af092ce8206 |
| score | 0 | 96a95c081c78e7fb1be3e118576a65bc547867bb9c7e2d5000dd4327a928ce92 |
| compile | 0 | e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 |
| generate | 0 | 37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840 |
| split | 0 | 16aa8246736300825a929be09f2f482ccf8b05ed213cf6248adaaae87f5b1de5 |
| prices | 0 | fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807 |

All corresponding expected files matched byte-for-byte. Fresh trace command took 16.85 s, peak RSS 453668 KB. The flag stage reproduces the selected mass 90979456 and the 1324 oriented counts; trace reproduces all 1112 admitted/unrestricted coefficients, the score law, and negative controls; prices reproduce 12 rate checks, 12 finite-height checks, three spectral checks and 15 negative controls. This is a source-bound local replay, not an independent human or native validation.

Remaining: full-file geometry and source-stage CLI replays, full one-command replay with the pinned row_source.py file, human contributor verification of all AI-provided material under the current catalogue's CONTRIBUTING.md, source theorem review and native admission/kernel certification. DNS for raw.githubusercontent.com remains unavailable here. The original historical candidate 2.2296496060029718 is overtaken; 2.2297185 and 2.2297192 are unchanged conditional candidates. The December 16 catalogue continues to list 2.229671139787 and 2.2297163382*. No upstream submission or NSF record increment. Attribution remains Gu, Wu, Lu, Lin/LaVerdi/DEGKM, Qian and Sparks/falsIF.ai with GPT-6.2 assistance as in the pinned review packet.
