# Standalone public CLI replay — 2026-12-14

Author-side replay by GPT-6.2 for Zach Sparks / falsIF.ai. This supplement changes neither the witness nor the published strict lower bound 1.570593974214809544. No independent external certification, Lean kernel result, native admission/receipt, Governor release, or catalogue acceptance is asserted.

The exact published verifier at commit bb005502eb708112b4d5e5dd351d0686b8ec93f2 was executed using Node v22.16.0 in an offline local directory populated from the pinned Gupta source revision 7fde3e396f2da64eee0d7d503fae08d4ca5d377c. Direct network fetch was unavailable; the documented --source-dir route ran as written, including actual filesystem reads and Node crypto verification. The full old block list was reconstructed using the source builder and extras, then matched the original pinned Git blob and SHA-256 before executing the verifier. No inherited source files are redistributed here.

| File | Git blob SHA-1 | SHA-256 |
|---|---|---|
| verifier/build_block.py | b10eda58325e93967c1e83f8b01bd0947376e824 | 2f151f001d8351a8f966a5d4d0498a159e95d6a18406d32e8050269e1a1abc1c |
| certificate/extras_masks.txt | cb44fd2fcc80c6cbd849f37bf8d97846e44a8a17 | 8f04ebe718a61d16f8fac2f4f92d5ac20560ce4212dae10e22193121686b084e |
| certificate/block_masks.txt | 0c743ab7185b07fea856dd1081e865b268fed53e | 6768593ba964988b6c44ff87ea41191a12249ab9855b91332ba8c25a45cd8c64 |
| verify.cjs | c482ecdc5a4064e613e556997c1f777639e01bba | b8099808c0bbfbe825a819e67e5bfe6102b0523e8e66b20d43450898f5ab73f6 |

Command: `node verify.cjs --source-dir /tmp/c49-final-replay` (the directory name is arbitrary). Exit 0, 0.62 seconds measured wall time, 74244 KiB maximum RSS. All 107868960 extra triples and 373680 extra pairs were checked, the exact finite strict inequality passed, and the output was byte-identical to the original public results.json (Git blob a91362fb16ac6c4dd38d3f4e7328a0ed22a38bb7, SHA-256 b3ba6cc3d172402626848fa201a32867ea0b8be2f74a2eb62dcfd986f218ef99). The extra enumeration was deliberately skipped; candidateCount=0 is not a search result. Three actual one-byte input mutation controls each failed the Git blob guard with exit 1. An earlier transport typo also failed the expected digest and was corrected before execution.

See [original source](https://github.com/mnn31/sunflower-49a/tree/7fde3e396f2da64eee0d7d503fae08d4ca5d377c), [public proof](https://github.com/zpsparks2026/optimizationproblems/tree/bb005502eb708112b4d5e5dd351d0686b8ec93f2/research-artifacts/falsifai-c49-gupta-exchange), [arithmetic supplement](https://github.com/zpsparks2026/optimizationproblems/tree/146b7a11dccb6dd83a49ec68a2623511e9a7eb52/research-artifacts/falsifai-c49-gupta-exchange). The attached stdout is the verified byte-identical prior blob, not an edited summary. Timing is local to the measured execution, not a native or kernel performance benchmark.
