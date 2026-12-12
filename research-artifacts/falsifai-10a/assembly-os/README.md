# Actual standalone assembly OS verification — December 12, 2026

Zach Sparks · falsIF.ai · GPT-6.2 assisted. Category C evidence only. Frozen conditional candidate K_G^R < 1.779706022902. Not a record, new bound, native receipt, human review, or Governor release.

The previous [assembly core](https://github.com/zpsparks2026/optimizationproblems/tree/8862a011719ca5e3cfbf517569dd42275513d5b5/research-artifacts/falsifai-10a/producer-assembly) is now executed unchanged as a real Node v22.16.0 filesystem CLI on an OS. All three source identities are verified by the included Python 3.13.5 driver. The 70 archived energy rows were transferred and reconstructed in actual producer order, not regenerated; the 384-bit analytic source was reconstructed and re-executed only to recover its exact archive after direct download DNS failed. Each of three successful CLI invocations produces the two exact pinned byte streams (5364 and 32384 bytes). Reverse shard ordering and repeated headers preserve the bytes. Twelve negative controls fail with no stdout, no output directory (or unchanged existing directory), including a mathematically valid but modified row and changed metadata that fail the final blob guard. The full driver finished in 2.25 seconds, 96144 KiB maximum RSS, exit 0. No fresh C++ energy run, pair replay, or downstream replay was repeated.

## Reproduce
Obtain assemble.mjs from the linked assembly commit, and energy.tsv and analytic_allowance.cjs from the [conventional producer](https://github.com/zpsparks2026/optimizationproblems/tree/e6899677c7873604a19d02739eaa3164f0e6ab73/research-artifacts/falsifai-10a/conventional). Put these three files together in a directory INPUT, and run:

    python3 verify_assembly_os.py INPUT > receipt.json

Do not disable Python assertions. The exact receipt gzip is included, with real subprocess stdout/stderr, exit codes and timings (temporary and local root paths normalized by the driver). Uncompressed receipt Git blob f31e7c7c489471850255ba217cfa8fe4cf3e07be, SHA256 c4e626e2888f9c2fb1480753c238ec436ec588a3c0ada728e4b304d008f6b4e1. Gzip SHA256 16a810cfd9ba4a2c9f6b74b84cb38978a3d313631c372d95ad72fc6b7112aceb.

This resolves the standalone assembly CLI execution gap, not provenance of a fresh complete upstream run, full mathematical source binding, actual human contributor verification, or independently admitted native full-project compilation. All upstream credit stays with Ren, Peng, Uyar and Pinho for their contributions. No external source data redistributed. No catalogue submission or NSF record count.
