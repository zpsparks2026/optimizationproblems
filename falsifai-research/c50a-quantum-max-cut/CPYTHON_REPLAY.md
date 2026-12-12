# Actual CPython replay of all six published Python commands — 11 December 2026 (Central)

Zach Sparks, falsIF.ai; GPT-6.2 author-side execution. Parent public archive b5b41c28624fed40f26a4dfce4030f860b389bf8. Python 3.13.5 in an isolated local container; no native falsIF.ai, independent human or Lean execution. No new endpoint.

All six Python commands in the pinned manifest were executed individually on manually transferred source files whose Git blob identities were checked against the public archive. Both originally generated files were newly generated from absent outputs, and all five archived JSON result blobs matched byte-for-byte. The coefficient-only script printed all twelve expected exact lower-coefficient enclosures. This is a complete replay of the Python component, not a single execution of replay_all.py or an independent external review. The seven JS commands were previously executed in isolated V8 with the original input, not separate Node processes.

| Command | Exact source blob | Actual output Git blob | Result |
| --- | --- | --- | --- |
| python3 exact.py | 293d6a8defefe467056f8d5afc696150c05c2ee8 | f0836410bea46b30a1a61209cbcef0e69c34fc99 | 33 Hermite coefficients, 288 intervals |
| python3 independent.py | 11506542aafd959e5e2a7cb416cea0fed599316e | 66f71731830ef3740258dc8ab575c3c9d236d704 | 33 contained intervals, 11 phi checks, 373 cells, overshoot rejected |
| python3 direct-polynomial/qmc_coeff.py | 949125cd698024ce1732011c1259fc599fdad991 | 0021e7959c88244d50b48127175cd84c3f626bb2 | 12/12 enclosures (stdout, not previously archived) |
| python3 direct-polynomial/verify.py | 3f76a06091b9bcdcffae6316aa563053ad62bc16 | 5081d5e5e22e1ce059b1d2a2c3e759a25fb43713 | 81 positive Bernstein coefficients; six other-region inequalities, three controls |
| python3 laplace-coefficients/verify.py | db8dc17e94ab595a282abcb7feed78b3d5786149 | 0601ced6ae4ad3c60b2bda05350b763bf8364f66 | 12 coefficient bounds, 120 moment terms |
| python3 short-fallback/verify.py | 9f0e460b41a39a3d5920d4e3f4fcfe34050ecb07 | 09a2729141428cafdd17843b6eec086050c95ade | 7 coefficients, 76 Bernstein coefficients, two controls |

The imported direct-polynomial/qmc_independent.py blob is 23bc500128d504f79d907fbb80e5e274855f8890. An initial two-character transcription difference in the fallback script was corrected before the exact-blob rerun; the intermediate run is not counted. No repository archive could be downloaded due to network restrictions, so the unified runner and full upstream checker were not executed. No upstream PR or record acceptance. The primary proposed 0.62569 and fallback 0.62319 share the conventional universal operator and finite algorithm dependencies. Human-contributor verification of references and proof is still required by the catalogue policy, independent native plan admission and full kernel certification remain outstanding. No new source data from third parties redistributed.

