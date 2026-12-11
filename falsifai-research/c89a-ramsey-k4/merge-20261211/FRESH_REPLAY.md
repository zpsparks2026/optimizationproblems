# Fresh reviewer replay (supplement, 11 December 2026)

This is a reproducibility supplement to the original public S085 gauge-merged certificate at commit `34c50cd77dd2192f6763b5e58beaa0f00398926c`. It changes neither the witness nor the bound. Zach Sparks, falsIF.ai; GPT-6.2 assisted. The wrapper is the S087 source (Git blob `fd2bb9eff26c52800cf4c789243b8b3aded0e9c2`).

The wrapper requires fresh execution of the previously published exact base recount and sparse evaluator, compares all 256 individual orbit rows and 216 individual mode rows to the pinned records, and rejects mismatched inputs, failed subprocesses, and mismatched sums. This is stronger than a check of the aggregate numerator alone. A previous test showed that the aggregate-only adapter accepted compensated arithmetic corruption of two orbit records. The fresh replay guard rejects that mutation; it does not use the archived arithmetic as a substitute for running the counters.

From the **parent** `c89a-ramsey-k4` directory in this checkout:

```sh
python3 -m venv .replay-venv
. .replay-venv/bin/activate
python -m pip install numpy==2.1.3
pin=7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98
url=https://raw.githubusercontent.com/abdulrahimiqbal/rsi-library/$pin/examples/erdos_c89a
curl -fL "$url/c89_stepgraphon_3840_D20.json.gz" -o base.json.gz
curl -fL "$url/automorphisms.json" -o automorphisms.json
node merge-20261211/fresh_replay.cjs . base.json.gz automorphisms.json replay-output
```

Use Node >=18. The output directory must not exist; after a failure preserve it and choose a new directory rather than overwrite logs. The script copies pinned sources and inputs into an isolated work directory and bounds the configured BLAS thread counts to two; use an appropriately provisioned, authorized host. No upstream raw bytes are redistributed. Only accept a new run after reviewing its logs and `PASS.json`, which should report:

- orbitRows: 256; modeRows: 216
- numerator: `8710655458626912557398826228537091205669028464144`
- denominator: `289017657772956875914302908813522765117506191360000`

**Execution status:** the exact guard was exercised against the archived actual records and 11 adversarial mutations in S087; syntax and the archived-record comparison were rechecked for this supplement in S088. The fresh full subprocess run has not yet been executed by this supplement's authors. Independent third-party verification, human catalogue contributor review, full native falsIF.ai validation, Lean/kernel certification and Governor release remain outstanding. This supplement is not a new bound, a catalogue submission or a native receipt.

See the [original mathematical proof](../README.md) and [gauge-merge proof](README.md) for the transfer to the Ramsey multiplicity constant and provenance. The independent public base-count replays are described in the [current catalogue](https://teorth.github.io/optimizationproblems/constants/89a.html); the stronger [Du submission #697](https://github.com/teorth/optimizationproblems/pull/697) remains pending as of 11 December 2026.
