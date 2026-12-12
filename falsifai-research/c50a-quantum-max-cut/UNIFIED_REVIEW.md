# Unified public review package — Quantum Max-Cut #50

Zach Sparks, falsIF.ai. Candidate 62569/100000; fallback 62319/100000 uses the same universal proof dependencies. GPT-6.2 generated and audited the evidence under the author's direction. This snapshot consolidates previously publicly posted original author-owned artifacts; it is not a new bound, independent review, native execution, Governor release or catalogue submission.

**Start with [the original review index](REVIEW_INDEX.md)**, then [the conventional proof](PROOF.md), including the [finite-bit gate compiler repair](bitmodel-compiler/PROOF.md). The three supplements previously linked only by separate commit are now included byte-for-byte: [direct polynomial](direct-polynomial/README.md), [grid optimization](grid-optimization/PROOF.md), [harmonic coefficients](harmonic-coefficients/PROOF.md). The manifest pins every inherited source and result to its original Git blob and commit.

From this directory, using Python 3.10+ and Node.js 18+:

```sh
python3 replay_all.py --hash-only
python3 replay_all.py --js-only
python3 replay_all.py
```

The full command regenerates the two original Python result files, checks 12 direct coefficient enclosures and replays the exact scalar and supplementary diagnostics. It works on a temporary copy, checks expected outputs, rejects stale generated files and leaves the archive unchanged. It may be computationally expensive. The exploratory direct-polynomial/qmc_independent.py is retained for provenance but not a required acceptance step. No network or third-party dependency is required after checkout.

In this assembly run, seven retrieved JavaScript verifiers executed in isolated V8 with the original exact input (a minimal filesystem shim for the one input read); all seven matched the archived stdout byte-for-byte. This is author-side replay, not a separate Node process or independent certification. The Python commands and new full runner have not yet been executed against this consolidated package. Historical individual Python replays are documented by their original commits. A human contributor still must actually verify the proof and references before submitting under the catalogue AI policy; no independent native plan admission or full kernel proof is recorded. The original source date is December 10, 2026, Central, not the date of this assembly.

For the NSF register: publicly posted unrefereed proposed bound, not upstream-submitted, catalogue-listed, independently verified, or kernel-certified. Earlier 0.6148079 is superseded. Competitor Lluis Eriksson's PR #667 remains credited; its general-graph endpoint 15539/25000 is distinct from its triangle-free bound. Do not infer a certified record from this packaging exercise.

## Complete replay manifest repair — December 12, 2026

The review index changed after the original manifest was frozen, making `--hash-only` fail on the later public tree. The original immutable 13-command snapshot remains intact. This revision pins the latest index, the CPython replay note and archived coefficient stdout, and all nine files for the spectral operator, frame precision and universal SOS supplements. The offline runner now includes 16 commands (six Python and ten Node) and compares all twelve exact coefficient lines, not merely their count. The cache statistics line is not a mathematical acceptance criterion. No proof source or endpoint changed. This is a packaging repair, not a new full execution, human verification, native admission/receipt, kernel certification or upstream submission. Earlier individual execution evidence remains at the pinned commits. Run `python3 replay_all.py --hash-only` and then `python3 replay_all.py` on this checkout.
