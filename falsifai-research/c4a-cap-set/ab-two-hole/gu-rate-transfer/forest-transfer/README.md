# Human review replay instructions (14 December 2026)
Zach Sparks / falsIF.ai; GPT-6.2 assistance. This is a candidate/reproducibility package, not an accepted record or a human review attestation.

Start with FOREST_TRANSFER_AND_REVIEW.md in this directory. The new trace_source_binding.py binds the exact old binary stage and two frozen Gu-rate rounds to the physical proof: 54 row/layout decodes, 26 head thresholds, 26,244 ordered row entries across all 1,008 actual position/port/tilt groups. Each lower/upper weight independently reconstructed by multiplying individual physical site factors, then floor/ceiling once. Four distinct perturbations change the checked interface. Two local executions byte-identical. No prior full numerical trace recomputation. Source SHA256 3ba28a9f7b0406892bf6ec10c63501e0ba59c28780c04dcc28031a01ab01717b, result 85fa93e7ef57feff7867bc597f250ac9a3ad3d2b23ce55493f3a555d812e2e4a.

The new review_replay.py pins the checker and expected result Git blobs, plus the exact prior numerical SHA256 outputs. It only runs author-produced checkers, never competitor source code. The original FlagTable.lean is fetched as data from the pinned source if --fetch is chosen. Transcribe the 27 hexadecimal masks of Lu Table 4 locally; its canonical digest is enforced. No foreign source table is included here. After actual source review, a local Python 3/Node environment can run all components with:

    python3 review_replay.py --cache ./review-scratch --fetch --table4 /path/to/table4.txt --run

Default without --run checks pins of present inputs, including cached numerical outputs, not the underlying numerical proof. To replay only the new checks:

    python3 review_replay.py --cache ./review-scratch --fetch --component forest --component trace-source --run

All selected source blobs are verified before execution, timeouts bounded per local job. Outputs/logs preserved in scratch. This run actually verified the five local cached component pins, ran both new checkers through the harness and rejected a planted source mutation before execution. Source SHA256 49498b6b5a3cbd63324a6f1acbe1aa474ddc5528b8ff777e0d95637d76f65168. The full fresh-network fetch and all eleven component replays were not executed together; the earlier finite source checkers were executed in their separate documented runs. Repository/source pins verified via GitHub connector. Review of the universal math (especially the finite node law, exact source geometry and source table graph predicates) is still essential. A successful replay is not sufficient for the human contributor verification required by the current upstream AI policy.

Shorter endpoint 2.2297185 remains the best review-effort target; 2.2297192 is the stronger two-round candidate. No new digit, upstream submission, NSF record count, native receipt or Governor release.
