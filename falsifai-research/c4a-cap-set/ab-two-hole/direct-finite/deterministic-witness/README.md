# Conditional finite-witness supplement (2026-12-15)

Read DETERMINISTIC_WITNESS.md for the precise theorem, algorithm, dependencies, source credits and limitations. This is not a catalogue submission or an independently verified record. The full competitive finite set is not enumerated.

Reproduction: obtain Wu's original FlagTable.lean lawfully from its pinned commit 39a732e2b70092dc748e480d9ffdb79ef74fb9a7 (blob 57f231d7846da6195f0bce23b5779efb80757313), in versions/v4/FlagTable.lean. No third-party table is included. Place our files together, then run Node.js:

    node node_controls.cjs /path/to/FlagTable.lean
    node replay_controls.cjs

The first output agrees with the numerical fields in NODE_CONTROL_RESULTS_V2.json, the second with COEFFICIENT_RESULTS.json and GREEDY_CONTROLS.json. The exact universal argument is in the pinned mathematical sources; these are implementation controls only. The greedy_block reference is not practical at competitive dimensions. Human contributor review and independent source-matched native validation remain pending.

The earlier direct finite proof at commit 098903126c261cec98a7427cac2140e9d5e5fd69 contains the unchanged numerical certificates. No new digits, no upstream PR, no new record count, no claim of Governor release.
