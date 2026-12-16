# Replay instructions

15 December 2026 Central. Obtain the original pinned source separately (no third-party data redistributed): https://github.com/deletfsi/cap-set-growth-constant/blob/39a732e2b70092dc748e480d9ffdb79ef74fb9a7/versions/v4/FlagTable.lean ; Git blob 57f231d7846da6195f0bce23b5779efb80757313, SHA256 735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52. Direct network retrieval failed; the exact bytes were recovered through GitHub and both hashes verified.

Run python3 verify_node_composition.py FlagTable.lean > replay.json, then python3 -O verify_node_composition.py FlagTable.lean > replay-optimized.json. Compare with result.json. Both standalone executions passed, and their output was byte-identical. Normal and optimized raw time logs are included. Append one newline to a temporary source copy and rerun to reproduce the hash rejection.

Expected checker SHA256 fd3f83ff3633bed2c34d2904b762228bbb66182fb3f92e26c350cc74623abd6a; both output SHA256 0a21e1dccb222367a0d4e55b01ec130991594a4d1ceb6d12b86c4f17c668e111. The research-session archive capset-node-composition-20261215.zip (SHA256 e234775d227152cfc4b83cd22bb2be665320dfdb7a399536764696e9fc7677f8) contains the expanded proof, local manifest and exact execution files; the public PROOF.md is its independently authored condensed composition, not an asserted byte-identical copy. The published checker and result are byte-identical to the executed files.

No Lean execution, native receipt, or capacity record claim. Finite structural controls complement the universal proof in PROOF.md and its immutable source-bound dependencies.
