# Reproduction

Obtain the original table at the pinned URL in PROOF.md. Do not redistribute it without rights. Verify SHA256 and Git blob as both scripts do. Then run:

    python3 -I -B verify_reader_normals.py FlagTable.lean > actual-python.json
    cmp actual-python.json result.json
    python3 -O -I -B verify_reader_normals.py FlagTable.lean > actual-optimized.json
    cmp actual-optimized.json result.json
    node verify_reader_rref.cjs FlagTable.lean > actual-node.json
    cmp actual-node.json result-rref.json

The two independent results agree on the 15 shared summary fields. Expected SHA256:
- Python checker: 39af0360185ea5e4ca61114f2d2a4ad4ce7cc2b7e401d1bab1f9ef9f6b9a4347
- Python result: 0477eaf738db71fdd0e7eafab5109d6b2b2611acd937be8c8f363e55a139f273
- Node checker: 187f4bba2fad7c05b07b4d6d4e63423df717ed1a94997da850f4f7dabe70574b
- Node result: 676c17436d44d52fa3c18a4c62e2283fd472f205698cfadc2e94ebdfed95fc5c

Observed local execution: Python 15.96 s wall, Node 4.23 s wall, both exit 0; no native receipt. This is a scoped proof supplement, not a bound submission.
