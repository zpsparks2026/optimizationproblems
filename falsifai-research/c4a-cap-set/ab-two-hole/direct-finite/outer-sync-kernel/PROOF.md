# Outer synchronization: exact finite-state certificate and Lean source staging

2026-12-15. Conditional research supplement, not a record claim, native receipt, or compiled Lean proof.

## Mathematical interface

Use the actual local-law signature from the pair-completion package pinned at f64d8101819e0906306686cdbbdf27fc56743d31. On each compatible row triple, the port-count rank (2 maps to 0; 0 and 3 map to 1; 1 maps to 2) cannot decrease. On a closed macro its rank is constant. The rank-one cases have only identical rows. The remaining count classes 1 and 2 are constant, admit no blocker row, and have nonpositive relevant aggregate score, contrary to the strictly positive source admission thresholds. This proves recovery of the three macros if neither puncture has exactly two marks and all retained positions are compatible.

Write L,R for the counts at the omitted left and right positions, and E for equality of the three macros. The actual holes are (14,2) and (27,5), zero-based; the link complements the three bits, so L_next + R = 3. Local recovery gives (L != 2 and R != 2) => E. Equality implies that neither hole has count 1. The boundary counts are not 2. If any R = 2, the next L is 1, hence E is false there and its R must again be 2. This propagates to the forbidden terminal count. Thus every R differs from 2; from the left boundary, induction gives E at every macro, because equality excludes count 1 on the previous right and hence excludes count 2 on the next left. The empty path is vacuous.

An independently implemented finite-state closure, using only those premises (weaker than actual equality), reaches exactly (0,false), (2,false), (2,true), (3,false), with the Boolean recording whether any macro has differed. Only the state with right count 2 has a difference, and that state is prohibited at the terminal. Closure is exact for arbitrary finite lengths, not a bounded-length sample. Dropping each of the six stated hypotheses admits a bad terminal. The counterexamples concern the abstract interface, not actual source counterexamples.

## Reproduction and limits

Obtain the original 27 rows lawfully from the pinned source reconstruction used by the pair-completion package; no row data is redistributed here. Retrieve emit_lean.py and results.json from the pair-completion directory at f64d8101819e0906306686cdbbdf27fc56743d31. Verify their hashes (the scripts enforce them).

    python3 emit_lean.py < rows.txt > original.lean
    python3 shard_signature.py emit_lean.py rows.txt > SyncSignature.lean 2> shard_result.json
    python3 verify_outer_sync.py rows.txt original.lean SyncSignature.lean results.json > verify_result.json

Normal and optimized Python runs reproduced identical results. The independent parser verifies all 54 shard statements and assembly references, preserving all 1390 definition bytes. Four source mutations and six dropped-premise controls are rejected. The 54 kernel shards each have 729 row triples, for 39366 exact ordered row/layout tuples; this is the staged domain, not a claim of kernel execution. The previous exact signature is reused rather than recomputing the row table. Macro count walks are abstract count walks, not actual cap cardinalities.

OuterSync.lean is a draft formalization directly importing the generated sourceLocalLaw, proving source closed-macro recovery and arbitrary path recovery with the actual layout, admission, holes and complementary link. On independently reviewed/admitted existing execution capacity with Lean 4.36.0, run:

    lean --version
    LEAN_PATH=. lean -o SyncSignature.olean SyncSignature.lean
    LEAN_PATH=. lean -o OuterSync.olean OuterSync.lean

Capture full compiler/axiom logs and repair failures if any. No compiler was available locally; release-download DNS also failed. No native dispatch, admission, axiom report or kernel certification is asserted. The physical filling theorem, mixed-reader recovery and integrated whole-proof verification are separate outstanding obligations. The bounds 2.2297185 and 2.2297192 remain conditional, not A-eligible. No catalogue submission or Governor release.

Credit the source row reconstruction and all inherited results to their original authors as documented in the pinned pair-completion and site-realization packages. This new proof concerns their stated interface only.
