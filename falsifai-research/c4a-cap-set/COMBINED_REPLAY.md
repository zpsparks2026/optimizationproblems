# Integrated grouped-node replay and reader-law assembly — 2026-12-11

Zach Sparks (falsIF.ai), GPT-6.2 assistance. Author-side computation and proof clarification, not independent human verification, a catalogue submission, native certification or a record. Credit ZeHua Lu (arXiv:2611.30110v1, Appendix C), Alexander LaVerdi (pinned mirror), Jack Linge and all prior contributors. The candidate endpoint remains unchanged: Lambda > 2.2296496060029718, relative to the stated source dependencies and pending human review of the complete proof.

## 1. Reproducible combined entrypoint

On this invocation both *unchanged* public script entrypoints from commit 21da12c8d077d4b81c53a1809edf7ff44eeab427 were executed consecutively in a V8 JS execution environment, using a narrow in-memory filesystem adapter on connector-returned ASCII file bytes. The original hash wrapper ran, with SHA-1 independently implemented and checked against the standard abc test vector. No Node host filesystem or Node crypto library was available to this execution environment. A separate attempt to contact raw.githubusercontent.com from the local Node host failed DNS resolution. Thus the result is an end-to-end **entrypoint** replay, not a real-host Node CLI run. The original arXiv ancillary archive has not been authenticated; this is a replay of the explicitly pinned mirror.

Inputs, checked Git blob IDs (the matching and reader bytes and source-syndrome script independently hashed):
- matching.tsv: a433193c06f45de389e13a50a155a2d18e3e4adc (196912 bytes)
- reader_rows.tsv: 5ac14565bbb83c857a56df1f42d30599a97d2e69 (3780011 bytes)
- source-syndrome.cjs: f50bde1037996e8b62c3e9acc7192565844d0fcf
- positive-occupancy-count.cjs: c8d4e0943ea79e5ef73a69c954f74d4ee651375d
- ORIENTATION_PATHS.json: 89fd395508f3ff8efa3e5939033eaacc2ff0a635

The output of the first script, unmodified JSON, was supplied as the second input. First output blob 997f842a207420570ceae3cc4d907198942e27a2 (without console newline); compared bin by bin to the earlier separately archived histogram 23b8b9605fcf339a99ed4fcb6bd2b99df88306bc. All 1,927 entries matched, with no discrepancies. Counts: 26,103 profiles, 207,654 reader keys, 78,309 rank checks, 30,496 consistent syndromes. A single changed matching-table digit was rejected by the hash wrapper before computation. The three zero-bin integer masses are 1370133050418933090222080, 1359607802008646048546816 and 1385606543351400544337920, respectively, matching the published intermediate check in Lu Appendix C.5.

Second script: 213 depth specifications, 129,930 basis avoidance evaluations, max 2,145 states, 20 tiny direct enumeration tests (19,060 ordered tuples), 1,317 priced layer edges. All five output numerators AND denominators match the prior archived computation exactly. Floors in units of 10^-12: b=144 328092514121; b=182 328035264355; b=183 328032524173; b=252 327984670844; b=641 327904358794. Do not interpret these tests as independent verification of all universal algebraic or physical premises. The two script computations took approximately 12.6 and 5.7 seconds in the V8 tool respectively (not a portable resource estimate).

Real-host reproduction (retrieve external files separately from the pinned mirror aa3817ccab34ad0864cd515dedffa8d03cd5c868, verify/appendix_c_data/, no upstream source bytes redistributed):

    node source-syndrome.cjs /path/to/matching.tsv /path/to/reader_rows.tsv > /tmp/4a-histogram.json
    node positive-occupancy-count.cjs /tmp/4a-histogram.json ORIENTATION_PATHS.json > /tmp/4a-B.json

Compare the five exact rational outputs in /tmp/4a-B.json with POSITIVE_OCCUPANCY_RESULTS.json (not the whole file: that archive also includes run metadata). The zero-bin masses and the count of 1,927 bins are additional independent checks against the primary preprint.

## 2. Global assembly of the reader assignments, including short contiguous profiles

This makes explicit a dependency of the recovery and joint-law supplement, already implicit in Lu Appendix C.3. Let h be the number of positive signs in an original one-zero input; select an orientation e(h) before drawing the common invertible flag. For each h and orientation, a selected edge has a lower endpoint and an upper endpoint in the oriented flag. At fixed h, the only two kinds of mixed pairs through all-nonzero words are:

* k=h+2, a pair with a common lower endpoint in the forward flag, so only upper reads matter;
* k=h-1, a pair with a common upper endpoint in the forward flag, so only lower reads matter.

For reversed orientation these reader roles swap. Consequently the assignment key (h, oriented endpoint role, endpoint pivot set) determines the all-nonzero layer k uniquely: for e=0, upper maps to h+2 and lower to h-1; for e=1, upper maps to h-1 and lower to h+2. Different k cannot demand contradictory assignments for the same key. The four orientation pairs can therefore be instantiated with the fixed e(h) simultaneously rather than taking separate maximizing flags. For a particular k and leg, the central-table reader depends only on its endpoint pivot profile; duplicate occurrences of that key use the same prescribed read, not the ideal read for each occurrence individually. Unpriced layers are given zero credit; assign arbitrary default zero readers whenever not otherwise prescribed. This defines a single partial coloring on the entire input alphabet.

For 9 <= min(k,b-k) < 16, credit only the contiguous pivot profile P=[k] (in the reversed flag it is [b-k]). A deletion endpoint Q=P minus {r} determines r uniquely. An addition endpoint Q=P union {r} determines r uniquely. Thus set the requested reader to r in either case. The deletion identity in the recovery supplement gives difference one on row r, and the addition identity gives difference one on pivot r. Every potential matched mixed pair is distinguished on this event, regardless of the free entries or basis choices. All involved oriented lower ranks are at least min(k,b-k)-2 >= 7, so the positive-rank matching and both reader identities apply. The exact contiguous-profile probability is 1/G(k,b-k), where G is the weighted pivot-profile normalization. Taking an upward rational bound on G gives the conservative term used by the occupancy script. This is a proof for all relevant widths, not an extrapolation from central profiles. At min(k,b-k)<9, the credited mass is zero even if some words survive.

Together with the earlier fixed-orientation eta argument, this constructs a common law for the two acceptance rates and explains why the short-profile case in the executed program needs no occupancy computation. It does not independently establish the authenticity of the source archive or replace human review of the six physical rounds. No new native receipt, Governor release, kernel certification or catalogue acceptance.

## 3. Publication status and exact next step

The listed comparator on Dec 11 is Linge's provisional 2.2296496059. The shorter 2.229649606000 endpoint requires Linge's result as an extra theorem; it does not avoid this catalogue's human verification requirement. The preferred six-round endpoint is unchanged. The review package is published as a source-dependent research candidate only. Review the full mathematical transfer and references as a human contributor, then (if verified) submit with asterisk; continue the authorized native and formal certification separately. No claim that such verification has occurred. No source table redistributed.
