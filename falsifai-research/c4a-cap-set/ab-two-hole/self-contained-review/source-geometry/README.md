# Independent local reconstruction of Lu's physical alphabet geometry

Zach Sparks / falsIF.ai; GPT-6.2 reconstruction and exact local computation, 14 December 2026. This scoped evidence supplement concerns the existing two-hole candidates 2.2296877 and 2.2296884. It is not a new record claim, a human review, an independent external confirmation, a native falsIF.ai receipt, or a kernel certificate.

## Source and exact method

Use ZeHua Lu, [arXiv:2611.30110v1](https://arxiv.org/html/2611.30110v1), Appendix B, Table 4. Transcribe its 27 hexadecimal masks row-by-row (j first, then i), omitting the row labels and headings, as whitespace-delimited tokens in table4.txt. The program decodes bit k at index i in this flat list to the ternary point 81*i+k. The canonical transcription digest (lower-case hexadecimal tokens, one space between tokens, no trailing newline) is SHA-256 01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44. The source mask table is not redistributed. The published auxiliary point definitions are attributed to Lu. The table was manually read from the primary article; original 8-dimensional point data and the arXiv ancillary archive were not downloaded or verified.

For any two distinct points a,b of a finite alphabet A, the only possible third point of a proper line is -a-b in the additive group F_3^7. Enumerating a<b and keeping -a-b>b enumerates each proper line exactly once. All coordinate operations in the checker are digitwise modulo 3. Repeated-point zero-sum triples are automatically constant.

A coloring with specified zero fiber can be reconstructed by a signed constraint graph on the remaining points. On a line with one zero color the two nonzero signs must be opposite, and on a line with no zero they must be equal; two zeros are incompatible with a nonzero third color. Breadth-first propagation anchored at the published auxiliary points determines one valid assignment whenever the signed graph is consistent. The code verifies the resulting coloring against every line, not just against a generating subset. On each 29-point star fiber, the degree histogram and direct incidence tests certify one center, 22 distinct endpoints in 11 lines, and six isolated points. Choosing opposite signs on the endpoints and zero at the center gives the source's zero-sum-preserving star coloring. The 12-point central set has four preimages for each linear projection value, and each of its eight lines has all three projection values, so every projection fiber is a cap.

## Exact local results

- T0 has 160 points and zero proper lines; U and M have 200 and 182 points, respectively.
- All 33,124 ordered marked pairs (including equal pairs) exclude a third point in U.
- All 80 U lines and 336 M lines were enumerated. U has 64 isolated points and active fibers (64,8,64). M has fibers (83,16,83); its two nonzero fibers each have 24 isolated points and a (29,1,29) decomposition.
- All four 29-point fibers have exactly the eleven-spoke structure. The marked zero fiber has four isolated points, 12 active points, eight lines, and projection fibers (4,4,4).
- Three altered table controls (one point removed, added, or exchanged) were rejected. The program replay was byte-identical.

This is a complete finite check of the physical alphabet facts used by the conventional filling argument, for the transcribed Table 4 input. It does not verify the provenance of that table from the original 512-cap, which is unnecessary once the explicit seven-dimensional witness is checked; it also does not verify Lemma 5.1's randomized node law or the complete source walk certificate. The result is local/model-produced evidence, not a qualifying second party or a native verification event.

Run: `python3 geometry_reconstruct.py table4.txt > replay.json; cmp replay.json results.json`. Assertions must be enabled. Executed checker SHA-256 c8dfb3c22c5f1fa6129c3a14ee0d2a3ae3d769847acc8c8dde875310bd741948. Output SHA-256 bd50ee98fda2d5effe3a519bd8fec76cfb7d00bc3231783d7b4699cb010d1e3f.

## Publication boundary

The two-hole conventional proof remains citation-dependent on Lu's Proposition 5.2 and Lemma 5.1, including their simultaneous acceptance floors. This supplement replaces dependence on unexamined geometry with an independently authored finite checker, not with independent human review. The upstream [AI use policy](https://github.com/teorth/optimizationproblems/blob/main/CONTRIBUTING.md#ai-use-policy) still requires actual contributor review and verification; no such attestation is made. The catalogue comparator on 14 December is 2.22967738323* (unstarred 2.229671139787). No catalogue submission, new NSF record, native kernel run or Governor release occurred.
