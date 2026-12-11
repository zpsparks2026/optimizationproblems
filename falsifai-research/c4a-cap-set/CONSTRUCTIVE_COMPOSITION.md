# Deterministic finite construction and reproduction entry point (2026-12-11)

Zach Sparks / falsIF.ai. Conditional research supplement, not an independently verified record or a new native receipt. Preserve all source credits in README.md and the preceding supplements, including Lu's grouped-node lemma and Linge's prior construction.

## Actual finite witness rather than an abstract extraction oracle

Fix a finite seed cap D in F_3^m with |D|>z^m, 2<=z<3. For each g write g=qm+r, 0<=r<m, and construct C_g=D^q x {0,1}^r. This is a cap by the product argument. Its cardinality is at least z^g/L for L=2^m. This construction requires neither an asymptotic oracle nor access to a maximizer of r_3(g).

For an ordered forest of the prescribed grouped nodes, independently choose the edge signs and node maps of the common law in RECOVERY_AND_JOINT_LAW.md. For each nonempty layer of g nodes independently choose a uniform translate of C_g. Raw evaluation precedes translation tests: for each fixed leaf word and fixed choices of raw maps/signs, the layer sums are deterministic. Exactly |C_g| of the 3^g translations contain that vector. Hence all layer tests retain this raw word with probability the product of |C_g|/3^g, at least the product of (z/3)^g/L. This argument does not assert independence between previously retained subtrees.

For each fixed common sample, the accepted leaf-word set with the prescribed nonzero root condition is a cap: a zero-sum triple induces zero-sum triples of layer sum vectors, which lie in the same translated cap. They are equal; the grouped-node recovery rule propagates zero sum upwards. At the roots, three nonzero values summing to zero in F_3 are equal. Apply equal-output recovery downwards until the real leaf words are equal; common edge signs are invertible. Constant dummy leaves introduce no additional free coordinates. This is a property of every common sample, not a high-probability statement. It relies on the universal recovery hypotheses, not just on the numerical rates.

For rational nonnegative weights on leaf symbols, the retained total weight is a finite rational sum. Enumerate the finite support of the common law (including choices of translations) in a fixed lexicographic order, and choose the first realization attaining the maximum retained weight. The average-weight lower bound therefore holds for a definite actual cap. Zero-probability samples are omitted. This is an existence algorithm, not a proposal to enumerate its enormous search space in practice.

The same construction applies to the pure and mixed forests at each of the six fixed rounds. Translation tests can be pooled across all nodes at a given height even when the arities differ: each layer uses the concatenated scalar sum vector. The fixed-depth pure chain losses are c_s=L^(-d)4^(-251d) and c_v=L^(-d)4^(-640d); the mixed loss is c_m=L^(-(d+1))4^(-648d), using the definitions and padding bounds of FINITE_WITNESS.md. The per-record geometry pullback incurs at most c_m c_v^2 c_s^4 L^(-1) = L^(-(7d+2))4^(-2932d), independent of record size. Thus the conservative loss 2^(-((7d+2)m+5872d)) used in the finite witness calculation suffices. No assumption that the loss is one is needed.

For a fixed physical record, perform the above finite maximizations separately in each prescribed fiber; use the verified slot alphabets and restore the recorded signs, isolated points and port layout as specified in the earlier supplements. The synchronizer and color-separation hypotheses exclude a nontrivial zero-sum triple spanning different admitted records; within a record the actual fiber caps exclude it. Take the disjoint union over in-cone records (9B<=353A and 13A<=273B). The transfer lower bound with the two cone-tail subtractions now counts cardinalities of a specified finite union. The finite witness supplement supplies the sufficient recursion depth. Applying this construction to its output seed in the next round specifies all six rounds, without choosing an unknown maximum cap or extrapolating an asymptotic rate from a finite witness.

**Scope:** this gives a deterministic interpretation of the existing conditional ordinary proof, and makes explicit the finite choices and quantifiers underlying the physical transfer. It is not a replacement for checking all grouped-node recovery, table-to-rate and physical slot compatibility hypotheses. Neither the huge resulting cap nor a Lean kernel proof has been executed. The source mirror is pinned as finite construction data; equality to Lu's original ancillary archive has not been authenticated. Authorship/provenance claims must remain separate from the mathematical use of explicitly specified finite data.

## Offline reproduction

This branch restores the SOURCE_MANIFEST.json referred to by the README. It pins all 39 files in the preceding archive at commit 0524d074aac537f55dcb2df2d87ddaa32e5b612d and four upstream inputs by exact Git blob and byte length. Obtain those four files separately, at the manifest's pinned locations, under the exact filenames stated. No external source bytes are republished. The mirror input is explicitly identified as a third-party mirror.

Run from the archive directory with Python 3.9+ and Node.js:

    python3 replay_all.py --sources /absolute/path/to/four-inputs --out /new/empty/replay-output

Use --check-only to verify archive/input bytes without running the certificates; --timeout sets the per-command limit. The full run invokes ten existing verification programs, compares archived expected results, checks the reconstructed histogram digest, and sends that exact histogram to the occupancy computation. It fails closed on mismatches. Outputs and stderr of completed child processes are retained in the new output directory. A timeout is a failure, not certification.

Actual new evidence: the 39 archive entries and four source metadata pairs were obtained from GitHub; the runner's Python syntax and five local smoke controls passed (including actual Node child execution and mutated-byte rejection). The full real-host run with all pinned inputs has NOT been executed: the local network could not resolve the source host. The earlier public archive records the completed virtual-environment replay and its limitations. Do not convert these scope-limited checks into independent verification or native execution.

## Publication gate

The frozen endpoint remains 2.2296496060029718. This supplement is publicly archived as a conditional candidate only. The upstream catalogue's human-contributor review of AI-supplied information and references remains outstanding; the asterisk is not a substitute for that requirement. Independent verification, kernel certification and Governor release are separate statuses. The published source-dependent argument and narrower competitive endpoint do not waive the human-review requirement.
