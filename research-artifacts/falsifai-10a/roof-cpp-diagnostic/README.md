# Original C++ roof relaxation and persistent-label diagnostic (conditional work in progress)
2026-12-14 — Zach Sparks, falsIF.ai. GPT-6.2 generated the independent diagnostic and mathematical explanation; the original exact graph engine and source certificate design are due to Heilman, Jones and Malavolta.

This is NOT a new Grothendieck bound, catalogue record, proof of production graph witnesses, or Lean/native certification. It is a source-matched independent test of the original finite graph relaxation implementation and a conventional explanation of its simultaneous label-fixing semantics. It supplements the previously posted [signed scalar transfer](../signed-scalar-transfer/) and [finite-matrix transfer](../finite-matrix-transfer/), both conditional on actual graph inequalities. No original source or upstream data redistributed.

## Source and reproduction

Obtain the original C++ source lawfully from [pinned upstream](https://github.com/christophsjones/RealGrothendieck/blob/7ab01d11acbed7dbc729486f0db0294dae082d00/lower/tools/exact_graph.cpp) and place it beside test_roof.cpp. Verify Git blob SHA1 82a966202905cd8e79c19a521e9636e451bbd97e, SHA256 fb535811251cca89ef5d45e3285195ea238f536d07f192cfbaf72e937c588e17, 7679 bytes. The original source was compiled unmodified locally using GCC 14.2.0.

```sh
g++ -std=c++17 -O3 test_roof.cpp -o roof_normal
g++ -std=c++17 -O2 -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all test_roof.cpp -o roof_ubsan
/usr/bin/time -f 'wall=%e peak_kib=%M' ./roof_normal > normal.json 2> normal.log
/usr/bin/time -f 'wall=%e peak_kib=%M' ./roof_ubsan > ubsan.json 2> ubsan.log
cmp normal.json ubsan.json
```

The independent oracle enumerates all Boolean cut assignments rather than calling a second max-flow solver; it separately enumerates all sign assignments and tests simultaneous fixing against the exact unrestricted optimum. It checks min-cut values, roof bounds and labels derived from the intersection of all optimum source sides. Both compiled profiles produced byte-identical outputs: 60,112 systems (59,809 exhaustive coefficient systems, 300 seeded larger systems, 3 near-budget boundaries), 17,314,057 cut assignments, 973,137 sign assignments, 118,167 nonzero labels, 35,798 systems with tied optimum cuts, 11,804 nonexact roofs, 153 large-budget cases, 14 rejected malformed graph or deliberately corrupted residual/cut controls. No sanitizer failure. Test SHA256 334a5e7ed10d70357e9b1f6f17b14fc512d568ddd0256904ca97a34c4023da59; output SHA256 27a0ff81dd22d00976efa9773f3156897d45e370c1badf8214fffc81bb067c11.

## Mathematical linkage

For Q(s)=c+sum_i a_i s_i+sum_{i<j} B_ij s_i s_j, D=c+sum |a_i|+sum |B_ij|, the doubled-literal network has consistent-cut capacity D-Q(s). Feasible residual pairs, conservation and exact cut equality certify a minimum cut. The final residual reachable source side R lies inside every minimum source side: an optimal cut has no outgoing positive residual by equality. Hence R is the intersection of all optimal source sides. Cut capacity is submodular, so minimizers are closed under union and intersection. Complementing and swapping the two literals preserves capacities and exchanges R with the greatest minimizer T. R subset T excludes both literals being in R. For any consistent cut Y, (Y union R) intersect T remains consistent and fixes the nonzero labels. Two applications of submodularity with the minimum cuts give capacity no greater than that of Y. Consequently simultaneous label fixing preserves some optimum, including when minimum cuts are tied. This is the standard cut-lattice argument, not a novelty claim. It assumes the stated exact network construction and valid min-cut witness; numerical production certificates must still establish the actual fibre ceilings.

## Limits

No actual production row graph was solved or authenticated by these tests. No native falsIF.ai execution, independently admitted production profile, full Lean proof, independent referee validation or Governor release is claimed. As of 2026-12-14, the [Tao catalogue](https://teorth.github.io/optimizationproblems/constants/10a.html) lists 1.773* / 1.77966891*. The conditional target 1.773211511341 exceeds the separately reported [Uyar exact lower](https://aliuyar.dev/math/real-grothendieck-constant-bounds/), but still depends on actual graph witnesses; it is not submitted or claimed as an established bound. The separate conditional upper target 1.77966890 is also not established. No record count.
