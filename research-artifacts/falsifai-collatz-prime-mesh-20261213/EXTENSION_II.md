# Finite mesh extension II

Combined with README.md and EXTENSION.md, the exact finite theorem now covers every integer k and positive integer m with

    50,000,000 <= log2(m) <= 3,200,089,197,

    |k ln(2) - m ln(3)| > m^(-405433/100000).

Same integral, prime-deletion and rank proof, attribution, and finite scope as README.md. No all-height claim. The extension is entirely local exact arithmetic, with a second implementation and a rational checker, not independent external review or a native falsIF.ai receipt.

Reproduce in this directory from the original source files:

    python3 patch_big_fast.py
    g++ -O3 -std=c++17 finite_mesh_big_fast.cpp -o finite_mesh_big_fast
    ./finite_mesh_big_fast 1650000000 800102993 3200000000 4054330000 680 > mesh_big_fast.csv 2> mesh_big_fast.log
    g++ -O3 -std=c++17 replay_mesh_big_fast.cpp -o replay_mesh_big_fast
    ./replay_mesh_big_fast mesh_big_fast.csv > replay_big_fast.log
    python3 check_math_big_fast.py mesh_big_fast.csv > math_big_fast.log

The initial slower binary-search generation was interrupted at a flushed frontier of 2,878,808,724; its partial output was not used for the result. The replacement uses a rational proposed index floor(1000 f / 56576), with exact checked endpoint inequalities and fallback search. All 6,289 rows passed directly on this run. The independent replay uses an odd-byte sieve, a distinct telescoping logarithm table, and 1,000 rather than 680 deletion bands. It verified strictly smaller natural-cost bounds in every row. Both log scales are 2^32; the generators and independent replay retain distinct interval constructions. All upper and lower sums fit uint64; checked endpoint arithmetic uses uint128. The rational checker additionally tests 6,289 joins, 6,288 dropped-row seams, and the same 104,199 deletion controls.

Observed sieve: 81,809,269 primes, 4,581 proper prime powers. Minimum scaled exact margin 159,460,677,160,000. Generator 10.00 s, peak RSS 1,700,352 KiB; independent replay 24.65 s, peak RSS 2,725,248 KiB, existing local 4 GiB cgroup. No new spending.

SHA-256:
    231afcfef3c907989962adb1a371e9dffd6db23db22dc452f6db029079f7147a  finite_mesh_big_fast.cpp
    f41c242417266b4cc2a8499ae7c8105fd19490fe69aed0808ccfad585dbecb1e  replay_mesh_big_fast.cpp
    1515d8c626fc5e475c74c2894e465ed0c029d9153fc916c3e3d6828a71d8b1a3  check_math_big_fast.py
    67e281372cbb8335781aa24a3caf30eddd82dc0608db5110f49ecfbcb44eac92  mesh_big_fast.csv
    250dcf75e8d87ee627a37981467afaa076bc80fda682b30dad5cc2a987187fd7  replay_big_fast.log
    3a427f04c21745e16a5b6d019b42ae0d0d0a6d76d7645d3686f93bf49213d6a7  math_big_fast.log

Conditional G091 consequence: the potential upper-convergent height gaps have at most two exceptional periods, because 3,200,089,197 * 4^2 > 50,914,550,631. This requires inherited physical-cycle and tail proof obligations. It does not identify or exclude those periods, establish an all-period amplitude record, or prove Collatz. No catalogue entry is claimed; native full-project validation remains to be independently admitted.
