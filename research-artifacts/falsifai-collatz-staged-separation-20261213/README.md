# Exact staged finite separation for logarithms of 2 and 3
Zach Sparks, falsIF.ai — GPT-6.2 assisted. December 12, 2026 (December 13 UTC).

## Theorem (finite scope only)

For every integer k and positive integer m satisfying

    2^16777216 <= m < 2^50000000,

the strict inequality holds

    |k ln 2 - m ln 3| > m^(-7451/2500).

The exponent is 2.9804. This is a conventional independently reproducible exact computational proof for the stated finite interval; external review and native falsIF.ai certification are pending. It is not an all-height Diophantine bound, a physical cycle exclusion, a catalogue record, or a proof of the Collatz conjecture. It extends the previous [finite separation addendum](https://github.com/zpsparks2026/optimizationproblems/blob/b3f34fe83b79221b05187ed5ef1d12fff86e31a8/research-artifacts/falsifai-collatz-finite-bridge-extension-20261212/SEPARATION_ADDENDUM.md) at a stronger exponent on the newly covered interval.

## Mathematical proof

Set J=16777216, U=50000000, B=2(U+2048)=100004096. The positive identities A=ln(4/3)=2 atanh(1/7), C=ln(9/8)=2 atanh(1/17), ln2=2A+C and ln3=3A+2C give strict integer enclosures at scale 2^B. For b=7 or 17 use 2 sum_{n=0}^{N-1} 1/((2n+1)b^(2n+1)). The omitted positive tail is <2*b^(-2N), so it is less than one scaled unit with N=ceil(5(B+8)/28) for 7 (7^5>2^14) and N=ceil((B+8)/8) for 17 (17>2^4). Here N is 17857876 and 12500513 respectively. The integer floor of each finite scaled sum, called a and c, and that floor plus 2 enclose the true value strictly. Consequently L2=2a+c, U2=L2+6, L3=3a+2c, U3=L3+10 strictly enclose the respective scaled logs.

Binary splitting stores a product of term ratios P/Q and the sum T/Q of their prefixes. At one leaf n use P=2n+1, Q=(2n+3)b^2, T=Q. Concatenating adjacent segments gives P=P_left P_right, Q=Q_left Q_right, T=T_left Q_right+P_left T_right. The desired scaled finite sum is floor(2^(B+1) T/(bQ)). Sixteen disjoint consecutive subintervals for each base are generated and combined by the same exact recursion. No approximate logarithms enter the proof.

Let gamma=ln3/ln2. The accepted reduced positive fractions P/Q and R/S are on strict opposite sides of the entire enclosure [L3/U2,U3/L2], with |PS-QR|=1, Q<=S, Q>2^(U+1). The generator uses GMP's private half-GCD API for speed; these exact inequalities, not the generator's quotient history, establish the certificate. Thus |Q gamma-P|<1/S. For any m in the stated interval, m<Q and m/S<1/2, and reduction implies the nonzero integer |Qk-mP|>=1. By the triangle inequality, Q|k-m gamma|>1/2. With ln2>2/3 (checked from the enclosure), |k ln2-m ln3|>1/(3Q). Exact witness replay gives bit_length(Q)=50001981 and the separate integer check gives bit_length(3Q)=50001982. Since e=floor((7451/2500)J)=50002814, 3Q<2^e, and 1/(3Q)>2^(-e)>=m^(-7451/2500). This proves every integer k, not only convergents.

## Reproduce

64-bit Linux C++17, GMP 6.3.0-compatible half-GCD ABI, Python 3. Compile with assertions enabled (no NDEBUG). In an empty work directory, with source paths adjusted as needed:

    g++ -O3 -std=c++17 split_stage.cpp -lgmpxx -lgmp -o split_stage
    g++ -O3 -std=c++17 verify_bracket.cpp -lgmpxx -lgmp -o verify_bracket
    for b in 7 17; do
      for k in $(seq 0 15); do ./split_stage 50000000 "$b" split "$k"; done
      for w in 2 4 8 16; do
        for ((k=0;k<16;k+=w)); do ./split_stage 50000000 "$b" merge "$k" "$w"; done
      done
      ./split_stage 50000000 "$b" finish
    done
    ./verify_bracket 16777216 50000000 generate
    ./verify_bracket 16777216 50000000 verify
    python3 check_endpoint.py

Each stage writes via atomic rename; it is safe to schedule disjoint leaves in parallel within a bounded local resource budget. Generate all partial products and both logs afresh; the verify mode checks the bracket against the supplied logs and is not itself a proof of the logs' provenance. Expected exact output of both generate and verify:

    J=16777216 U=50000000 B=100004096 Qbits=50001981 Sbits=50001981 e=68004767 det=-1 PASS

The C++ checker uses the earlier weaker e to preserve that guard, and check_endpoint.py verifies the new stronger exponent. Observed 32 complete leaf computations, 30 merges, both exact logarithm floors, successful generation and separate bracket replay; independent Python coverage/endpoint arithmetic matched. Initial bulk leaf run timed out after six completed leaves; the remaining leaves were resumed in bounded groups. No incomplete run was counted. Observed bracket generation 32.71 s, replay 6.49 s; peak RSS around 293 MB for those two stages. Large intermediate files are regenerated; no third-party data copied.

Source SHA256: split_stage.cpp 913e45141800a55c7690663cb487d23d3023bc0d11afb5c0fc977cc368ca2648; verify_bracket.cpp 806d0ba1998b5a1126234f41adbe399c6d3097c40ab92fd17c0ed06b4b151cf2. Output SHA256: a.hex ea71ad20306f3ec3e05ede57a73bbfba8b80cf12cbfade9c4b817b9b71cfdbf9; c.hex 3ce4b7dd1ec22c48aa58f885b43aa40a05a212302b473fff31d4aa42a2db0313; witness.hex 6dbd58fd0e76cb080f74e5dc149a3724ddeae469a3dfc83df80cd1d2bd5b5741. These are same-actor local computations, not an external replay or native receipt. No claim of Governor release.

## Relation to Collatz (conditional, separate)

Combining this finite theorem with the campaign's earlier, still-unqualified physical grouped-entropy and high-height separation candidates would reduce the upper bound on possible exceptional odd periods to five at the conditional shortcut amplitude target 4057470207/10^9. The upper logarithmic threshold is H=50914550631; 50000000*4^4<H<=50000000*4^5. The gap-growth premise comes from the earlier positive upper-convergent argument, and the five periods are not enumerated or excluded. This paragraph is not part of the unconditional finite logarithmic theorem. The reported Woods-directed all-period result, [aiXiv:2612.00005](https://aixiv.online/abs/2612.00005), and companion [aiXiv:2612.00003](https://aixiv.online/abs/2612.00003) remain external unqualified comparators, not assumptions of the finite theorem. No same-scope catalogue entry or NSF world-record increment. GMP ABI reference: https://sources.debian.org/src/gmp/2%3A6.3.0%2Bdfsg-3/gmp-impl.h .
