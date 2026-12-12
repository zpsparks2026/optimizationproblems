# Extended exact finite Farey bridge
Zach Sparks, falsIF.ai — GPT-6.2 assisted. 12 December 2026.

Conventional finite-scope computational proof candidate, pending independent review and native falsIF.ai verification. Not an all-period result, catalogue entry, world record or Collatz conjecture proof.

## Statements and scope

Let the positive-integer shortcut Collatz map be T(x)=x/2 for even x and (3x+1)/2 for odd x. For a least-period cycle with minimum X>=2^68, maximum Y and m odd departures, the preceding [pinned finite-period proof](https://github.com/zpsparks2026/optimizationproblems/tree/0059cc36d32658acfe69eac3bd454721e2176b84/research-artifacts/falsifai-collatz-finite-bridge-20261212) gives the physical transfer from a finite family of exact Farey brackets to Y/X>81/16. This extension supplies the same hypotheses of that argument on the full further range 2^1048576 <= m < 2^4194304, without the proposed G090 analytic separation or G091 grouped entropy theorems. Thus the combined finite range is 2^32768 <= m < 2^4194304. For the ordinary Collatz cycle the corresponding amplitude is >81/8, using the published Barina convergence floor and the exact shortcut-to-ordinary maximum doubling. These are odd periods, not total iteration counts.

An additional independent purely Diophantine scoped statement: for every positive integer m in [2^1048576,2^4194304) and integer k, |k ln 2 - m ln 3| > m^(-20267/5000). This statement does not assume a physical cycle or any external logarithmic separation theorem.

## Certificate and transfer

The program computes strict outward enclosures of ln2 and ln3 by exact binary splitting of the positive atanh series at B=8,392,704 binary places (as in the previous proof). For b>=2, log((b+1)/(b-1))=2 sum_{n>=0}1/((2n+1)b^(2n+1)); the omitted tail after N terms is less than 2^(1-2N). With N=(B+8)/2, integer floor of the finite scaled sum and that floor plus 2 bound the exact value strictly. At smaller precision, shift the lower endpoint down and round the upper endpoint upwards, preserving inclusion. The same exact 68-symbol parity count and span inequality for A=81/16, beta=19/25 are checked anew.

For each consecutive height band [j,u), with u=min(4194304,floor(33j/32)), use GMP half-GCD solely as a fast candidate generator. The candidate fractions P/Q and R/S are accepted only by exact positive-integer checks: |PS-QR|=1, Q<=S, Q>2^(u+1), and strict opposite sides of the entire certified interval for gamma=ln3/ln2. The determinant makes P/Q reduced and implies |Q gamma-P|<1/S. Since m<2^u<Q and m/S<1/2, |Qk-mP|>=1 implies Q|k-m gamma|>1/2. With ln2>2/3 this gives |k ln2-m ln3|>1/(3Q). As in sections 1–5 of the pinned finite-period proof, let b=bit_length(Q), L=ceil(12(u+b+2)/19), N=L+1. The proof excludes Y<=81X/16 whenever 25j>25 bit_length(3N)+19N. Every band passed. The earlier proof's physical rank argument, parity counting, injectivity and entropy transfer are retained at their precise stated scope; this extension adds no new assumption from the G090/G091 all-period candidates.

For the last bracket, Q has 4,196,285 bits, S has 4,196,286 bits, determinant +1 in the separately generated single-bracket control, Q>2^4194305 and 3Q<2^4250297. Since floor((20267/5000)*1048576)=4250297, the same lower bound yields the stated stronger separation over the entire new range, not just the last band. This is a single-bracket proof; the 46 bands supply the separate, stronger physical amplitude transfer.

## Exact replay and observed results

GMP 6.3.0, 64-bit Linux C++17. The private GMP half-GCD ABI is used only for witness generation; every accepted pair is checked independently of quotient history via exact public GMP arithmetic. Do not compile with NDEBUG.

    g++ -O3 -std=c++17 bridge_chunk.cpp -lgmpxx -lgmp -o bridge
    ./bridge 1048576 2063504 > part1.csv
    ./bridge 2063504 2807009 > part2.csv
    ./bridge 2807009 3590502 > part3.csv
    ./bridge 3590502 4194304 > part4.csv
    cat part1.csv part2.csv part3.csv part4.csv > complete.csv

Each chunk ends at the first band boundary at or above its stop argument; the supplied stops are actual boundaries. Observed locally: first unchunked execution timed out after 22 valid complete rows (ending 2063504), remaining chunks completed 10, 8, and 6 rows. All 46 exact determinant, interval, threshold and entropy tests passed. A separately written Python integer row audit confirmed contiguous coverage and the ceiling/entropy inequalities; minimum scaled entropy slack 237753, i.e. 9510.12 bits. First row 1048576,1081344,1083326,1083327,1367162,22,237753; last row 4187692,4194304,4196285,4196286,5299321,24,4004582. CSV columns j,u,bit_length(Q),bit_length(S),L,bit_length(3N),scaled slack. SHA-256 source 8271faa0f2e558c0a1c7a3bbf1448558f876020fbe1d7a97b0eb6a9841508a0e; full observed CSV 48fdecf6baaae3908f6a2b00c6d9bceea806869c5baf1a14ec71824dc2efb415. The exact regeneration code needs no downloaded certificate.

## Attribution and boundaries

The original rank-order and entropy transfer is credited as in the pinned prior proof to the Woods-directed project, https://aixiv.online/abs/2612.00005 and https://github.com/jamescwoods/collatz-signed-discrepancy/tree/304d29bfde4533d728d5d0fee75edd16ef32c966. Barina DOI 10.1007/s11227-025-07337-0. GMP half-GCD ABI reference: GMP 6.3.0 gmp-impl.h and hgcd_matrix.c, https://sources.debian.org/src/gmp/2%3A6.3.0%2Bdfsg-3/gmp-impl.h . No external source datasets copied. The original Woods all-period reported span bound is not independently qualified; this finite scoped result is not a like-scope improvement to it. No catalogue slot found for this scoped problem; no catalogue submission or NSF world-record increment. Same-actor exact local computation, not a new native receipt, independent external certification, Lean/Nanoda proof or Governor release. No divergent-orbit conclusion.
