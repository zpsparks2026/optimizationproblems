# G089B — full ternary return barrier retaining independent signed-level marginals
2026-12-12 UTC. Strengthens G089A's mod3 relaxation. Not a physical Collatz cycle or native receipt.

Consider the same rotation and eligibility window as G089A. For each eligible time construct independent fair binary variables in four levels, with coefficient patterns +1; (+1,-1); (+1,+1,-1,-1); (+1,+1,+1,-1,-1,-1). Across different eligible times choose these abstract bits independently. Ineligible levels are zero. The positive-order level marginals are sign-symmetric, independent across levels, and have variances 1/2,1,3/2, all within the G073 individual kappa_s/4 bounds. The identity level is a fair bit. W is exactly B(13,1/2)-6, mean 1/2 and E[(2W-1)^2]=13. This retains the abstract signed-level independence and support/variance of the four-level architecture, not the prescribed random shift sampling, possible overlaps or a single deterministic binary mark field across all slots.

## Block residue entropy lower bound
Let independent W_t occupy the eligible slots of a length-L common clock word, and R=F(W) mod 3^L as defined in G089A. Partition the eligible slots into consecutive blocks (in their temporal order, not necessarily consecutive clock indices). For a block with first slot a, last slot b, and previous eligible slot c before the block, set
 R_B = sum_{t in B} 3^(b-t) 2^(D_t-D_a) W_t mod 3^(b-c).
For the first block take c=-1. Given R and the values of all later blocks, subtract the later contributions and divide by the common factor 3^(L-1-b); the earlier blocks vanish modulo 3^(b-c). Divide by the unit 2^D_a. This recovers R_B. By the reverse chain rule,
 H(W|R)=sum_B H(W_B|R, W_later) <= sum_B H(W_B|R_B).
Since the relaxed blocks are independent and R is a deterministic function of all W,
 H(R)>=sum_B H(R_B).
No assumption of injectivity of the full unrestricted binomial word. All carries are allowed and the bound is on the actual complete modular return, not separate incompatible residues.

## Exact disjoint pairing at the eligible return map
Every outgoing gap 1 begins at i in [0,B-s) and ends at i+s. Its beginning i has incoming gap 2: i-s mod m is outside [0,B), while i-2s+m lies in [m-2s,m+B-3s) contained in [0,B) because 3s>m. Thus every incoming type 1 is immediately preceded in the eligible-slot list by a type 2. Pair each such (2,1) in one block. These pairs are disjoint; retain all other eligible slots as singles. The pair has consecutive clock indices and intermediate dyadic clock 2, so its residue is (3W_1+4W_2) mod 27. Unpaired incoming gaps 2,3 give respectively W mod 9 and W mod 27. Ignore the possible first incomplete block and boundary pair, an O(1) entropy loss per path.

Exact finite binomial masses choose(13,j)/8192, j=0..13. For singles aggregate those masses by (j-6) mod 9 or 27. For the pair aggregate products of the masses by (3(j-6)+4(k-6)) mod 27. Independent directed rational entropy audit to follow. Lower bounds:
 H(W mod9)>2.8559,
 H(W mod27)>2.8964,
 H((3W_1+4W_2) mod27)>4.7358.
Therefore the entropy of the full residue per clock, averaged over common cells, is at least
 (beta-alpha)*4.7358 + (3alpha-1)*2.8559 + (1-alpha-beta)*2.8964 - o(1).
The middle coefficient is n2-n1 per rank, nonnegative since 3s>m. At beta0=217809/500000 the exact lower bound is >1.2300, above the G073 four-level asymptotic budget 24 log2(3)/31<1.227074. Its beta slope is positive. This is stronger than the incoming restricted-alphabet G089A rate 1.2279, and proves that global full-window ternary carrying plus the abstract per-level signed marginals/variances still do not supply the missing competitive entropy bound at the current worst height. The actual shared field, repeated support/shift geometry, finite population of rank choices, physical state range and full-cycle consistency remain essential unbound information. This does NOT establish entropy lower bounds for actual integer cycles, or impossibility of a better proof using all actual inputs. No record or new amplitude.

Next: rather than more moment/temperature tuning, use a genuinely common binary-field and shared temporal sampling argument, a stronger independently qualified height estimate, or actual admitted frozen G060/G073/G077 proofs. No external data copied or paid compute. 
