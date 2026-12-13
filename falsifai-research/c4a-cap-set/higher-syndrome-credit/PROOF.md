# Higher-order reader-syndrome credit: exact improvement and scoped ceiling

Zach Sparks / falsIF.ai — GPT-6.2 assisted mathematical derivation and computational evidence, December 12, 2026 (Central). Ordinary mathematical supplement; external verification and native falsIF.ai admission pending. Not a new cap-set record, Lean proof, Governor release, or independent certification.

Source: ZeHua Lu, arXiv:2611.30110v1, Appendix C.3–C.5, Lemma 5.1 and Proposition 5.2. We retain the matching, reader functions, central pivot-profile family and original orientation assignment. The source tables are retrieved separately from Alexander LaVerdi's public mirror at immutable commit aa3817ccab34ad0864cd515dedffa8d03cd5c868, verify/appendix_c_data/matching.tsv (Git blob a433193c06f45de389e13a50a155a2d18e3e4adc) and reader_rows.tsv (5ac14565bbb83c857a56df1f42d30599a97d2e69). No raw third-party tables are redistributed. The underlying source theorem and its matching/recovery construction are cited rather than independently re-proved here.

## 1. Affine syndrome enumeration
For each central profile T of 16 pivots in 32 rows and displacement at most 30, form the requests of Appendix C.3 and the affine reader-failure equations of C.4. Repeated free entries are identified, including the reversed-transpose index map. Reduce the columns over F2. The failure mask ranges over the affine image of the free variables with uniform probability 2^(-rank). The Gray-code traversal toggles a single independent image-basis vector at each step, hence enumerates each consistent mask once. Credit weight is 2^(80-displacement-rank). All 26,103 profiles in all three modes were traversed (78,309 profile-mode checks), and 207,654 reader keys covered. All 1,927 original size <=2 bins match the prior independent S006 audit exactly. Mass conservation in every mode: 4186067935826785962295296, verified by independent partition DP. An inconsistent syndrome was rejected in 73,668 non-surjective affine-image cases.

## 2. Joint occupancy for arbitrary numbers of failed keys
On a leg the first-one depths j of distinct failed keys are distinct; this is checked on the actual requests. Write H=max l for pairs (j,l), and let m=2^(l-j-1), s=2^(H-l). The forbidden-pair test is passed if no two sampled column prefixes agree up to l-1, have first one at j, and differ at l. The blocks of strings for distinct j are disjoint. Within each intervening prefix bin either of two l-bit classes can be occupied, but not both. Empty use is counted once. Therefore the number G_n of safe ordered samples of n independent uniform H-bit strings is

G_n = n! [z^n] exp(D_out z) product_(j,l) (2 exp(s z)-1)^m,
D_out=2^H-sum_(j,l)2^(H-j).

Expanding by the binomial theorem gives an exact integer sum of powers. This argument extends Lu's one/two-failure evaluation without an independence assumption between failure keys on a leg. Across legs, conditional on the subspace W (including the syndrome), the two ordered bases are independent by Lu C.4's basis/quotient law. The source's two orientations may interchange the leg dimensions, so the bounds below are uniform for either order.

The first H rows of a uniform ordered basis of dimension n are independent uniform entries conditioned on full row rank. By a union bound over nonzero row coefficient vectors, rank-deficiency probability is <= (2^H-1)2^(-n). For n_min<=n<=n_max, iid safe probability is nonincreasing in n. Thus
P_safe >= max(0,G_(n_max)/2^(H n_max) - (2^H-1)2^(-n_min)).
The analogous upper estimate is min(1,(G_(n_min)/2^(H n_min))/(1-(2^H-1)2^(-n_min))) when the denominator is positive; otherwise use 1.
These follow directly from conditioning, monotonicity under appending samples, and the rank bound. The empty-key probability is 1. The exact checker rounds each lower probability down, upper probability up on a 2^96 grid, and multiplies leg credits with the corresponding rounding. Exhaustive independent small-matrix controls: 38 occupancy cases including six with three keys; exact iid counts and rank-conditioned lower bounds checked.

## 3. Rigorous additive lower credit
Retain the original source certificate (syndromes of support <=2), and additionally count support 3 and 4 only. They are disjoint events for the same fixed map, not a new choice of readers. For each arity b use a symmetric binomial band [floor(b/2)-d, b-floor(b/2)+d]. On this band take n_min at the lower end and n_max at the upper end. Sum the integer syndrome masses times the lower occupancy probabilities, take the minimum across all three modes, divide by 2^80 and by 4 (valid since the Gaussian partition normalizer is <4), and multiply by the exact binomial probability of the band. The bound is additive to the published all-nonzero rate B_b without changing the published one-zero rate eta_b or orientation assignment. All outside-band contributions are discarded. Choose the largest certified additive floor among d=2,4,8,12,16,24,32. This is a finite maximum of independently valid bounds.

Arity | Old floor 10^12 B | New floor 10^12 B | Added floor
---|---:|---:|---:
144|328092514121|328092517564|3443
182|328035264355|328035264764|409
183|328032524173|328032524554|381
252|327984670844|327984670857|13
641|327904358794|327904358794|0

The support-3/4 histograms contain 17,033 / 16,501 / 16,865 new bins (50,399 total). The checker evaluates 2,192 unique leg groups and 87,165 nonzero power terms, using integers. The five new floors are certified relative to the stated source rates and laws.

## 4. Scoped ceiling for this improvement direction
To bound how much the omitted support >=3 terms can contribute under the *specific absence-of-all-failed-key-pairs certificate*, project each omitted consistent syndrome to at most two of its failed keys on each leg. Sort by (j+l,j,l) and keep the first two. The full safe event is contained in the projected safe event, so an upper bound on the projected event is valid. Preserve and sum its original mass, including support >=5. Projection is not injective but masses add over disjoint original masks; mass conservation is checked. This creates 22,078 / 20,138 / 21,515 projected bins.

For every k with min(k,b-k)>=16 use n_min=8 floor(min(k,b-k)/8). The grid includes every needed n_min. Use the rank-conditioned upper formula above on both legs, maximum across orientation modes, and divide by G30=4186067935826785962295296/2^80, since all these embedded profiles are included in the true partition normalizer. Sum using all exact binomial weights. The resulting upper bounds (rounded up to 10^-12) on total extra credit from omitted syndromes in this profile family are:

b=144: 87374; b=182: 12073; b=183: 11518; b=252: 773; b=641: 1 (all in units of 10^-12).

This is NOT an upper bound on the full acceptance rate, the actual coloring's entire acceptance mass, other profile families, alternative reader/matching choices, or cap-set capacity. It bounds the extra credit obtainable by this particular pair-avoidance certificate within the original profile family. It does not assume the pair-avoidance condition is necessary for all actual accepted words. Do not claim a general obstruction. It establishes that continued enumeration of omitted high-order masks in the fixed family offers very little absolute credit.

## 5. Physical price transfer
Using the new floors, the two previously published graph-cactus rounds replay with new fixed rational price witnesses; eight exact price tests, six spectral cases (24 componentwise inequalities) and 14 negative controls pass. The existing target remains Lambda > 2.229673737; no stronger capacity bound claimed. Numerical generator at the identical final seed reports a main-root change of approximately 1.10078433797455e-13; this is a sensitivity screen, not a proven improvement in the global capacity. The source seed and grouped-node transfer theorem and prior graph proof remain cited assumptions/dependencies. No native validation receipt or independent acceptance was obtained.

## Reproduction
Use Node.js (BigInt support) and Python 3. Obtain the two TSV inputs from the pinned mirror; verify their Git blob hashes with git hash-object. Run:
```
node enumerate.cjs /path/matching.tsv /path/reader_rows.tsv > full.json
node -e 'const f=require("fs"),j=JSON.parse(f.readFileSync("full.json"));for(const m of ["same","upper","lower"])f.writeFileSync("histogram-"+m+".json",JSON.stringify(j.histograms[m]))'
node credits.cjs . > credits-replay.json
node omitted-upper-enumerate.cjs /path/matching.tsv /path/reader_rows.tsv > omitted.json
node -e 'const f=require("fs"),j=JSON.parse(f.readFileSync("omitted.json"));for(const m of ["same","upper","lower"])f.writeFileSync("omitted-upper-"+m+".json",JSON.stringify(j.histograms[m]))'
node omitted-upper-credits.cjs . > omitted-upper-credits-replay.json
```
Compare the supplied compact exact JSON outputs. For the price replay, place replay_prices.py beside the pinned predecessor graph-cactus/cactus31_exact.py and two-score-lu-transfer/verify.py (or use PYTHONPATH pointing to both directories) and run python replay_prices.py with assertions enabled. No source tables included in this supplement. Wrapper filesystem commands not executed in this invocation; the exact computational cores were actually executed with pinned input strings in the connector environment. The fixed-witness Python replay was executed locally. No claim of Lean/kernel or native falsIF.ai verification.
