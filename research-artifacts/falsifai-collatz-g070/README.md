# Sparse high-clock occupation at the shortcut threshold 91/25
Zach Sparks, falsIF.ai, GPT-6.2 assisted. December 11, 2026. Conventional mathematical proof candidate, not a new native falsIF.ai execution or an independent third-party certification. Builds explicitly on the published G069 and G068 conventional proof; no imported unqualified paper259 theorem.

## Statements and scope
Write T(x)=x/2 for positive even x and T(x)=(3x+1)/2 for positive odd x (shortcut clock). Fix an integer floor X>=2^68 and n=floor(log2 X), a=91/25. A high shortcut departure is a state >aX. Define Q=24727, P=15601, c=4353, E=16. For 1<=q<=Q let cap(q) be the maximum occupancy of a cyclic arc of c consecutive residues by {Pi mod Q: 0<=i<q}. Set
M(n)=cap(n+1) for n<512, and floor(c(n+1)/Q+16) otherwise.
b=floor((n+1)/40000), S(n)=sum_{j=0}^b binom(n+1,j)2^j,
B(n)=6(2n+3)2^M(n) S(n), D(n)=2B(n).

1. Every positive shortcut cycle of minimum at least X has least period L>D(n) (independent of its amplitude).
2. For any shortcut start z>=X, either some of its first D(n) departure states is <X, or strictly more than D(n)/100000 of those departure states are >aX. In the latter case all D(n) states are distinct. For any length m>=D(n) shortcut segment with all departure states >=X, more than m/200000 of them are >aX.
3. In every positive shortcut cycle with minimum X>=2^68, strictly more than L/100000 of its states exceed aX. This strengthens the existing G069 amplitude-only statement without changing its endpoint. For ordinary Collatz, the even states above 2aX account for more than 1/100000 of the even states and more than 1/200000 of all cycle states. The published Bařina floor n<2^71 implies the floor hypothesis for every hypothetical nontrivial positive integer cycle (DOI 10.1007/s11227-025-07337-0).
4. For ordinary Collatz starting at x=X>=2^68, either a state below x occurs among the first 2D(n) departures, or more than 1/200000 of these departures are distinct even states >2ax=182x/25. For n=71, M=14, B=14254080, D=28508160; the ordinary deadline is 57016320 departures. In the no-descent case the exact window count forces at least 197973 distinct high even states (not just the uniform fraction).

These results count departures, not arrival after the deadline; allowing that final arrival would only strengthen the descent alternative. No unconditional descent, divergence exclusion, wide-cycle exclusion, or conjecture solution is asserted.

## 1. Inherited lemmas and source scope
G069 Theorem A: for integers u>=2 and L with positive Lambda=L ln2-u ln3, Lambda>u^(-37/8). The complete conventional argument uses G068's three-moment integrals, integer clearing, real rank, explicit error/size estimates and finite signed Farey bands; the only outside analytical input is the established Rosser–Schoenfeld psi bound (1962, DOI 10.1215/ijm/1255631807). G069:
https://github.com/zpsparks2026/optimizationproblems/tree/c39dcb8bd492831a36ef62f39d232c3c531e6e8f/research-artifacts/falsifai-collatz-g069
G068:
https://github.com/zpsparks2026/optimizationproblems/tree/99b7c65581fac663c9d2a271d9d7ac98ae044985/research-artifacts/falsifai-collatz-g068
They are conventional proof candidates pending external review/native full-project certification. The new deduction inherits exactly the positive linear-form claim, not the amplitude conclusion as an assumption. The strip count uses the prior exact rotation width Q(w+|Q ln2/ln3-P|)<c for n>=68, with w=ln(91/75)/ln3+n/(3*2^n ln3). The greedy residual certificate gives M(n) above (and M<=c(n+1)/Q+16 for n>=512). See G069 and G068 for directed logarithms, cyclic arc and remainder proof. The G070 independent arithmetic check recomputes all nine arc caps and 24727 remainder cases.

## 2. Count low starts with sparse high exceptions
Consider n+1 consecutive shortcut observations x_0=z,...,x_n, all >=X, z<=aX. Let h_i count odd departures before i and C_i=sum ln(1+1/(3x_j)) over those odd departures. Exactly ln(x_i/z)=h_i ln3-i ln2+C_i, and 0<=C_i<=n/(3X) (also for high observations). Put alpha=ln2/ln3, eps=n/(3*2^n ln3), s=-ln(z/X)/ln3-eps, theta=s-floor(s), g_i=h_i-floor(s). At a low observation x_i<=aX,
theta+i alpha<=g_i<=theta+i alpha+1+w.
For theta in [0,1), the pair of integer endpoint lists changes at most 2(n+1) times because each coordinate changes at most once. There are at most 2n+3 pairs. At most M(n) indices have two choices. This follows from the G069 exact rotation arc bound including integer endpoint equality; w<1. Fix a pair of lists and a set J of high indices, |J|<=b, with 0 not in J. Encode g_0 by its allowed grade, and at each subsequent low index encode its grade from its list; at a high index encode the actual departure bit g_i-g_(i-1) in {0,1}. The full grade list and parity word can be reconstructed in order. The number of encodings is at most 2^M(n)2^|J|. Over all J and all endpoint pairs the number of n-bit words is at most (2n+3)2^M(n) S(n). This is an upper bound even if the mask or grades are physically impossible.

Two integer starts with the same parity word differ by a multiple of 2^n, from 2^n(T^n(z)-T^n(z'))=3^h(z-z'). All counted starts lie in [X,aX], whose length is (66/25)X < (132/25)2^n <6*2^n. At most six distinct starts per word. Thus among all positive integers there are at most B(n) distinct starts z whose n+1 observations are all >=X, whose start is low, and with <=b high observations. This bound holds also on cyclic windows, even if they wind.

## 3. A period floor stronger than the sparse count
In a positive cycle with min>=X, u odd departures and least period L, at least one departure is odd and
0<Lambda=L ln2-u ln3<u/(3X).
For u=1, Lambda>=ln(4/3)>1/4 is impossible at X>=2^68. For u>=2 the G069 return bound gives 3X<u^(45/8).
Suppose L<=D(n)=2B(n). Then u<=D(n).

Finite heights 68<=n<32768: b=0, S=1. The original G069 finite bands cannot simply be reused: doubling the old count violates its strict C<F condition on 1691 of 1693 old bands. G070 regenerates exact adjacent Farey brackets A/D0<gamma=ln3/ln2<E0/F with E0 D0-A F=1 (D0 is a denominator, not the deadline). Each new band [l,h] has
C=12(2h+3)2^M(h), C<F, C F<=2^l.
The count C(n) is monotone across the finite range (checked at each integer height, including the exact/envelope transition). With positive Lambda, L/u>gamma; u<=C<F forces L/u>E0/F by adjacency (an interior rational must have denominator at least D0+F). Equality with E0/F is impossible. Thus F Lambda=ln2(FL-E0u)+u(E0 ln2-F ln3)>ln2>1/2. But F Lambda<Fu/(3X)<=1/3, contradiction. Directed exact signs, determinants and endpoint inequalities are checked in 1693 new contiguous bands; a separate implementation checks each of 32700 individual heights.

Tail n>=32768: Let t=2^-16. For m=n+1, because j<=b and 0<t<1,
S<=t^-b(1+2t)^m <=2^(16m/40000)(1+1/32768)^m <2^(m/2048).
The last strict inequality follows from ln(1+1/32768)<1/32768, ln2>1/2, and the exact rational comparison 16/40000+1/16384<1/2048. Also k=floor(n/32768), n+1<=2^(15+k), and 12(2n+3)<=64(n+1). Therefore
u<=2B<2^(21+16+n/32768+c(n+1)/Q+(n+1)/2048).
Multiplying 45/8 times that exponent by the positive common denominator gives the strict inequality <n: let d=32768*24727*2048=1659400880128; the equivalent slope*n>intercept uses slope=90846930944, intercept=2776084546682880. At n=32768 the margin is 200787686490112 and the slope is positive. Thus u^(45/8)<2^n<=X, contradiction. This proves L>D(n) at all heights. The earlier weaker 1/400000 density/1/4096 mask bound is retained as intermediate evidence but is superseded in the theorem.

## 4. Finite and cyclic occupation
If all D=D(n) shortcut departure observations from z>=X are >=X, no two coincide: a repeated point produces a positive cycle above the floor of least period at most D-1, contradicting Section 3. Let H be the high-departure count. Across D-n starts whose n+1 observations lie in the list, the sum of high counts is <=(n+1)H. Thus at most (n+1)H/(b+1)<40000H starts have more than b high observations when H>0 (for H=0 both counts are zero); at most H further starts are high themselves. Hence at least D-n-40001H starts are good and distinct, so
B>=D-n-40001H.
If H<=D/100000, the right side is >B, since D=2B and B>=6(2n+3)>12n and 12(100000-2*40001)>100000. Contradiction. This proves Statement 2. Longer segments are partitioned into full D-blocks, whose total length is >=m/2 for m>=D.

On the least-period cycle use all L cyclic starts. The sum of high counts is exactly (n+1)H, with multiplicity even across wraparound. If H<=L/100000, more than L/2 starts are good, giving B>L/2 contrary to L>2B. No upper bound on high values or on excursion lengths was assumed. This establishes Statement 3.

At n=71, b=0, so every bad start has at least one high observation and a high start is already bad. Then H>=(D-n-B)/(n+1), rounded up to 197973. The period floor guarantees distinctness of the high states, not just occurrences.

## 5. Ordinary clock transfer
Each ordinary even departure is paired with the shortcut arrival that is its half. An odd ordinary departure and its following halving together make one shortcut step; an even ordinary departure alone makes one. In a cycle this pairs the L ordinary even states bijectively with L shortcut vertices. A high shortcut vertex v>aX corresponds exactly to an ordinary even state 2v>2aX. The ordinary period is L+u<=2L; minima coincide since inserted states are twice a positive shortcut arrival. Thus the stated ordinary fractions follow. For the finite path starting exactly at X, initial shortcut vertex is not high. Each high shortcut departure at index 1<=i<D has a preceding ordinary even departure 2x_i, within the first 2D ordinary departures. They are distinct. If the ordinary path has no descent in those departures, the first D shortcut states are >=X, proving Statement 4. No inference about the entire future orbit is made.

## 6. Reproduction and comparison
Use Node.js BigInt, no external package, network or special hardware. Generate the pinned G069 corrected_audit.json by running its public corrected_audit.js. Then run:
  node occupation_audit.js /path/to/corrected_audit.json > occupation_audit.json
  node occupation_independent.js > occupation_independent.json
  node final_transfer.js > final_transfer.json
The first check selects a fresh finite covering, checks exact logs and determinants and rejects naive reuse of 1691 old bands. The independent implementation uses fixed-point directed logs versus exact rational-power logs and per-height tests rather than grouped bands. It includes intermediate weaker sparse-mask and deterministic finite-walk controls, not needed for the final theorem. The final script verifies the tightened mask bound, final positive tail, distinct path inequality, and n=71 example; the earlier finite coverage is unchanged because b=0 for n<32768. Bounded integer JS Number indexing/division is exact up to the small rounding guards inherited from G069; large quantities use BigInt. The two implementations by the same research actor are not third-party verification. Expected results: 1693 new contiguous bands, 32700 individual height checks, minimum band product slack 14 bits; initial old count failure 1691 bands; final tail slope/intercept/margin as above. The independent path controls are supplementary, not evidence of a real Collatz cycle. Source-pinned reproducible code and compact summaries accompany this note.

Nearest prior work: Lu/lyapunov_weaver, paper181 v1 (20 Nov 2026), https://rstation.ai/problems/collatz/papers/181/v1, proves analogous occupation at ordinary threshold 20/3 with better density 1/20000 for finite paths and 1/10000 for cycles and shorter deadlines; the present note adapts that strip/occupation/period-floor method with the independent G069 linear-form argument and sparse mask certificate to a 9.2% higher threshold (182/25 divided by 20/3 =273/250). At n=71 its stated ordinary deadline is 1474844; ours is much longer and our uniform density is smaller. Neither result dominates the other. Woods-directed paper259 v1 (30 Nov 2026), https://rstation.ai/problems/collatz/papers/259, has a stronger reported discrepancy-span result implying a cycle-only >4/>8 amplitude threshold after scope transfer; its all-height external analytical dependencies remain independently unqualified by this campaign and are not used. Sadeghi–Ma–Pasumarthi Dec10 preprint hexagon:2612.01142v1 claims a stronger effective linear-form bound, not used here. No assertion of novelty or best-known record, catalogue listing/submission, Governor release, independent external verification, or native kernel acceptance. Source attribution inherited from G068/G069. This is an independently reviewable conventional extension of our previous proof candidate. Full Collatz remains open.
