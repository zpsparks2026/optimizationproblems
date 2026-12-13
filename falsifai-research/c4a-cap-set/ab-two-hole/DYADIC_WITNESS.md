# Linear-in-seed-width finite witness cutoff for the frozen A/B rounds

Zach Sparks / falsIF.ai, mathematical derivation and exact local computation by GPT-6.2, December 13, 2026. This is a scoped supplement to the existing A/B proof candidate, not new capacity digits or independent/native certification. It depends on the prior physical forest and outer mass certificates and on Lu's source law (arXiv:2611.30110v1, Lemma 5.1). No claim to reprove that law or enumerate the resulting cap.

## Proposition

Assume an actual cap in F_3^m of size strictly greater than z^m, with m>=1 and z equal to the strict input seed of either frozen round. Put d=2048, g=7d+2=14338, e=3154d=6459392, and E(m)=14338 ceil((m-1)/6)+6553007. Then the previous A/B physical construction and adjusted-price mass bound imply an actual cap with dimension
```
M_i(m)=994*(B_i*(E(m)+2)+1)
B_1=40000, B_2=333334
```
and cardinality strictly greater than tau_i^M_i(m), where tau_1=2.2296877 and tau_2=2.2296884. These are sufficient dimensions, not optimal ones. The second round can use the first round's cap as its seed, since z_2=2.229673076<tau_1. Thus M_2(M_1(m)) is a finite sufficient dimension for the final frozen threshold, linear up to integer ceilings in the initial seed width. No numeric initial seed width is claimed; Lu's strict theorem guarantees existence of some finite seed.

## Proof

Cartesian powers of the seed cap padded with the binary cap {0,1} in the residual coordinates give r_3(j)>=z^j/L for all j>=0, with L=2^ceil((m-1)/6). Indeed z/2<28/25 in both rounds and (28/25)^6<2, so the padding loss (z/2)^(m-1) is at most L.

The fixed-height forest has at most g=7d+2 translate-loss factors. More precisely, the normalized inner constants are c_s>=L^-d min(1,1/(2s))^(251d) and c_v>=L^-d min(1,1/(2v))^(640d). The two endpoint fibers in each 83-point marked fiber incur c_s^2 c_v; pooling two such fibers and the marked zero fiber incurs L^-1 c_s^4 c_v^2. The mixed forest costs L^(-(d+1)) min(1,1/(2p))^(146d) min(1,1/(2q))^(724d). The total remainder exponent is e=(4*251+2*640+146+724)d. All four adjusted prices lie in (0,101/100); hence every remainder factor is at least 50/101. As (101/100)^69<2, the combined uniform loss c is at least L^-g * (50/101)^e >= 2^(-g*ceil((m-1)/6)-e-ceil(e/69)) = 2^-E(m). This is a lower bound on the actual guaranteed filling constant, not an equality for the optimal loss.

For n>=81, the adjusted-price outer mass certificate gives a cap with cardinality divided by tau_i^(994(n+1)) strictly greater than (c/4)*(1+delta_i)^n. The exact rational comparisons give delta_1=25/10^6 and delta_2=3/10^6. Since B_i=ceil(1/delta_i), Bernoulli gives (1+delta_i)^B_i>=1+B_i delta_i>=2. Choose n=B_i(E(m)+2), which is at least 81. The ratio is strictly greater than 2^(-E(m)-2)*2^(E(m)+2)=1. This proves the proposition, without constructing an exponent of size proportional to 1/c. The old cutoff based on a single Bernoulli step grew exponentially with m; the block-doubling cutoff is linear up to ceilings.

## Evidence and dependencies

Run python3 dyadic_witness.py with assertions enabled. The local checker tests exact rational inequalities, rejects the next ppm margin and the next padding block, and exercises the ceiling identities for 10,000 sample seed widths. Sampling is a regression control only; the universal conclusion follows from the proof above. SHA-256 of executed checker: 2dafb7d8851489674698711f0a7e59c300b2ab479c87c118d6eb7a8b2c3b4620. Result JSON: 034c7da0ded59cba911426cb304ef7b69a185637814974dfc029de17c7df5aff.

- https://arxiv.org/html/2611.30110v1
- https://github.com/zpsparks2026/optimizationproblems/blob/943181e036e08c586f40fe48eeb3ac96ebfa220f/falsifai-research/c4a-cap-set/ab-two-hole/PHYSICAL_FOREST_TRANSFER.md
- https://github.com/zpsparks2026/optimizationproblems/blob/3ad2ed1fd54ead9b4bff8d8900f8712bd1388211/falsifai-research/c4a-cap-set/ab-two-hole/HEIGHT_SLACK.md

No new digit, native receipt, independent admission, formal kernel proof, or catalogue acceptance asserted. The public candidate is still pending human contributor review. No competitor code or source tables redistributed.
