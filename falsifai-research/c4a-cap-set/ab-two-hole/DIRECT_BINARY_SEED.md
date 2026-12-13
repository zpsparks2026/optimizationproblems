# Direct binary-seed bridge and explicit finite witness for the frozen A/B bound

Zach Sparks / falsIF.ai, mathematical derivation and exact local computation by GPT-6.2, December 13, 2026. This supplement eliminates the reliance on Lu's final capacity lower-bound theorem as a seed. It still uses Lu's published geometry and fixed-sum grouped-node law (arXiv:2611.30110v1, Lemma 5.1, Table 2, Appendix B/C) and the previously published A/B local witness, physical forest and polynomial mass proofs. It does not claim independent reproof of the source law, native falsIF.ai validation, full Lean/kernel proof, external review or a newly accepted record.

## 1. Seed transfer from the binary cap

Take z=2. The binary cap {0,1}^g gives r_3(g)>=2^g for all g>=0, so the all-length loss L_z=1. The usual nine-point quadratic cap in F_3^3 also gives Lambda>2, although the transfer only needs the all-length bound.

Use the same fixed 28-row A/B macro, two erased seven-dimensional ports, and retained dimension 994 per macro as in the frozen proof. No new macro or target digits are introduced. The four rational prices for this preliminary round are

```
s = 1.003499028516638
v = 1.001369196630327
p = 1.005691250482995
q = 1.004814062424025
```

Put beta=z/3, D0=12+44s, V=48+2D0*v, x=(4+4z)/V, y=1/16, U0=beta*eta_183*(3x+180y), r0=beta*B_183/U0. As before, use the chain matrix K=[[a,b],[c,0]] with a=beta*eta_j*t, b=beta*eta_j, c=beta*B_j and the four (j,t,h) triples (252,251/22,s^251), (641,640/D0,v^640), (144,137x+6y,p^137*q^6), (182,3r0+178y,p^9*q^718/U0^3). All rates are the five printed rational floors in Lu's Table 2.

With alpha=99/100, delta=4/10^6 and r=h(1+delta), the exact checker verifies a>=alpha*r and a*r+b*c>=r^2 for all four triples. The recurrence u_0=1,u_1=a,u_(j+2)=a*u_(j+1)+b*c*u_j gives u_j>=alpha*r^j by induction. At d=4096, alpha*(1+d*delta)>1, so u_d>h^d. This yields all four strict finite-chain price comparisons. The previous alpha=124/125 is not sufficient for the 144-input initial factor in this new seed round, so the lower alpha and longer fixed chain are deliberate. The physical forest argument applies with this d and height d+1.

All four prices are below 101/100. The forest loss bound from the dyadic supplement with L_z=1 gives c>=2^-E, where e=3154d=12918784, E=e+ceil(e/69)=13106013, using (101/100)^69<2. It is a uniform lower bound on guaranteed physical filling mass over all retained in-cone records.

## 2. Exact outer mass and tail comparison

Use X=V*p, Y=128*q, f=2.2292, and tilt 1.00001. The original exact directed-rounded DP in both traversal directions and the independent packed-polynomial evaluation method produce enclosures L (entrywise lower main), T1,T2 (entrywise upper tails) for the same normalized weighted macro count as in the frozen proof. The source finite compatibility check and the erased-path proof are unchanged. For each enclosure the checker constructs positive rational column vectors normalized to first component 1, with

```
L v >= (1067/1000) v,   L e0 >= (1/2) v
T_i w_i <= (1053/1000) w_i,   T_i e0 <= w_i  (i=1,2)
```

All comparisons are exact, with matrix scale accounted for; the three methods agree on the necessary inequalities, not necessarily identical rounded entries. Write R=1067/1000, U=1053/1000 and n=N-1. Induction with nonnegative matrices and the cone subtraction argument gives normalized in-cone mass at least (1/2)R^n - 2U^n. The exact check R^160>=8U^160, together with R>U, implies a lower bound (1/4)R^n for n>=160. The larger tail is above the preliminary target's normalized threshold; this is not a defect, because it is strictly below R and its contribution is exponentially dominated. We do not claim the tail is below that target.

Let tau0=2.229206468135 and H=(f/tau0)^994. The exact checker proves H>1/2 and R*H>1+6/100. Therefore the actual physical cap count, divided by tau0^(994N), is strictly greater than (c/8)*(1+6/100)^n. With B=17, (1+6/100)^B>=2 by Bernoulli. Choose n=B(E+3)=222802272. This is at least 160 and the ratio is strictly greater than 2^(-E-3)*2^(E+3)=1. The extra third dyadic factor is necessary for this conservative proof, since H>1/2 costs another factor 2; an initial draft used E+2 and was corrected before the final replay.

Thus, conditional on the cited source law and the proven A/B construction, there exists an actual cap in dimension m0=994*(n+1)=221465459362 whose size is strictly greater than tau0^m0. This is a constructive existence bound, not an enumerated list of points. No use of Lu's final capacity theorem is needed to obtain this strict seed.

## 3. Bind both frozen rounds

The previous exact finite-height certificate and dyadic cutoff give, for a strict physical seed of width m,

```
E(m)=14338*ceil((m-1)/6)+6553007
M1(m)=994*(40000*(E(m)+2)+1)
M2(m)=994*(333334*(E(m)+2)+1)
```

The first frozen round uses z=tau0 and returns tau1=2.2296877; the second uses z=2.229673076<tau1 and returns tau2=2.2296884. Substitution gives

```
m0 = 221465459362
m1 = 21042130432700076560994
m2 = 16660691862827603886832005238548310
```

Accordingly the source-law-dependent construction supplies an explicit sufficient finite dimension m2 for a cap of size strictly greater than (2.2296884)^m2. Cartesian powers then yield the strict capacity inequality. No gigantic matrix power, physical enumeration, or allocation proportional to these dimensions is performed. The only still-cited mathematical dependencies are the source geometry/node law and the previously published A/B construction and mass certificates; the final capacity theorem of Lu is no longer needed as a seed. This supplement is a scoped proof simplification, not new digits or an additional catalogue record.

## Reproduce

Use Python 3 with assertions enabled. From the pinned sources below place verify.py, alternating_exact.py, packed_certificate.py, direct_seed.py, dyadic_witness.py in one directory. Run `python3 dyadic_witness.py` then `python3 direct_seed.py`. The original dependencies are checked by exact SHA-256 in the direct checker. Expected: four finite-chain checks, nine exact matrix witnesses across three methods, nine matrix-mutation controls, and the three widths above. The local results are not independent human review or native receipts.

Pinned dependencies:
- https://arxiv.org/html/2611.30110v1
- https://github.com/zpsparks2026/optimizationproblems/blob/23e6ca751abf365bea987227d60d957d74a832a5/falsifai-research/c4a-cap-set/two-score-lu-transfer/verify.py
- https://github.com/zpsparks2026/optimizationproblems/blob/c601dfc31a944375f4623cf3133ea9b925740e67/falsifai-research/c4a-cap-set/ab-two-hole/alternating_exact.py
- https://github.com/zpsparks2026/optimizationproblems/blob/b69aea8ab4f0a60f2f3dbbbadc71790fd22df6c8/falsifai-research/c4a-cap-set/ab-two-hole/packed_certificate.py
- https://github.com/zpsparks2026/optimizationproblems/blob/943181e036e08c586f40fe48eeb3ac96ebfa220f/falsifai-research/c4a-cap-set/ab-two-hole/PHYSICAL_FOREST_TRANSFER.md
- https://github.com/zpsparks2026/optimizationproblems/blob/3ad2ed1fd54ead9b4bff8d8900f8712bd1388211/falsifai-research/c4a-cap-set/ab-two-hole/HEIGHT_SLACK.md
- https://github.com/zpsparks2026/optimizationproblems/blob/98f600b6c4c352b87ce73ccad91f460d2da8b5b4/falsifai-research/c4a-cap-set/ab-two-hole/DYADIC_WITNESS.md

SHA-256 direct_seed.py 9a89f095fe195a7de257b4de958ba9c00bde203390094e1ad9c68d3dc34423b5; direct_seed.json 8f01389b98a5646b9ed2d9235276551df00b5eca217a9e4e55cce1849382a86d. Only own checkers and public mathematical literals are used. No third-party code or unlicensed source data are redistributed. Full native certification and upstream human contributor review remain outstanding.
