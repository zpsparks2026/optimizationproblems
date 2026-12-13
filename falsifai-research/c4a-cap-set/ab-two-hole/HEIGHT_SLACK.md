# Finite-height reduction via strict price slack

Zach Sparks / falsIF.ai, mathematical derivation and exact local computation by GPT-6.2, 2026-12-13. Scoped supplement to the A/B two-hole proof, not new capacity digits or independent/native verification. Depends on Lu, arXiv:2611.30110v1, Lemma 5.1 and source geometry, and the existing outer and physical transfer proofs.

The earlier explicit common chain length d=10^17 was a consequence of choosing prices very near the inner spectral boundaries, rather than a necessary feature of the construction. Keep both frozen target bounds (2.2296877 and 2.2296884) and change each of the four positive prices (s,v,p,q) by the same factor t=99999997/100000000. Recompute all dependent parameters, including D=12+44s, N=48+2Dv, x=(4+4z)/N, and the mixed child mass and zero ratio. Do not leave the old inner weights fixed.

## Elementary finite recurrence

For each of the four normalized inner chain comparisons in each round, let K=[[a,b],[c,0]] and h be its adjusted target; for the second mixed chain absorb the per-stage positive child factor by dividing its target by that factor. Put delta=4/10^6, R=h(1+delta), alpha=124/125. The exact checker verifies a>=alpha R and aR+bc>=R^2. If u_j=(K^j)_00, then u_0=1, u_1=a, u_(j+2)=a u_(j+1)+bc u_j. Induction gives u_j>=alpha R^j. For d=2048, alpha(1+d delta)>1, so Bernoulli's inequality gives u_d>h^d. This proves all eight strict finite-chain comparisons without calculating huge matrix powers. The layer height in the mixed forest is d+1=2049. The unchanged physical forest argument therefore applies with this smaller fixed d.

## Preserve the existing outer target

Since 0<t<1, D'=12+44ts>=tD and N'=48+2D'tv>=t^2 N. Thus X'=N'tp>=t^3 X, Y'=128tq=tY. For any fixed retained record with A marked and B active ordinary seven-slots, the weight X'^A Y'^B is at least t^(3A+B) X^A Y^B. There are exactly 138 seven-slots per macro, hence 3A+B<=414m for a path of m macros. Cone membership and the admissible binary words do not depend on prices. Every old in-cone record therefore remains usable, with total polynomial mass P'_m>=t^(414m)P_m. No need to rerun or alter the original tail certificates.

Use the previously established lower bound P_m>=0.32 f^(994m) r^(m-1), for m>=82, f=2.2292, r=1.242940 and 1.243300 in the two rounds respectively. With tau the corresponding frozen target, x0=(f/tau)^994, the exact checker establishes 0.32 x0 t^414>1/4 and r x0 t^414>1+2/10^6. Consequently P'_m/tau^(994m)>(1/4)(1+2/10^6)^(m-1). The physical forest supplies the same form of positive uniform constant c, now computed with d=2048 and adjusted prices. From the previous finite-witness bridge, a sufficient conservative c is L^(-(7d+2))*4^(-3154d) since all four adjusted prices are in (0,2). Thus for n=m-1>=max(81,ceil(2000000/c)), the cap cardinality strictly exceeds tau^(994m) by Bernoulli's inequality. This is a symbolic sufficient dimension, not an enumeration or a claim that the cutoff is optimal. A finite witness can seed the second round by the same Cartesian padding argument as before.

## Reproduce and scope

Run python3 height_slack.py (stdlib; do not use -O). Expected: 8 exact inner-chain certificates, 4 rejection controls; conservative outer margins floor to 25 ppm and 3 ppm respectively. The public checker is newly authored, using Lu's printed five rate floors and the prior frozen literals. Local source SHA256 c364abcdfb115643e49fd8c31b65a9dbc1a30857be90a79b175dba2cd0504d3a; result JSON SHA256 0cf3a72c7aada522cfc74047ed89cf294d706ebc3444cc459949e51a6a364bf7. No unlicensed source code or tables redistributed. No Lean execution, independent admission or human verification in this supplement.

Pinned dependencies:
- https://arxiv.org/html/2611.30110v1
- https://github.com/zpsparks2026/optimizationproblems/blob/943181e036e08c586f40fe48eeb3ac96ebfa220f/falsifai-research/c4a-cap-set/ab-two-hole/PHYSICAL_FOREST_TRANSFER.md
- https://github.com/zpsparks2026/optimizationproblems/blob/583371cd686682e7a441253cdf6c8fa6d52ab20f/falsifai-research/c4a-cap-set/ab-two-hole/INNER_CHAIN_TRANSFER.md
- https://github.com/zpsparks2026/optimizationproblems/blob/3924828eb217da73cdd2f5169371ee94c7bae115/falsifai-research/c4a-cap-set/ab-two-hole/RATIONAL_TRANSFER.md

The exact computation is a local replay, not an independent reviewer or native falsIF.ai receipt. The ordinary mathematical transfer remains reliant on the cited source law. The frozen public candidate remains unaccepted and independently unverified; no new record or catalogue submission is claimed.
