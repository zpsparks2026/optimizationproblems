# Alternate node-law route: strict lower bound 2.2296864

Zach Sparks / falsIF.ai, GPT-6.2 derivation and exact local computation, 2026-12-13. This is a deliberately weaker competitive alternative to our frozen 2.2296884 candidate, not an additional record claim. It replaces the more demanding original grouped-node rates by the common rates in the cited competing v2 theorem. It does not independently reprove that theorem, certify a kernel result or assert native validation, Governor release, human review or catalogue acceptance.

## Source-law interface

Cite deletfsi, cap-set-growth-constant, commit 31f13067357a8e237af064b931f5fd94bdba61dc, versions/v2/CapSetLowerBound:
- NodeRecoveryAndAllNZ.lean: nodeColor_recovery and signedNodeColor_recovery (299–345); bOpt1 (346); nodeColor_allNonzero_prob_ge (407).
- PreAcceptSoundAndEta.lean: nodeColor_oneZero_prob_ge (564).
- SignedFlipAndType1.lean: flipNodeColor_recovery (60), flipNodeColor_allNonzero_wt_ge (84), flipNodeColor_oneZero_wt_ge (140).

The recovery hypotheses include equality of the sums of the signed input words, not equality of the unsigned sums. For a zero-sum triple with equal sums, the output colors sum to zero, and equal output colors force equal inputs. The pointwise weighted acceptance inequalities use eta=313456390457/10^12 for one-zero inputs and B=288788/10^6 for all-nonzero inputs, for each b>=144. In the fixed-height forest, independent fresh edge signs and the common node draw implement exactly that interface: place the sums of the signed input words in a common translated cap at each level. Use the same node law for both rates and the recovery operation; do not combine different partial-coloring distributions. All five arities 144,182,183,252,641 lie in its range. These statements are cited mathematical dependencies; the upstream repository reports a Lean replay, which we have not independently rerun. Its CC BY-NC-SA code and tables are not included or adapted here. The numerical constants and mathematical statements are used by reference. Lu's published geometry (arXiv:2611.30110v1) and our earlier A/B forest geometry remain necessary.

## Finite inner and outer comparisons

The previous A/B construction is unchanged: 28-row alternating macros with two erased seven-dimensional ports, 994 retained dimensions. With beta=z/3, D0=12+44s, V=48+2D0*v, x=(4+4z)/V, y=1/16, U0=beta*eta*(3x+180y), r0=B/(eta*(3x+180y)), the four price tests use (arity,t,h) = (252,251/22,s^251), (641,640/D0,v^640), (144,137x+6y,p^137*q^6), (182,3r0+178y,p^9*q^718/U0^3). Define a=beta*eta*t, b=beta*eta, c=beta*B. The raw rational prices in alternate_node.py are reduced by the factor 999999997/10^9. Put alpha=99/100, delta=1/10^7, d=131072, r=h(1+delta). Exact tests show a>=alpha*r and a*r+b*c>=r^2, and alpha*(1+d*delta)>1. Thus u_0=1,u_1=a,u_(j+2)=a*u_(j+1)+b*c*u_j implies u_j>=alpha*r^j by induction, and u_d>h^d by Bernoulli. The four finite-chain price conditions follow, using the same physical forest transfer with fixed height d+1.

The exact directed-rounded forward and reverse DPs and packed-polynomial evaluation give entrywise main lower enclosure L and two tail upper enclosures T1,T2 with X=V*p, Y=128*q, normalization f=2.2292 and tilt 1.00001. For each enclosure the checker constructs explicit positive rational column witnesses normalized to first component 1:

    L v >= R v; L e0 >= v/2
    T_i w_i <= U w_i; T_i e0 <= w_i

R>U, R^256>=8 U^256. Nonnegative matrix induction and the earlier cone-subtraction identity then give normalized in-cone mass >= R^n/4 for n=N-1>=256. For target tau, H=(f/tau)^994>1/2 and R*H>1+5/10^6, exactly. The four checked transitions are:

| input z | strict target tau | R | U |
|---|---|---|---|
| 2 | 2.2293447 | 1.066660 | 1.052 |
| 2.2293447 | 2.2296859 | 1.241910 | 1.225 |
| 2.2296859 | 2.2296864 | 1.242180 | 1.225 |
| 2.22967738322 | 2.2296864 | 1.242180 | 1.225 |

The last input is the strict source lower bound (versions/v2/Solution.lean, strict_v2), giving a one-round competitive alternative. Independently of that seed theorem, the first three transitions start from the binary cap. Using the already-proved dyadic loss formula with d substituted, let g=7d+2, e=3154d, E(m)=g*ceil((m-1)/6)+e+ceil(e/69), for a seed cap of width m and mass at least z^m. The inequalities z/2<28/25, (28/25)^6<2, prices<101/100 and (101/100)^69<2 yield c>=2^-E(m) uniformly across all retained in-cone records. For n=200000*(E(m)+3), the actual physical count relative to tau^(994(n+1)) is strictly greater than (c/8)*(1+5/10^6)^n >= 1 by Bernoulli in blocks of 200000. Thus M(m)=994*(n+1) is a sufficient physical seed width for the next round. Starting from {0,1} in dimension 1 (non-strict input at z=2 suffices), the three widths are 83375211505600994, 2534609108893816761056908000994, 77052198355811395324108591942358176908000994. These are sufficient existence dimensions, not enumerated point lists. Taking Cartesian powers of a strict cap witness establishes the strict asymptotic bound.

The weaker source law did not attain the original frozen target in the exploratory main-certificate test; this is not a falsification of the original rates. Against the listed 2.22967738323* (WU2026-v2, merged #733 on 2026-12-13), this route exceeds the listed endpoint by 0.00000901677. The main 2.2296884 candidate is unchanged, and no second record is claimed.

## Reproduce

Use Python 3 with assertions enabled. Put alternate_node.py and the three pinned own checkers in one directory, then run python3 alternate_node.py. It writes alternate_node.json. No external source code, matching table or dataset is needed to replay these arithmetic checks.

- https://github.com/zpsparks2026/optimizationproblems/blob/23e6ca751abf365bea987227d60d957d74a832a5/falsifai-research/c4a-cap-set/two-score-lu-transfer/verify.py
- https://github.com/zpsparks2026/optimizationproblems/blob/c601dfc31a944375f4623cf3133ea9b925740e67/falsifai-research/c4a-cap-set/ab-two-hole/alternating_exact.py
- https://github.com/zpsparks2026/optimizationproblems/blob/b69aea8ab4f0a60f2f3dbbbadc71790fd22df6c8/falsifai-research/c4a-cap-set/ab-two-hole/packed_certificate.py
- https://github.com/zpsparks2026/optimizationproblems/blob/943181e036e08c586f40fe48eeb3ac96ebfa220f/falsifai-research/c4a-cap-set/ab-two-hole/PHYSICAL_FOREST_TRANSFER.md
- https://github.com/zpsparks2026/optimizationproblems/blob/98f600b6c4c352b87ce73ccad91f460d2da8b5b4/falsifai-research/c4a-cap-set/ab-two-hole/DYADIC_WITNESS.md
- https://github.com/deletfsi/cap-set-growth-constant/tree/31f13067357a8e237af064b931f5fd94bdba61dc/versions/v2

Exact local replay: 16 inner comparisons, 36 outer rational matrix witnesses, 52 negative controls. SHA-256 alternate_node.py 900a8ee69c6e97633011cefefb2ad60911b5e0079ca52f05041008c33219d32a; alternate_node.json df84afe38e5b8a3b6c32526eb74b65e7fc83f61a61fc1ba63a436bf2c3f8a154; alternate_node.log 0faef491cf79364a7518542d6f5f568093c0fa1e353351fe4a5ccb87e46a7559. The calculation is local evidence only. Formal and independent review of the full transfer, native admission and actual kernel execution remain outstanding. Upstream contribution requires human review and verification under its AI policy; no automated attestation or upstream PR is made.
