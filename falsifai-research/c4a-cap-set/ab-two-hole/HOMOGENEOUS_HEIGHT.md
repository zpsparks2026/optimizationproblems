# Homogeneous record classes with the fixed 2048-stage height

Zach Sparks / falsIF.ai, GPT-6.2 derivation and exact local checks, 2026-12-14. Scoped integration of HEIGHT_SLACK.md, HOMOGENEOUS_COUNT_TRANSFER.md and FINITE_RATE_BINDING.md. Not a new capacity digit, explicit finite cap, independent review, native receipt, or catalogue entry.

Let tau be the frozen target, t=1-3/10^8 the adjusted price factor, and f=2.2292. For m>=82 the previous height-slack proof gives a lower bound on adjusted in-cone record mass P'_m:
 
    P'_m/tau^(994m) >= 0.32 (f/tau)^994 t^414 [r (f/tau)^994 t^414]^(m-1).

The exact lower constants are 0.32 (f/tau)^994 t^414 > 1/4 and r (f/tau)^994 t^414 > 1+delta, where r=1.242940 and delta=25/10^6 for tau=2.2296877, and r=1.243300 and delta=3/10^6 for tau=2.2296884. Both whole-ppm margins are checked as exact rationals; increasing either by one ppm fails the sufficient inequality.

Put n=m-1. The binomial theorem gives (1+delta)^n >= choose(n,k) delta^k for every 0<=k<=n. Partition records by their marked and active ordinary counts (A,B), with A+B<=138m. There are at most C=(138m+1)(138m+2)/2 classes. The two exact witnesses choose(n,k) delta^k>4C are:
 
| target | n | k | dimension 994m | strict integer lower factor on best class mass / tau^(994m) |
| --- | ---: | ---: | ---: | ---: |
| 2.2296877 | 2097152 | 52 | 2084570082 | 19349 |
| 2.2296884 | 16777216 | 50 | 16676553698 | 37 |

These are finite combinatorial record-block dimensions, not enumerated cap sets. At least one homogeneous class has cardinality H and common adjusted weight X'^A Y'^B with H X'^A Y'^B > tau^(994m). Its records are concatenable at the fixed return endpoints, with distinct retained words or isolated/scalar records recovered as in PROOF.md and PHYSICAL_FOREST_TRANSFER.md.

For the previously proved physical height d=2048, let Q=98312*d=201342976. Repeat any selected class j times with j a positive multiple of Q. Its total marked and active counts are jA and jB. Since P=718A-9B and R=137B-6A are nonnegative integers in the cone and 137P+9R=98312A, 6P+718R=98312B, use exactly jP/Q first-ray chains and jR/Q second-ray chains of length d. These are nonnegative integers and consume all actual positions exactly. No mixed-chain leftover positions occur. The signed forest theorem and finite-stage binding apply to this actual disjoint forest. There are at most 2049 nonempty translate levels. The physical fiber lifting incurs a constant c>0 independent of j, not a factor per repeated record. For the single common composition choose one canonical physical cap and place it in the appropriate marked/active positions by coordinate permutations; the disjoint union over the concatenated records remains a cap by the previously proved synchronized-record recovery. Thus

    r_3(994 m j) >= c (H X'^A Y'^B)^j.

Taking roots along j in Q times the positive integers gives Lambda >= (H X'^A Y'^B)^(1/(994m)) > tau. This makes the integration of short finite height, explicit homogeneous selection and exact mixed-ray tiling independent of any explicit estimate of c. It still depends on actual cited source geometry and the simultaneous source node law, and on the pinned outer record proof. It does not convert a finite cap into an asymptotic bound by assumption.

Replay: python3 homogeneous_height.py > replay.json; cmp replay.json homogeneous_height.json. Both binomial coefficients are computed by exact multiplicative recurrence and compared with Python comb. Six negative controls reject the inflated margin, half-sized block at the chosen binomial index, and zero growth. No giant matrix powers or giant cap enumeration. Script SHA256 d837ada74bf8182adf50529aba967a2c0a16e4bdf7528eb6ca5243b6acaf7a87, output SHA256 9e33966c43b3f585fb15b491c2ef79e44bb4c401c4c44f05b183d2d0851b7f13. Git blobs 120bbcfce9bf7ca18b73e5a2f48b90fcef1b4465 and fa79a8d2e48921e7961cc6a67e431a67ceaef553. Source credit and unresolved human verification/native admission boundaries are as in FINITE_RATE_BINDING.md. No new target or catalogue submission.
