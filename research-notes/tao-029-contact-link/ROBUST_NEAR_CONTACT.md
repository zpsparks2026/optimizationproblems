# Positive-width near-contact link bound
Zach Sparks / falsIF.ai — 2026-12-11 Central. GPT-6.2 derivation and exact rational checks. Supplement to the exact-contact pair-link result. No literature novelty assertion, unrestricted improvement, independent external verification, full kernel proof, or new native receipt.

**Theorem.** In any R^5 unit-vector code with distinct dots <=1/2, fix a pair u,v with dot t in [2/5,1/2] and a threshold h in [4999/10000,1/2]. Let k count its common h-neighbors (both anchor dots >=h), and e count mutual h-edges among them. Then k<=7 and the following integer caps hold throughout the stated continuous domain:
```
k         0 1 2 3 4 5 6 7
e upper   0 0 1 3 5 7 9 11
```
These caps are upper bounds, not a claim each is attainable. In particular the exclusion of 12 edges does not depend on exact equal-height contacts. The proof gives four linear four-point cuts on a nonzero-width domain.

## 1. Reduction with quantitative perturbation
Put epsilon=1/10000, delta=1/500=20epsilon, s=t/(1+2t) in [2/9,1/4]. Let p0=(u+v)/(2(1+t)), q0=||p0||^2=1/(2(1+t))<=5/14<9/25 and r0=sqrt(1-q0)>=4/5. For a common h-neighbor x, write x=p_x+r_x z_x with p_x its projection on the pair span and z_x a unit residual in R^3. Its two height differences from 1/2 are at most epsilon. The pair Gram inverse has largest eigenvalue <=2, giving ||p_x-p0||<=2epsilon. Thus ||p_x||<61/100, r_x>79/100, and |r_x-r0|<=||p_x-p0|| (||p_x||+||p0||)/(r_x+r0)<2epsilon. Put x'=p0+r0 z_x. Both x,x' are unit and ||x-x'||<=4epsilon. Hence every pair of such points satisfies |x'·y'-x·y|<=8epsilon. Dividing x'·y'=q0+r0^2 z_x·z_y by r0^2>=9/14 shows
 - every distinct residual dot <=s+delta;
 - every h-edge has residual dot in [s-delta,s+delta],
because 9epsilon/(9/14)<delta. In particular residuals are distinct. We retain the h-edge graph on the residual points (nonedges need not have dot below s-delta). Write Smax=1/4+delta=63/250, m=2/9-delta>1/5. The classical exact 8-point Tammes cosine (2sqrt(2)-1)/7 exceeds Smax, as certified by 8-(7Smax+1)^2>0. Thus k<=7. This uses the known Tammes result credited in README.md, not redistributing coordinates.

## 2. Necessary graph conditions survive
For a residual vertex a, its graph neighbors have heights in [m,Smax] contained in (1/5,13/50). Their normalized projections to the plane perpendicular to a have mutual dot <=[(13/50)-(1/5)^2]/[1-(13/50)^2]<1/4<cos(2pi/5). (If a numerator is negative the upper bound is immediate.) Every graph edge in this link has positive residual dot, since m>(13/50)^2. The cyclic gap argument in README.md therefore proves degree<=4 and each vertex link a disjoint union of paths. In particular no K4.

For any two residual anchors a,b with a common graph neighbor, their dot tau satisfies -23/25<=tau<=Smax: the lower bound follows from (a+b)·v>2/5 and Cauchy. Their Gram inverse has operator norm <=25/2. For two common graph neighbors, their heights relative to a,b differ coordinatewise by <=2delta. Their projections on the anchor span differ in norm by <=10delta. The difference of their squared residual lengths is <=20delta (the projection norms are <=1). If their one-dimensional residuals have the same sign (assign a zero residual either sign), the full vectors differ in norm by <=10delta+sqrt(20delta)=11/50<1. This contradicts distinct residual dots <=Smax<1/2. Thus at most one neighbor per residual sign, proving no K2,3 and opposite signs for two common neighbors.

For a diamond, the anchors are an edge, so tau lies in [s-delta,s+delta]. The projection with equal heights s has norm squared 2s^2/(1+tau)<=2s^2/(1+s-delta)<= (1/8)/(5/4-delta)<(317/1000)^2. The middle function is increasing for s>=0 (cross-multiplied difference for b>=a is (b-a)[(a+b)(1-delta)+ab]>=0). The projection of an actual common neighbor differs from this by <=2delta, using the two Gram eigenvalues and height errors. Its norm squared is therefore <(317/1000+2delta)^2<13/125. The two distinct neighbors are on opposite residual signs as just proved; their dot is <=2(13/125)-1=-99/125. If two diamond-missing pairs shared one vertex, their other endpoints would each have dot at least 99/125 with its antipode. Their mutual dot would be >=2(99/125)^2-1>Smax, contradiction. Thus diamond-missing pairs form a matching.

All finite graph conditions in README.md now hold on the positive-width domain, even though the graph no longer represents exact equal residual products. Use its exhaustive integer replay (all graphs through 7 vertices, 840 extremal labeled graphs in one orbit). For k<=6 it gives the same table; for k=7 only the previously classified triangle/reflections/apex graph could have 12 edges.

## 3. Quantitative exclusion of that graph
Suppose it occurs. Name its central triangle A1,A2,A3, reflected vertices Ai' each adjacent to the other two Aj, and D adjacent to all three Ai'. These are unit residual vectors in R^3. All prescribed graph edges have dot within delta of s. For fixed i write p_i and p_i' for the projections of Ai and Ai' on the span of the other two anchors. Both have squared norm <13/125 by the diamond argument. Since the anchors form an edge, their Gram inverse norm <=1/(1-13/50)=50/37. Their two height differences are <=2delta, so ||p_i-p_i'||<=4delta (8/(37/50)<16). Both residual lengths exceed 9/10 and their signs are opposite. Comparing Ai' with the exact reflection 2p_i-Ai gives distance <=2||p_i-p_i'||<=8delta: the residual length difference is <=||p_i-p_i'|| because the sum of projection norms is smaller than the sum of residual lengths.

Let c=2s/(1+s). The nominal projection (c/2)(Aj+Ak) has each height differing from s by <=delta/5, because the anchor dot differs from s by <=delta and s/(1+s)<=1/5. Its two height differences from Ai are thus <=6delta/5. The same inverse norm bound gives projection distance <=2delta (2(6/5)^2/(37/50)<4). Combining the two projection estimates,
 ||Ai' - [c(Aj+Ak)-Ai]|| <=12delta.
This is a deterministic inequality, not an approximate numerical construction.

Sum the three inequalities D·Ai'>=s-delta. With S=A1+A2+A3, the reflection estimates imply
 3(s-delta) <= (2c-1) D·S + 36delta
 <= [(1-3s)/(1+s)] ||S|| +36delta
 <= (3/11)(213/100)+36delta,
since s>=2/9, s<=1/4 and ||S||^2<=3+6Smax<(213/100)^2. But the left side is >=2/3-3delta, and
 2/3 - (3/11)(213/100) -39delta = 32/4125 >0.
Contradiction. This proves the theorem on every real t,h in the stated closed rectangle, without relying on any numerical mesh or on the exact-contact root.

## 4. Actual four-point transfer
Put B=binom(k,2). The upper table gives all four inequalities
 2e<=k+B, 10e<=8k+3B, 5e<=5k+B, 7e<=8k+B.
Each is checked on all eight integer occupancies; together with e<=B they attain the stated table upper value at every integer occupancy. For each coefficient triple (c,a,b)=(2,1,1),(10,8,3),(5,5,1),(7,8,1), a four-subset with distinguished pair u,v and two remaining vertices has kernel a(A+B')+(N-3)(b-cI)AB', where A,B' indicate common h-neighbor status and I indicates their mutual h-edge. Summing over the remaining pair gives (N-3)(ak+b binom(k,2)-ce)>=0. Weight by any nonnegative function of t supported on [2/5,1/2]. These are exact continuous-domain necessary counting cuts, with discontinuous indicator support that must be partitioned exactly in a solver. They do not establish unrestricted infeasibility for 43 points and do not imply any particular solver margin.

## Reproducibility and scope
Run node robust_checks.js; it certifies the rational constant margins and 32 cut rows; the separate Python Fraction exploration independently evaluated the key rational margins (not a separate external review). Run node replay.js in this directory to reproduce the exhaustive finite graph table and exact-contact historical witness/positive-control test. The robust proof uses those same graph conditions with explicit projection tolerances; it does not infer continuity from those tests. Neither near-contact numerical optimization nor a fresh full SDP is claimed. No third-party input data copied. Native execution not performed; independent admission and authorized available allowance remain pending. No catalogue submission, no unrestricted improvement; current comparator Tomar <=43 reported in October/November 2026, Tao catalogue 40–44. See README.md for literature attribution, frozen inputs and comparator links.
