# Sharp joint pricing of nested near-antipodal localizers

Zach Sparks — falsIF.ai, 2026-12-16. Mathematical derivation and exact local arithmetic generated with GPT-6.2; native independent admission/execution pending. Scoped optimization theorem, not an unrestricted kissing-number improvement.

## Statement and proof

Use the physical quartet Gram domain, unnormalized row T_(D,b), local pair polynomial L_b, function K_b and cap B=75404499/6250000 in the preceding sharp-pricing proof at immutable [4dcd4639](https://github.com/zpsparks2026/optimizationproblems/tree/4dcd4639e5143bd3115365181f140931293c5ef6/research-notes/tao-029-near-antipodal-sharp-pricing). Let J be any nonempty finite collection of thresholds D_j in [0,13/100], caps b_j in [0,B], and nonnegative real multipliers w_j. Write F_b(d)=(301/200)d²(2-d)² K_b(d). Then

    max_G sum_j w_j T_(D_j,b_j)(G)
    = max_{d in {D_j : j in J}} sum_{j: d<=D_j} w_j F_(b_j)(d).

This is the exact joint maximum, not the sum of separately optimized rows. The expression is a maximum of finitely many linear forms in the dual multipliers. It includes zero weights and zero thresholds, and permits arbitrary positive normalization of each row by absorbing the normalization into w_j.

Proof: put M equal to the right side. The earlier proof gives L_b <= F_b(d) with d=1+g_xy and shows F_b increasing on [0,13/100]. Define H(d)=sum_{j:d<=D_j} w_j F_(b_j)(d). For any d within the threshold range, the smallest threshold >=d has the same active set as d, so H(d)<=M by monotonicity. If d lies beyond every threshold, H(d)=0. The qualifying anchor pairs across the union of selectors form a matching (the common-vertex obstruction 2*(87/100)^2-1>1/2). If exactly one anchor qualifies, its combined contribution is <=H(d)<=M. If two qualify, their defects d,h are both <=13/100. The earlier double-pair lower bracket V/d >= -1370324623/156250 holds for each b in [0,B], irrespective of which selector includes that pair. Since K_b(d)>30000, for each d>0 one has L_b <= rho F_b(d) with rho=1370324623/4687500000 <3/10. For d=0 both terms vanish. Nonnegative weights imply the combined contribution of both pairs <=rho(H(d)+H(h))<=2rho M<=M. No qualifying pair gives zero. This avoids incorrectly optimizing both pairs separately at different incompatible thresholds.

To attain M if the winning d>0, use the preceding rank-three equality Gram with off-diagonal entries (d-1,u,u,u,u,s-1), s=(115210-4100d)/164000, u²=ds/4. It has exactly one qualifying pair at every selector that includes d, and none otherwise. Its value equals F_b(d) for EVERY b simultaneously because the minimizing s is independent of b. Thus H(d)=M. If M=0, the identity Gram attains zero. This proves the claim for the stated universal physical quartet domain. QED.

## Exact check and example

For unit weights on the b=4 rows at thresholds 174 and 180 (D=13/100 and 1/10), the joint maximum is 144627791/40000, whereas the sum of the individual maxima is 762282151738511789/160000000000000. This is a 24.108% reduction in that separable pricing overestimate. It is not a reduction of the entire optimizer objective. The winning threshold is 180.

The companion Python checker uses the pinned predecessor's standard-library exact arithmetic source, generates 3158 rational physical quartets, 72 nonnegative integer weight vectors (including all 21 singleton cases, zero, all-one, and 48 seeded mixed vectors), and checks 227376 weighted atom inequalities. 50 vectors strictly improve over summed independent maxima; negative-weight input is rejected. An independent equality-family substitution agrees with the endpoint formula. To replay: from this directory run PYTHONPATH=../tao-029-near-antipodal-sharp-pricing python joint_price.py. Its generated joint_results.json SHA-256 is 84ae51979d4630e834de053cbdcee833a6dfca9c395b3c825ed64edfdbe43dff (Python 3 standard library). Source SHA-256 e144fdf6e9a02082b89ea1a5506587404643c99667df07c91c4de767ced876c0. These finite controls are supplemental to the conventional proof, not the universal proof itself.

This certifies only the joint nonnegative scalar threshold subfamily, not the remaining scalar/PSD/graph terms or an unrestricted separation. No claim of novelty or catalogue record; no new external data redistributed, no native receipt, Lean certification or Governor release. Tao's catalogue lists 40–44; Tomar's Oct 27, 2026 preprint reports tau_5<=43. No stricter unrestricted result is asserted.
