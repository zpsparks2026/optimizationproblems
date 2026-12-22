# Bidisc Bohr radius: saturation of the strict row-zero reserve

21 December 2026 (US Central date). Zach Sparks (falsIF.ai); GPT-6.2-assisted derivation and author-side exact arithmetic. Research supplement for human review; not a catalogue submission or independent validation.

## Exact claim and scope

The same degree-20 certificate and conventional proof as the [parent reserve note](../README.md) yield the additional scalar consequence

**K2 >= 302825279371520587302263 / 10^24 = 0.302825279371520587302263.**

This improves our previous public decimal lower bound 0.302825279371511 by exactly 9.587302263e-15 and Tiruviluamala's listed starred lower bound 0.302825279371 by 5.20587302263e-13. This is a minor scalar consequence of the unchanged witness, not a new matrix construction, SDP or global optimality statement. Comparator: catalogue main 6bea031e084b9550fbbbd6401fd12701be38f753, constants/59a.md blob cc73956a30a9b33603c7e7ed66ff2e039db8bd04; no overlapping open 59a PR in the reviewed list.

## Proof supplement

In the earlier reserve argument, the only perturbed entry of the residual matrix is row-zero diagonal, whose exact initial dominance margin M and perturbation scale Q are recorded in [the full author-side replay](../full-replay-20261221.json). The entire permitted strict dominance interval for this specific perturbation is 0 <= d < 2M/Q. All other rows and all 228 cube blocks are unchanged. Use

d = floor(10^30 * 2M/Q)/10^30 = 451491390406655727/10^30.

The supplied exact integer checks prove d < 2M/Q, so positive definiteness remains strict; increasing this d by 10^-30 crosses the strict reserve boundary. The zero-margin equality is checked but not used for the bound. The swap-symmetric second inequality follows as before. Weak duality therefore transfers the degree-20 bound B-d, with B=4503599626089511/2^52, at r=6056505587/20000000000.

Apply the previously established Newman homogeneous coefficient bound A_n <= 2 sqrt(n) and the rescaling identity for s >= r:

U_N(s) = (s/r)(B-d) + sum_{n=2}^{20} 2 sqrt(n)(s^n-s r^(n-1)) + sum_{n=21}^{N} 2 sqrt(n)s^n + s^(N+1)(N+2-(N+1)s)/(1-s)^2.

The final term is the exact geometric sum of (n+1)s^n, majorizing the remaining tail. Round each square root upward with integer square root at scale 10^50. For N=100, the exact rational upper budget is strictly below 1 at the stated radius. N=60 also passes. Consequently the parent positive-real-function reduction proves the bound. No additional analytical premise beyond the parent proof is introduced.

## Actual execution and controls

The attached Python 3 standard-library Fraction calculation was executed locally in this invocation. Key outputs:
- maximum dominance reserve approximately 4.514913904066557276082392605897319724842998955545793266e-13;
- selected reserve 4.51491390406655727e-13, strict residual margin positive;
- endpoint budget slack 2.430460464577081826645082221193664005649363693002118836e-24;
- next 10^-24 grid point budget slack -2.948685875272448017508639044004087503428914279418838444e-24;
- former reserve at new endpoint budget slack -5.149139040788455470627800464927441571355165731489712060e-14.

The negative controls are limitations of this sufficient certificate, not upper bounds on the Bohr radius or a claim that the original LMI becomes infeasible. The row-zero margin and all matrix validity conditions are inherited from the prior exact full replay at parent commit 7ddf33dad72ddc7bd0a09f86675bfc9eebef7abc. This invocation re-read that report, not the original compressed matrix bytes. To reproduce the complete argument, lawfully retrieve the original witness from Tiruviluamala's pinned 059163751e408b5b9ebebb0ce750ddda023480d0 source, verify its hash and run the parent matrix verifier, then run `python3 check.py` here. No source data or upstream verifier is redistributed. Credit to Nakul Tiruviluamala, Bassem Abi-Farah, Will Kirschenman, G. Du, Reid Ryo Kawane, Devin Wright, Gupta and the prior cited methods remains unchanged.

Human contributor review, actual claim-specific native falsIF.ai verification, full kernel proof and independent human replay remain outstanding. No Governor decision or release is asserted. This supplement is distinct from the older frozen publication-review branch and does not establish a catalogue entry or an accepted record. The present arithmetic lever is now exhausted at the stated strict reserve/grid; prioritize submission review and native verification rather than further decimal tightening.
