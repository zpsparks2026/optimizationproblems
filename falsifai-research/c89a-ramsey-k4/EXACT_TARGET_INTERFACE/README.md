# Exact target interface for Ramsey multiplicity K4

**Conditional research note, 13 December 2026.** Zach Sparks, falsIF.ai; GPT-6.2 assisted derivation and implementation. Not a numerical record claim, catalogue submission, verified graphon witness, native falsIF.ai receipt, Lean proof or Governor release. The two decimals below are mathematical targets only: this note does not assert that a valid witness attains either.

## Public inputs and attribution

G. Du's currently listed 7,680-class unequal-weight step-graphon density is the exact rational B/H, with public values B = 43133078093193858132940512814247320603077851983207056817218843229588995277024 and H = W^4 D^6, W = 503316504, D = 2^24. See the [catalogue, problem 89a](https://teorth.github.io/optimizationproblems/constants/89a.html), [Du's PR #697](https://github.com/teorth/optimizationproblems/pull/697) and [A. Can Li's independent base-density replay](https://github.com/teorth/optimizationproblems/pull/697#issuecomment-7640995477). The replay covers the base density, not any new refinement or the finite-coloring transfer. Du's pinned certificate is at commit 7a90379e6ccdb4b74fc9b5367e3d151960dbc837, with CC BY-NC-SA 4.0 noted at the source. No source certificate, code, matrix entries, weight vectors, amplitude vectors, or private witness-derived correction is reproduced or downloaded by this note or its checker. All inputs here are publicly reported mathematical scalars or proposed target decimals.

## Exact implication

Suppose a lawful, valid new graphon has monochromatic K4 density F_new and a complete independently reviewable mathematical/computational proof establishes F_new - B/H <= u/v, with integers u and v, v>0. For a target L/S with L,S positive integers, it follows that

    S (B v + H u) <= L H v   ==>   F_new <= L/S.

This follows by addition and multiplication by positive denominators. For a correction represented by integer d in the public normalization H (i.e. F_new - B/H <= d/H), the equivalent sufficient condition is

    d <= floor(L H / S) - B.

If d exceeds that floor, the certificate F_new <= (B+d)/H alone does not establish the target; it does not prove that F_new actually exceeds the target. Both target decimals in the checker are strictly smaller than Du's unrounded density, not merely smaller than the catalogue's outward decimal.

For a valid graphon the usual random-label/random-edge realization yields C(K4) <= F_new: for every n>=4 the expected proportion of monochromatic four-sets equals F_new, so some finite coloring is at most F_new, then pass to the limit. This is an ordinary conditional proof; the checker does not prove the witness or the stated correction.

## Reproduce the arithmetic

Run `python check_target.py` (Python standard library only), or `python check_target.py --target 0.0301388301229194 --correction-upper NUM/DEN` with an independently established exact rational upper bound on the density correction. Do not substitute a floating-point estimate or an unverified correction. Output `conditional_arithmetic_pass` means only the supplied scalar inequality passes, not that its physical/mathematical premises are true.

The checker was executed locally with Python 3.13.5 on 13 December 2026: 14 internal checks passed, including exact rational equality, integer boundary and boundary+1, rational boundary and boundary+1/H, zero correction, and noncompetitive target rejection. Local code SHA-256: 609153e18b367605d6440bc7e7ca329dc35428942c8090437fe740bad072ebf3. The exact public-normalization integer thresholds are:

| Proposed target | Largest sufficient d |
| --- | ---: |
| 0.0301388301229194 | -145657295672324215962023905610692960076873343764849493809124363 |
| 0.0301388301229195 | -2542656128327132345968175206834047500866613890813362933808000 |

These are thresholds, not observed corrections. Any arbitrary valid witness satisfying a suitable proven correction bound qualifies for the mathematical implication; no source-specific correction or source-derived witness is published here. Intended-use rights for the separate numerical investigation and actual human contributor review remain unresolved. This source-free scalar interface does not clear either gate, does not authorize obtaining the original source for any use, and does not change the catalogue. No novelty of the scalar implication is asserted.
