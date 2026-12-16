# Finite stopped-prefix probability proof (16 December 2026)

Amendment C research supplement, Zach Sparks / falsIF.ai, GPT-6.2 assistance. No capacity record, independent human attestation, native receipt, or kernel compilation is claimed.

## Finite experiment

Use the actual Gu/Wu five-block selected table, whose independent exact window count is 90,979,456 of 2^28 matrices; write q=90979456/2^28 and eta=15q/16. See the pinned finite-node-law and independent-window-count proofs linked below. Fix b>=131, take R=2b+4 independent uniform binary rows and seven extra rows. Reject the entire matrix if the first R rows do not have column rank b. The probability of that bad event is at most (2^b-1)/2^R < 2^(-b-4), by the union bound over nonzero coefficient vectors.

For an oriented one-zero word let h be the plus count (3<=h<=b-1); the two coefficient spaces are nested, of dimensions h and h+1. Work in these abstract coefficient spaces, not the column images, so no full-rank conditioning is required to calculate a transition. Until the prefix stops, the residual dimensions are l and l+1. A uniform next row lowers both, neither, or only the upper residual dimension with probabilities 1-2^(-l), 2^(-l-1), 2^(-l-1). In the last case reject; in the first case decrease l by one. Stop successfully at l=3, including the empty prefix when h=3.

Define P(l)=(15/16)/(1-2^(-l-1)), P(3)=1, P(reject)=0. For every l>=4 direct substitution gives
    P(l)=(1-2^(-l))P(l-1)+2^(-l-1)P(l).
The states success and reject are absorbing. Thus by finite induction the expected potential after exactly R transitions is P(h). Since every unfinished state's potential is at most one, P(h)<=Pr(S)+Pr(U), where S is successful stopping by R and U is unfinished at R. There is no infinite stochastic process or convergence premise here.

Conditional on each successful stopping prefix, the next seven independent rows induce 28 uniform bits on a basis of the residual four-dimensional coefficient space, with the first three vectors spanning the lower space. They lie within the R+7 sampled rows. The event A that the prefix stops successfully and the window is selected consequently has probability q Pr(S). On the full-rank event G the coefficient spaces identify with the actual column spaces and A is exactly the original one-zero rule. The events U and A intersected with G-complement are disjoint subsets of G-complement: an unfinished prefix necessarily leaves nonzero lower kernel after R. Therefore
    Pr(A intersect G) >= q P(h) - q Pr(U) - Pr(A intersect G-complement)
                        >= q P(h) - Pr(G-complement).
The slack qP(h)-eta is eta*2^(-h-1)/(1-2^(-h-1)) > eta*2^(-b). Since eta>1/16, this strictly exceeds the rank loss. This proves the same eta rate with a wholly finite stopped process, including h=3 and h=b-1.

## No-zero rate in the same finite experiment

For k between 5 and b-5, require the first k-4 pivots followed by a four-element affine plane of F2^3 in the next eight rows. The largest pivot is at most k+4<=b-1<R. Every exact pivot event is already decided by then; its probability is product_(j=1..k)(1-2^-j) times 2^(-sum_i(p_i-i)). Enumerating the fourteen planes yields total shift factor 72785/65536. The product is bounded below by the first 32 factors times (1-2^-32): for k<=32 this follows by monotonicity, otherwise use product(1-u)>=1-sum(u) on the finite remaining factors. Uniform signs have excluded tail 2 sum_(i=0..4) binom(b,i)/2^b, nonincreasing in b by coupling a Bernoulli increment. Subtract the rank-failure union bound. At b=131 the exact rational lower bound exceeds B=320731/1000000 by more than 224073/10^12, and for larger b the lower bound cannot decrease. Both rates therefore hold simultaneously in the same finite distribution.

## Exact replay

The source mass is inherited from the independent-window-count result, not re-enumerated. The standalone checker independently reconstructs the fourteen planes, verifies the potential identities for all oriented counts at b=131,141,181,249,637, verifies the exact margins and finite state mass checks, and rejects deliberate short-cutoff/raised-rate and tampered-input controls. It contains no source table or third-party code. The proof of cycle/mixed-reader recovery is separate and remains the actual finite-node law.

Source links:
- Gu original proof: https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/f31ea166ae713a28124b59b8f9ae6d27719db3e9/cap-set-constant/PROOF.md
- Finite node law: https://github.com/zpsparks2026/optimizationproblems/blob/12f91683cf08714dbda9419e30bda6e844b022bc/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/finite-node-law/FINITE_NODE_LAW.md
- Independent window count and its result: https://github.com/zpsparks2026/optimizationproblems/tree/e441c894cac75b02c977b8a1b1403f9021993062/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/independent-window-count
- One-round human-review packet: https://github.com/zpsparks2026/optimizationproblems/blob/0e2c1721d387751c822f45d29be44d69f54917fb/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/source-theorem-review/REVIEW_PACKET.md

No new price or target; C4 > 2.2297185 and >2.2297192 remain conditional research candidates. Human contributor review under the upstream AI-use policy, end-to-end proof review and qualified native certification remain outstanding. This is a finite probability simplification, not a full cap witness or an Amendment A record.
