# Direct quotient extraction at the frozen cap-set target

21 December 2026. Zach Sparks, falsIF.ai; GPT-6.2 mathematical derivation and same-actor validation. Scoped conventional supplement, not a catalogue entry or independent verification.

## Finite extraction lemma (no dimension restoration)

Let P>Q>0 be integers, z=P/Q, n>=1. Suppose a finite prequotient record family is partitioned into g>=1 dimension-vector groups. Group i has r_i records and a kernel dimension k_i with 0<=k_i<n. Assume that for each nonempty group some admissible common quotient of dimension n-k_i contains an injective image of at least ceil(r_i/2) of its records, and that image is a genuine ternary cap. The following entirely integer criterion is sufficient for Lambda>z:

    sum_i r_i P^k_i Q^(n-k_i) > 2 g P^n.

Indeed one group satisfies r_i P^k_i Q^(n-k_i)>2 P^n by pigeonhole. Divide by the positive P^k_i. Its surviving cap cardinality c_i>=ceil(r_i/2) therefore satisfies c_i Q^(n-k_i)>P^(n-k_i). Product closure of actual caps in F_3^(n-k_i) gives Lambda>=c_i^(1/(n-k_i))>z. This is a finite witness criterion, not a replacement of a finite record family by an assumed asymptotic cap. The genuine cap and injectivity premises are essential.

## Binding to the earlier proposed ordinary construction

Use the retained-record and collision-score construction in Lu arXiv:2611.30110v2, Sections 4.3-4.4, and our source-parametric proposal at c3f1a7cf33df892239e114995a051e9ab035b3e9, Sections 4-6, with its subsequent geometry and special-alphabet supplements. For fixed h and N divisible by w=207, n=N(36h+7). The previous argument groups by the kernel dimension vector, so g<=(1+N/w)^(h-1); k_i<=N(h-1)/w<n. For a fixed realization of signs, coefficients and chain permutation, let W(x)=product A'_(jP)(x)^(-gamma), with each factor positive. By the existing dimension-floor inequality, z^k(x)>=z^(-h(c0+1)) W(x), where c0 is constant in N at fixed h. Lu's Markov/union bound gives the half-retention and cap-image premises provided the actual modified physical and score constructions are valid.

Consequently it suffices that sum_x W(x)>2g z^(n+h(c0+1)). There is no reason to restore dimension n by taking a Cartesian product with a cap of rate s. We are testing a fixed rational endpoint, not asserting a fixed-dimension restored rate. All that matters is the quotient cap's own dimension n-k.

More explicitly, let L and G be the lower logarithmic record and packet rates in the earlier proposal. If its fixed-height asymptotic estimates give log E sum_x W(x)>=N[h(L+G)-C]-o(N) with C independent of h, choose h large enough that h(L+G-36 log z)>C+7 log z. Then at this fixed h, let N tend to infinity along the feasible quota multiples. The polynomial grouping cost, constant floor loss, and factor two are o(N). The expectation exceeds the finite criterion, so some realization exceeds it. The finite lemma then gives an actual quotient cap proving Lambda>z. This order of limits does not demand an n-independent loss in the record-construction stage. It also does not require an independent uniform all-length restoring cap after projection.

This removes the restoration term log(s/z)/207 from the sufficient *target test*. It does NOT assert the stronger identity 36 log Lambda>=L+G at arbitrary z or without the source collision proof. The seed s remains essential inside the alphabet and physical filling rates.

## Exact arithmetic and falsification

Use the previously executed directed certificate in minimal-transfer-20261221 at 9b837d51061a206499d54a03601d4f97a90e2040 and the packet2tag.py logarithm primitive from the clean-packet reconstruction at 63b5cf4574a822d9fbb857856a8c911ce0ab4c69. Use exact files matching SHA256 16ae40d44384a9592c946d87e4c2c83a705e1e67343b0cb66aeccf4887f11274 (MINIMAL_RESULT.json) and f732d35fe91bb157f3986c508b5fcd7f37dc9fb98ff823b6b9a2a3ec5501e189 (packet2tag.py). No rerun of the 155346 packet histograms is needed for this separate extraction change.

Run python check_direct.py in a directory with those inputs. The directed sufficient logarithmic margin L+G+36 log(1/z) is bounded below by

    2443010408162712051276967300621530985310380706321198283588804279739924571253183907 /
    1718198384669994926151101265263089080363318931855907240280064000000000000000000000000000000

approximately 1.4218442002737233e-6. The old conservative directed margin was 1.4198104094989165e-6; the difference of the computed lower bounds is 84198938077/41400000000000000000. This is not an estimate of the actual capacity. The two old failed sufficient checks (larger target 2.2304326 and the old projective family) remain failed; they are not upper bounds. No new digit or record is asserted. A local exact integer regression examined 14520 abstract two-group cases; 5441 met the strict weighted criterion and every one had a group meeting the survival inequality. Two explicit adversarial controls check the strict and group-count requirements. These finite tests are not evidence that the physical premises hold; the lemma above proves the abstract extraction universally.

## Scope

The candidate remains the same exact rational 5576081/2500000. The Tao catalogue was checked on 21 December 2026 and still lists 89217293/40000000 as the starred comparator. The older 2.2296496060029718 is overtaken. No fresh native admission, full kernel compilation, Governor release or independent human verification. The actual geometric, history and packet interfaces of the full construction must still be checked as a single source-linked argument. Catalogue rules require human review of AI-prepared material before submission; no such review is attested. No catalogue PR is made. No third-party raw data redistributed. Credit Lu for the source quotient construction; this supplement specializes its finite extraction to the fixed-target problem, and makes no novelty claim.
