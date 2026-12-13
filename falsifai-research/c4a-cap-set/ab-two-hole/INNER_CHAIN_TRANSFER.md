# Elementary inner-chain and uniform cone-loss certificate

Zach Sparks, falsIF.ai; generated and locally checked by GPT-6.2, 13 December 2026. Supplement to the frozen ordinary computational proof candidate Lambda > 2.2296884 (first round > 2.2296877). No new capacity digits, independent referee check, human contributor verification, native falsIF.ai admission/receipt or Lean certification asserted.

## A finite, uniform chain length without eigenvalue theory

Use the grouped-node transfer matrix from ZeHua Lu's public preprint, arXiv:2611.30110v1, section 5.3 and Table 2 (https://arxiv.org/html/2611.30110v1), with entries K = [[a,b],[c,0]], where a = beta eta_b t, b = beta eta_b, c = beta B_b. Here the input arity is distinct from the matrix entry b. Take the exact lower table floors. The desired rate h is one of s^251, v^640, p^137 q^6, p^9 q^718/U0^3, with the corresponding arities 252, 641, 144, 182 respectively; the last full step also has the positive multiplier U0^3.

Let delta = 10^-19, alpha = 992/1000, r = h(1+delta), and v0 = (1,c/r)^T. The following two rational comparisons suffice:

    a >= alpha*r,      a*r+b*c >= r^2.

They give K v0 >= r v0 and K e0 >= alpha*r v0 componentwise, with e0=(1,0)^T; in the second comparison the second coordinate is c >= alpha*c. Induction with nonnegative K gives (K^n)[0,0] >= alpha*r^n for every n>=1. Bernoulli's inequality, itself an induction, yields

    (K^n)[0,0] >= alpha*h^n*(1+n*delta).

At every n >= 10^17, the coefficient is at least (992/1000)*(101/100) = 3131/3125 > 1. Consequently a common finite chain length d=10^17 suffices simultaneously for all four inner rates in each of the two frozen rounds; the same argument applies after multiplying the 182-input chain matrix by U0^3. This is a deliberately coarse sufficient bound, not an optimal length, not a feasible direct simulation, and no loop of that length is executed.

The accompanying standalone checker reconstructs the exact prices from the published parameter strings and verifies both stronger comparisons for all eight matrices. It checks strictly positive margins, rejects an inflated delta and an inflated initial factor, and retains exact rational arithmetic throughout. This replaces the inner spectral-to-finite-chain step only. The physical node law and construction of the weights remain cited dependencies.

## Uniform finite loss for every in-cone integer record

For A marked and B active-ordinary positions satisfying 718 A >= 9 B and 137 B >= 6 A, put D=98312 = 137*718 - 9*6, u=718 A-9 B, w=137 B-6 A. Use Euclidean divisions

    u = D*d*g1 + r1,    w = D*d*g2 + r2,
    0 <= r1,r2 < D*d.

Then consume d*(137*g1+9*g2) marked positions and d*(6*g1+718*g2) active ordinary positions in complete length-d chains. If A',B' are the leftover counts, the exact inverse identity gives

    D*A' = 137*r1+9*r2,    D*B' = 6*r1+718*r2.

Hence 0 <= A' < 146d and 0 <= B' < 724d for every record length and ordering, including boundary rays and the origin. Fixing the leftover positions incurs a factor at least min(1,X^(-146d))*min(1,Y^(-724d)) relative to X^A Y^B, independent of the record. This is one of the constant-loss factors in Lu's Proposition 5.2; the other translate/fiber losses and the underlying actual node construction remain exactly as in that cited proposition. No claim to reprove Appendix C or produce a numerical finite cap of specified dimension is made here.

These deductions bind the previously implicit finite-chain choice and uniform leftover bound to the exact frozen parameters; neither depends on an asymptotic extrapolation from sampled finite records. They combine with the earlier two-hole path construction and outer rational transfer. Full formal certification still requires the source physical filling theorem and all actual witness bindings.

## Reproduction

Run python3 inner_chains.py with assertions enabled. Expected: eight inner-chain witnesses, 2530 cone-division controls, 21 negative controls. All counts are local same-generator evidence, not independent confirmation. The checked source SHA256 is 1602e9be1ebbdd105064d0bff93c489efc5fbc206766e969326fcdf3bc68e7bf; JSON SHA256 is 34763ea27e7f3527ae682ed44f69f0baac09fea549f2ec6433a4ecd3ff39aa1a. Attribution and prior-art scope remain as in PROOF.md; the public preprint is not described as refereed literature.
