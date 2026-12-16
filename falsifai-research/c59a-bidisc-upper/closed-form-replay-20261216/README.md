# Bidisc Bohr radius: closed-form multinomial verification, 16 December 2026

Zach Sparks (falsIF.ai), with GPT-6.2 mathematical and computational assistance.

This is a different author-side verification of the existing frozen bound, not a new numerical improvement or independent-party confirmation:

    K_2 < 0.302825279490987594821834194063173855725667276928270628.

## Mathematical proof

The original [proof](https://github.com/zpsparks2026/optimizationproblems/tree/2c194c8b616f61670044a092a2da4518286746fb/falsifai-research/c59a-bidisc-upper) establishes Schur admissibility via the unitary Cayley resolvent. Its [normalized transfer](https://github.com/zpsparks2026/optimizationproblems/blob/6340a3ade85766b6c130736759f283ee644a27c1/falsifai-research/c59a-bidisc-upper/NORMALIZED_REPLAY_20261216.md) reduces the finite violation to a nonconstant coefficient sum of G greater than one. In the notation of that proof, G(rz,rw)=(1+P(z+w)+Qzw)/(1-L(z+w)-Jzw), where P=i*r*s, Q=-r^2, L=r*(E*c-i*s)/(E+1), J=-r^2*(E-1)/(E+1). Retain the exact original r,t,E and c,s parameterization. No upstream source code or dataset is republished.

For nonnegative u,v put d=u+v. The formal power series geometric expansion of the denominator inverse gives

    h[u,v] = sum_{k=0}^{min(u,v)} binom(d-k,k)*binom(d-2*k,u-k)*L^(d-2*k)*J^k.

Indeed, the k copies of Jzw leave u-k copies of Lz and v-k copies of Lw, with multinomial coefficient (d-k)!/(k!(u-k)!(v-k)!). Negative indices are zero. Multiplication by the numerator gives

    g[u,v] = h[u,v]+P*(h[u-1,v]+h[u,v-1])+Q*h[u-1,v-1].

This formula is exact and needs neither the earlier coefficient recurrence nor its contraction/error induction. Reflection symmetry permits computing u<=v and weighting off-diagonal terms twice. At degree 128 there are 4224 distinct nonconstant coefficient representatives, representing 8384 terms; 93665 closed-form summands including the constant were evaluated. The code uses directed integer interval endpoints at scale 10^digits: rational conversion and interval multiplication take exact signed floors and ceilings; each multinomial integer is nonnegative, so scaling preserves inclusion. Interval addition and sign reversal preserve inclusion. Consequently the rectangular complex enclosure contains every actual coefficient, even under severe cancellation. Its minimum and maximum Euclidean norms are bounded with exact integer square roots. The weighted sum lower endpoint exceeds one, yielding the original strict Bohr upper bound by finite-sum continuity.

## Reproduction and scope

Run Python 3 without -O: python direct_multinomial.py > result.replay.json. Compare result.json byte-for-byte. Executed script SHA-256 cc453cb4f3d218f8ca13d20022273c43e7f70706761200200edda54dac2cbd4d; result SHA-256 a2cc858d82f47bb700689336a6b0abece5205bc35e7ceeada1742c9837403929. The two exact directed precisions 130 and 145 have nested positive intervals. The 145-digit normalized surplus is greater than 3.562885892487965166702227e-54, less than 3.562885892487965166702228e-54, and its enclosure width is less than 2.119e-96. Exact rational comparison also placed it strictly inside the earlier 90-digit normalized recurrence enclosure. The degree-94, radius-minus-10^-54 and zero-rotation truncations are strictly negative. These are finite-test controls, not lower bounds on K_2.

The new formula is an alternative mathematical coefficient certificate, not an improved extremal family or new record. Original unitary family and rational parameter are attributed to Patel/Jacob/Jiu/Feng and prior work as in the pinned original proof. No native execution, native receipt, Governor release, Lean/kernel certification or independent second-party verification was obtained in this run. The public catalogue asterisk remains appropriate, and the existing consolidated catalogue submission still requires human contributor review and authenticated submission.
