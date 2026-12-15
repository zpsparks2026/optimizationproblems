# Finite-jet strengthening: cancellation of many common-shift derivatives also costs exponential variation

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, December 15 2026. Companion to [signed-cycle mixture barrier](https://github.com/zpsparks2026/optimizationproblems/blob/d82a98b2b7caef7a64c20da355d964ba9eb2a111/falsifai-research/c85a-exponent-two/signed-cycle-mixture-barrier/NOTE.md). Scoped analytical result; no additional catalogue record, claim of novelty, independent review, native execution, or kernel/Governor certification. Credit André Röhrig's cycle matching and Tao's block construction. No third-party source redistributed.

The earlier result assumed a uniform holomorphic bound for the whole mixture. Here no such bound is assumed: instead we control the reciprocal gaps, the maximum cycle length, and only finitely many Taylor coefficients. This directly addresses the proposal to cancel successively more signed derivatives with bounded weights.

## Theorem

Retain the global bounded label set and dimensionless products H_a(t)=sum_C w_C F_C(t) from NOTE.md, with normalized sum of weights 1 at every center and total variation at most W. Assume every cycle length satisfies K<=k_C<=L, where 1<=K<=L are integers, and

    |a/(a-b_(C,j))| <= A,   A>=1,

for every child at every center. Let 1<=m<=L and suppose every H_a has Taylor coefficients h_j at zero satisfying h_1=...=h_m=0. Then

    W >= (3/4) exp(m K/(64 A L)).                      (3)

More generally, if t0=m/(16 A L) and at every center

    sum_(j=1..m) |h_j| t0^j <= eta < 1,

then W >= (3/4)(1-eta) exp(m K/(64 A L)). The assertion also holds for one local circle center and circle children without the global all-centers condition. In particular with A bounded and L/K bounded, flattening m comparable to K forces exponential variation even without any uniform analytic radius/bound on H. Small fixed m is not excluded. For a relative gap of order 1/K this particular estimate no longer forces exponential variation; do not apply it outside its stated gap hypothesis.

## Proof

Set R0=m/(4 A L), so A R0<=1/4, t0=R0/4<=1/16. Each product is holomorphic on a neighborhood of the closed radius-R0 disk: denominators are of form 1+t a/(a-b), whose modulus is at least 1-A R0>0. On its boundary,

    |F_C(t)| <= (1-A R0)^(-L) <= exp(2 A R0 L)=exp(m/2).

The elementary inequality -log(1-x)<=2x for 0<=x<=1/2 follows by integrating 1/(1-x)<=2. Thus |H_a|<=W exp(m/2) there, and Cauchy bounds each Taylor coefficient by W exp(m/2) R0^(-j). The tail beyond degree m at t0 is bounded by

    W exp(m/2) sum_(j>=m+1) 4^(-j)
      = (W/3) exp(m/2) 4^(-m)
      <= (W/3) exp(-m/2),

since ln 4>=1. Hence |H_a(t0)-1|<=eta+(W/3)exp(-m/2).

By the exact square identity in NOTE.md, choose an extremal center with (1+t0)|a|^2>=sup |a_v|^2 (or use the actual local circle center). Every child product then satisfies |F_C(t0)|<=(1+t0)^(-K/2). As ln(1+t)>=t/2 for 0<=t<=1, this gives

    |H_a(t0)| <= W exp(-K t0/4)
               = W exp(-mK/(64 A L)).

The coefficient c=mK/(64AL) satisfies c<=m/64<=m/2. Combining both estimates by 1<=|H_a|+|H_a-1| gives 1-eta<=(4W/3) exp(-c), proving the theorem. No uniform analytic bound, common pole separation across centers other than the explicit reciprocal-gap cap, or real weight hypothesis is assumed. All finite-jet conclusions apply to the actual Taylor coefficients of the signed rational products, not formal samples.

## Constructive local control: arbitrarily many vanishing derivatives are feasible

There is no absolute finite-jet impossibility. For any positive K,m, pick m+1 distinct x_l=l/(m+1), l=0,...,m, and K distinct offsets d_j=j/[2K(m+1)], j=1,...,K. Put

    c_(l,j)=(1+i(x_l+d_j))/2,    b_(l,j)=1-1/c_(l,j).

At center 1 the children all have modulus one, are distinct across all arms, and have 0<x_l+d_j<1, so |c_(l,j)|<=1 and the common reciprocal gap bound A=1 is valid. Indeed each arm's offsets lie in its own half-interval, and the map c->1-1/c is injective. Let P_q(x) be the coefficient of t^q in product_j (1+t(1+i(x+d_j))/2)^(-1). It is a polynomial in x of degree q whose leading coefficient is

    binom(K+q-1,q) (-i/2)^q,

because expanding each factor gives compositions of q into K nonnegative parts, with the same leading coefficient product. This is nonzero. The evaluation matrix (P_q(x_l)) for q,l=0,...,m is therefore invertible: triangular change from monomials to this polynomial basis has nonzero diagonal and the ordinary Vandermonde matrix is nonsingular at distinct x_l. There are unique complex weights w_l solving sum_l w_l P_q(x_l)=1_(q=0). These give exact Taylor cancellation through m. If m<=K, (3) with L=K,A=1 applies, forcing W>=(3/4)exp(m/64). This is a constructive local counterexample to any blanket assertion that signed cancellation is impossible; the actual obstacle is cost as matching order increases. The local control does not construct compatible global residue maps or a full differential normalizer.

## Evidence and limitations

Run node finite-jet-check.js. Exact Gaussian rational arithmetic constructs the local weights by elimination, verifies every coefficient, distinct labels and the leading polynomial coefficient via finite differences. The negative control transfers one unit of weight from arm 1 to arm 0, preserving normalization but breaking the first derivative. Exact scalar controls verify chosen radii and exponent constants. These are supplementary to the analytical proof, not a substitute for Cauchy's theorem or a universal operator bound. The two restricted mixture obstructions eliminate bounded-weight common-shift cancellation across only long cycles under their respective hypotheses, not non-common shifts, short cycles, ordered derivative terms or a different nonalgebraic pencil. The strongest previous provisional commutator upper estimate is unchanged. Continue research toward genuine mixed-length/non-common-shift constructions. Native independent admission and actual proof execution pending; no additional catalogue entry or NSF record claimed.
