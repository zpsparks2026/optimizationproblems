# Mixed-length exact jet cancellation and a sector-shift analytic-radius obstruction

Zach Sparks (falsIF.ai), mathematical derivation with GPT-6.2, December 15, 2026 UTC. Scoped analytical research note, not a universal commutator upper/lower bound or an additional catalogue record. Independent external review, substantive native execution and kernel certification pending. Credit André Röhrig's cycle matching and Terence Tao's block template. Prior work: [PR803](https://github.com/teorth/optimizationproblems/pull/803), [signed-cycle mixture and finite-jet barriers](https://github.com/zpsparks2026/optimizationproblems/tree/1bff181c8441531fb5defb4b05051332f6ec1364/falsifai-research/c85a-exponent-two/signed-cycle-mixture-barrier). No third-party source redistributed. The standard Lagrange interpolation, Chebyshev and subharmonic mean inequalities below are not claims of novel mathematical methods.

## 1. Exact finite jets with uniformly bounded signed variation: a constructive escape from the comparable-length hypothesis

Consider the scalar resolvent model

    H(t) = sum_i w_i (1+t)^(-k_i),

where the lengths k_i are positive integers. Require H(0)=1 and H(t)-1 to have zero coefficients in degrees 1,...,m. The coefficient at degree j of (1+t)^(-k) is (-1)^j k(k+1)...(k+j-1)/j!, a polynomial of degree j with nonzero leading coefficient. Triangular change of polynomial basis therefore makes the jet conditions equivalent to

    sum_i w_i p(k_i) = p(0) for every polynomial p of degree <=m.

For any integers K>=1,m>=1 take exactly m+1 lengths

    k_i=K(1+8 i^2), 0<=i<=m,
    w_i=prod_(j!=i) k_j/(k_j-k_i).

Lagrange interpolation at zero proves all jet conditions exactly. In particular the weights are rational, sum to one, and alternate in sign. Let W=sum_i |w_i|. Cancellation of the common factor K gives

    w_0=prod_(j=1)^m (1+1/(8 j^2)),
    w_i/w_0=(-1)^i [2/(1+8 i^2)] (m!)^2/((m-i)!(m+i)!)   (i>=1).

The second identity follows by factoring j^2-i^2 into (j-i)(j+i) in the product and collecting the two factorials; the missing j=0 term gives the factor 1/(1+8i^2). The factorial ratio is <=1 by comparing the i factors in m!/(m-i)! with those in (m+i)!/m!. Since sum_(j>=1) j^(-2) <2 (integral comparison),

    w_0 <= exp(1/4) <4/3,
    W <= w_0 (1+sum_(i=1)^m 2/(1+8 i^2))
      < (4/3)(1+1/2)=2.

Here exp(1/4)<4/3 follows from comparing its series with the geometric series. Hence exact cancellation of an arbitrarily long finite jet at variation <2 is possible if the maximum length is K(1+8m^2). This does not contradict the earlier comparable-length finite-jet obstruction.

## 2. Quadratic length spread is necessary in the equal-factor model

Conversely let any finite collection of lengths in [K,L], 0<K<L, and complex weights satisfy the above moment conditions through degree m. Use the polynomial

    p(x)=T_m((2x-L-K)/(L-K)),

where T_m is the Chebyshev polynomial. Its magnitude on [K,L] is <=1 by T_m(cos theta)=cos(m theta). Consequently

    W >= |p(0)| = cosh(m log((sqrt L+sqrt K)/(sqrt L-sqrt K)))
      >= cosh(2m sqrt(K/L)).

For the equality use T_m(cosh t)=cosh(mt), parity and direct inversion of cosh. For the inequality use log((1+x)/(1-x))>=2x for 0<=x<1, by differentiation. Thus W<=2 implies L/K>=4m^2/(arcosh 2)^2. If L=K, even the degree-one moment is impossible because the weights sum to one. Together with Section 1 this gives the exact order Theta(m^2) for the least length ratio allowing W<=2 in this model. The upper construction uses integer lengths, so no relaxation from discrete to continuous lengths is needed. The lower is valid for complex weights.

This is an algebraic scalar model, not an operator construction. The equal-factor resolvent corresponds to choosing identical normalized shifts; in a distinct-label spectral block one can formally set the artificial vertex-dependent shift to (a-b)t to get each normalized denominator 1+t, but the actual differential recurrence does not supply that choice. Repeated identical child labels are not a valid distinct-spectrum diagonalization. No all-row nonlinear matching or bounded operator transfer follows from Section 1.

## 3. Vertex-dependent shifts in a sector: uniform analytic radius is impossible even without a length-ratio restriction

The preceding escape concerns finite jets only. Here is a complementary obstruction that also allows unequal factors within each cycle, arbitrary mixed lengths, and no upper bound on the factor magnitudes.

Fix a finite family of products

    F_C(t)=prod_(j=1)^(k_C) (1+lambda_(C,j) t)^(-1),
    H(t)=sum_C w_C F_C(t), sum_C w_C=1, W=sum_C |w_C|.

Assume all nonzero lambda lie in the closed sector |arg lambda|<=theta for a fixed 0<=theta<pi/2 (zero factors allowed), and each cycle satisfies sum_j Re lambda_(C,j)>=S>0. Let H be holomorphic on a neighborhood of the closed disk |t|<=r, r>0, with |H|<=B there, and assume H-1 vanishes to order at least m+1 at zero. Individual poles may cancel; only H needs the disk hypothesis.

Set gamma=1-2theta/pi>0, tau=2W/S, and

    delta=min(1,(r/(2 tau))^(1/gamma)),
    p=2 arcsin(delta/2)/pi.

Then

    B+1 >= 2^(m+1) 2^(-1/p) (W+1)^(-(1-p)/p).        (A)

In particular for fixed W upper bound, S lower bound, r lower bound and theta upper bound strictly below pi/2, B grows at least exponentially with m. One can choose the common tau using an upper bound on W and lower bound on S; the same proof then uses those constants. No maximum length or upper factor bound is assumed. This closes the mixed-length escape for the uniform analytic disk objective whenever the positive sector and total-strength hypotheses remain uniform.

Proof. On the open unit disk in z use the principal power t(z)=tau(1-z)^gamma. Since Re(1-z)>0, arg t lies between -gamma pi/2 and gamma pi/2. The same closed-sector assertion holds continuously on the boundary, including t(1)=0. Thus Re(lambda t)>=0, every denominator has modulus >=1, and |H(t(z))|<=W throughout the closed disk. This uses only the rational expressions, which have no pole there. At z=0, t=tau>0 and

    |1+tau lambda| >= 1+tau Re lambda,
    prod_j |1+tau lambda_j| >= 1+tau sum_j Re lambda_j >=1+tau S.

Therefore |H(tau)|<=W/(1+tau S)<1/2, so |g(0)|>1/2 for g(z)=H(t(z))-1. On the boundary arc |1-z|<=delta of relative angular measure p, |t(z)|<=r/2. The maximum modulus principle applied to (H(t)-1)/t^(m+1), removing its singularity at zero, gives

    |g(z)| <= (B+1) 2^(-(m+1))

on that arc; everywhere else |g(z)|<=W+1. The subharmonic mean inequality for log |g| at zero gives

    log(1/2) <= p log((B+1)2^(-(m+1)))+(1-p)log(W+1).

For possible boundary zeros one can first use the continuous subharmonic function log(|g|+eta), eta>0, apply the two constant bounds plus eta, and let eta decrease to zero. Rearranging proves (A).

In the equal-factor construction of Section 1, theta=0, S>=K>=1 and W<2; hence the analytic disk bound necessarily diverges exponentially for fixed r, even when K is fixed. Exact finite-jet cancellations alone do not supply a uniform analytic coefficient radius. For more general complex gap reciprocals whose arguments approach +/-pi/2, theta need not be uniformly bounded away from pi/2; then p can shrink and (A) may no longer rule out a uniform B. Shifts with changing sign or phase outside a common acute sector, vanishing total strength, non-product ordered derivative insertions, and cancellations across non-scalar operator entries are not excluded. No universal lower bound for m_H follows.

## 4. Reproduction and release status

Run node check.js (original exact BigInt/rational controls). The checker constructs the Lagrange weights for m=1,...,32 and K in {1,2,7,19}, compares the factorial formula, power moments and rising-factorial jets, tests the Chebyshev lower on the constructed families, and rejects a missing weight or changed length. It verifies rational Gaussian sector signs and denominator inequalities and an out-of-sector negative control. It also reruns the pinned C030 scalar row and norm-product controls. The analytic mean inequality, holomorphic power map and universal polynomial argument are given above; finite controls are not proofs of those principles or actual operator transfer.

C030 public proof at [8c5434b](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) was reread in this iteration: the complete weighted norm, TL=I-E, source invariant ball, actual nonlinear contraction with factor 1040/4096, last-column commutator and arbitrary Hilbert-space scaling remain internally consistent. This is another same-agent analytical review, not independent external validation or a formal kernel replay. The [catalogue](https://teorth.github.io/optimizationproblems/constants/85a.html) on December 15 lists historical 2*; [PR803](https://github.com/teorth/optimizationproblems/pull/803) remains open and claims C85=1 with independent replay of an earlier pinned revision reported in its body. The exact O(log(1/epsilon)) endpoint remains open in that submission. Targeted Feng same-scope PR search returned no matches; not exhaustive. No stronger quantitative upper bound than the preceding provisional path-balanced estimate is established here. No new catalogue submission, NSF record, native admission/execution receipt, kernel certification, independent verification, or Governor release is claimed. Native request and exact artifact references are tracked privately in the campaign ledger.
