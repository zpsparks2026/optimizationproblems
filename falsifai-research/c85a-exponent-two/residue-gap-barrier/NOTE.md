# Circular residue leakage and resolvent radius obstruction

Zach Sparks (falsIF.ai), with GPT-6.2, December 14 2026 Central / December 15 UTC. Scoped analytical research note; not a new catalogue record, independent review, native execution or kernel certification. Uses classical Lagrange interpolation, geometric sums, and Chebyshev polynomials, not a novelty assertion for those identities. Motivation and construction attribution: [Röhrig PR803](https://github.com/teorth/optimizationproblems/pull/803), Tao's block transfer, our [rooted-walk](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md) and [far-first](https://github.com/zpsparks2026/optimizationproblems/blob/5f14f0c675ce9caad692edfb68601cd48e7c8d24/falsifai-research/c85a-exponent-two/far-first/NOTE.md) constructions. No third-party source redistributed.

## Theorem (scalar, exact)

Let z_0,...,z_K be distinct unit-circle labels, K>=3. Rotate to z_0=1. Let P_j=product_(i!=j)(z_j-z_i), b_j=P_0/P_j, d_j=|1-z_j| for j>=1, d=min d_j, L=sum_(j>=1)|b_j|, m=floor((K-1)/2). Then

    L >= T_m((1+d^2/4)/(1-d^2/4))
      = cosh(2m atanh(d/2)) >= exp(m d)/2,
    sum_(j>=1)|b_j|/d_j >= K/2,
    sum_(j>=1)|b_j|/d_j^2 >= (m+1)^2/4.

In particular center-minimality (|P_0|<=|P_j| for all j) implies L<=K and d<=log(2K)/m. More generally any polynomial bound L<=A K^a gives d=O(log K/K); constant aggregate leakage gives d=O(1/K). Thus the far-first construction cannot be upgraded to a fixed positive center-child gap at all depths by changing only unit-circle labels while retaining polynomial absolute residue leakage on a prefix of length K+1. Splitting among arms, signed cancellation, or changes to operator transfer are not excluded by this statement.

Proof: Lagrange interpolation at the K+1 distinct labels identifies the coefficient of z^K in a polynomial p of degree <K as sum_j p(z_j)/P_j=0. Consequently 1<=sum_(j>=1)|b_j p(z_j)| whenever p(1)=1. For the Chebyshev test put c=1-d^2/2, x(t)=(2t+1-c)/(1+c). Because distinctness and K>=3 imply d<2, the denominator is positive. For all children Re z_j in [-1,c], so x(Re z_j) in [-1,1]. The polynomial
    p(z)=z^m T_m(x((z+z^(-1))/2))/T_m(x(1))
has degree <=2m<K (negative powers cancel), p(1)=1 and |p(z_j)|<=1/T_m(x(1)). Now x(1)=(1+d^2/4)/(1-d^2/4)=cosh(2 atanh(d/2)); use atanh(d/2)>=d/2 and cosh t>=exp(t)/2. This proves the first inequality. For the second use p(z)=(1+...+z^(K-1))/K, whose modulus on children is <=2/(K d_j). For the third put G(z)=(1+...+z^m)/(m+1); p(z)=z^m G(z)G(z^(-1)) has degree 2m<K, value 1 at center and modulus <=4/((m+1)^2 d_j^2) on the circle. The same interpolation proves both estimates. No finite numerical hypothesis is used.

## Signed resolvent obstruction (no absolute-value relaxation)

For ANY distinct unit-circle labels (no residue condition), let
    F(t)=product_(j=1)^K (1+t/(1-z_j))^(-1).
Then Re(1/(1-z_j))=1/2, so Re F'(0)=-K/2 and |F'(0)|>=K/2. Before rotation the identical statement is Re(z_0 F'(0))=-K/2. If F is analytic on a disk of radius R and bounded there by B, Cauchy's derivative estimate gives B>=KR/2. Moreover F has a pole at every -(1-z_j), with no numerator cancellation, hence its Taylor radius is exactly d. Even a signed exact product of common scalar perturbation inverses cannot have BOTH a fixed nonzero analytic radius and a uniform bound as K grows, and under polynomial leakage the radius itself tends to zero. This is stronger than saying the absolute harmonic sum H0 grows: it controls the actual signed first derivative. It applies to the normalized scalar common-perturbation denominator product in the rooted-walk argument, not to the complete matrix normalizer or operator commutator. Other numerators, root-dependent signed weights, cycle cancellations, changing labels off the unit circle, or weighted degree/return balancing might avoid it.

## Consequences and next obligation

The previous far-first improvement removes the degree-one forced gap, and its claimed near-log upper estimate O(s(log s)^2/log log s), s=log_2(1/eps), is not contradicted. The present result rules out obtaining a matching-order-independent radius solely through fixed-radius circular prefix separation plus the same absolute leakage control. It also prevents merely replacing the absolute inverse sum by the unweighted signed sum in a common shift product. A genuine next attempt should cancel the common perturbation through a modified diagonal gauge or exploit actual high-degree return suppression, rather than requiring each prefix denominator to be uniformly analytic. A second option is a new noncircular or distributed geometry with a different leakage proof. None is presently a universal O(s) proof.

Reproduce with node check.js. The exact Gaussian-rational arithmetic checks verify interpolation identities, Chebyshev range at rational circle nodes, geometric and Fejer tests, signed reciprocal identity and mutations. These are support, not a replacement for the analytical theorem. C030 historical weighted contraction row checks also replay; the frozen manuscript's Banach invariant ball and norm transfer remain consistent. PR681 historical catalogue 2* remains listed; PR803 claims exponent 1 with independent replay reported, while O(s) is explicitly open. No new competitive exponent, NSF record, actual native admission/execution, external review, kernel certification or Governor release.
