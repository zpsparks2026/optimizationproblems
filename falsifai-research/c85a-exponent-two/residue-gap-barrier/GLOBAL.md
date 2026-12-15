# Extension: bounded noncircular spectral labels cannot evade the global gap barrier

Zach Sparks (falsIF.ai), with GPT-6.2, December 14/15 2026. Scoped analytical note, not an additional catalogue record or independent/native/kernel certification. Extends NOTE.md at 27dc31495c4e6f163c21ab6ee5b69065d55f02eb. Credits: Röhrig's cycle matching, Tao's transfer, and classical Lagrange interpolation. No novelty claim for the elementary identities.

## Global theorem

Let V be a nonempty set with complex spectral labels a_v satisfying |a_v|<=R, where R=sup_v |a_v|>0 is finite. For each v, suppose a prefix contains center a_v and K distinct child labels b_(v,j), also from V, all distinct from a_v; K>=2 is fixed. This includes the two-partition construction where every vertex is a center in one partition and a child in the other. It does NOT assume normality of a full matrix, disjoint prefixes, equal radii, or a finite V.

Let d=inf_(v,j)|a_v-b_(v,j)|>0, and let L be the supremum over centers of the sum of absolute normalized barycentric child residues in NOTE.md. Then

    L >= (1-d^2/(4 R^2))^(-(K-1)/2) >= exp((K-1)d^2/(8 R^2)).

At d=2R interpret the lower bound as infinity; finite leakage then impossible. In particular if L<=A K^p with constants A,p independent of K and R normalized, uniform positive d is impossible: d/R <= sqrt(8 log L/(K-1)). If the global infimum is zero, the conclusion that a uniform gap fails is immediate. The result is about per-prefix total absolute leakage, not the norm of a signed global matching inverse.

Proof: For a center a with |a|>0 put eta=R^2-|a|^2. For every child b, the parallelogram identity gives
    |a+b|^2 <= 4|a|^2+2 eta-d^2.
Use p(z)=((a+z)/(2a))^(K-1) in the Lagrange identity for that prefix (degree <K, p(a)=1). Then
    1 <= L_v [1+eta/(2|a|^2)-d^2/(4|a|^2)]^((K-1)/2).
Choose centers with |a| tending to R (every vertex is a center). Taking the limit proves the first inequality, including the degenerate endpoint by continuity. Use -log(1-x)>=x for the second. No uniformity across centers beyond the stated sup and inf is assumed.

## Signed common-shift obstruction in the same global setting

For each center define F_v(t)=product_j (1+t/(a_v-b_(v,j)))^(-1). The elementary identity
    Re(a/(a-b))=1/2+(|a|^2-|b|^2)/(2|a-b|^2)
gives, for the same eta,
    Re(-a F_v'(0)) >= K/2-K eta/(2 d^2).
Taking centers tending to R proves sup_v |F_v'(0)| >= K/(2R). This does not require the leakage hypothesis. If the whole family is analytic and bounded by B on |t|<r, Cauchy gives B>=Kr/(2R). If analyticity holds on a uniform disk, the poles force d>=r (there is no numerator cancellation). Thus for bounded normalized labels, no common-shift product family over all centers can have both uniform nonzero radius and uniform bound as K grows, EVEN off the unit circle. This is an actual signed derivative, not an absolute-gap estimate. Changing the numerator, allowing cancellation between full cycles, nonuniform depth weights, or changing the operator transfer are not ruled out.

## Why the global condition matters; constructive local escape

One isolated center a=0 and K>=2 children on the unit circle forming a regular K-gon has all center gaps 1, |P_center|=1, |P_child|=K, total leakage L=1, and common-shift product F(t)=1/(1-t^K) (with the standard Kth roots of unity). This is uniformly bounded by 1/(1-r^K) for |t|<=r<1 and has zero first derivative. It is a genuine local escape, but cannot be replicated at all centers with a bounded common set of labels under the global theorem. A complementary reason is that if each vertex is the positive-weight mean of its children and every child is at distance at least d, then along the resulting walk E|a_next|^2>=|a_current|^2+d^2; induction violates boundedness after more than R^2/d^2 steps. This last statement needs finite positive weights summing to one, not complex residues, and follows by expanding squares and cancelling the mean cross term.

## Research consequence

The far-first geometry's fixed first gap is not contradicted, but moving all labels inside a bounded disk rather than on a circle does not by itself produce a uniform all-depth gap/leakage and common-shift radius. Reorient toward cancellations at the full normalizer level or high-degree suppression with a shrinking local radius, or a genuinely different transfer. The strongest previous provisional upper estimate is unchanged. No universal logarithmic endpoint or new catalogue exponent is proved.

Run node check-global.js. The checker uses exact Gaussian rational arithmetic for the two identities, polynomial evaluation, interpolation, derivative bound, and an isolated four-child local escape. It does not sample or prove the abstract supremum limit; that is the analytical proof above.
