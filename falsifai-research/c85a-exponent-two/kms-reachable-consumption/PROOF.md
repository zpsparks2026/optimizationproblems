# Erratum and reachable-state quadratic consumption obstruction

Zach Sparks (falsIF.ai); GPT-6.2 mathematical derivation and same-agent exact finite controls, December 20, 2026. Amendment C scoped analytical companion. Not a universal commutator bound, new catalogue/NSF record, independent review, native receipt, kernel certification or Governor release.

## 1. Correct a substantive error in the preceding note

The original [signed consumption gate](https://github.com/zpsparks2026/optimizationproblems/blob/49d48b5374b701a92eebfb79d80be61c5948e6b1/falsifai-research/c85a-exponent-two/kms-consumption-gate/PROOF.md) misassigned the weighted degree of v. The actual degree convention, fixed in the [terminal moment note](https://github.com/zpsparks2026/optimizationproblems/blob/e56b6e14e005f6b48b2115e754f0ba374dd98fd1/falsifai-research/c85a-exponent-two/kms-first-wrap/PROOF.md), is deg(u)=2, deg(v)=1, deg(y_i)=i-n, deg(z)=0. Hence its proposed y_(n-2)^m v^m has degree -m, not zero. The claimed nm/16 bound on that neutral-space witness is not justified. This erratum replaces that assertion with a corrected neutral witness and slightly weaker bound, preserving the asymptotic obstruction. Neither the [C030 catalogue proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) nor the preceding fixed-radius upper estimate uses the false degree assertion.

## 2. Corrected signed one-step theorem

Use exactly the formal monomial transfer norm and consumption map C of the [fixed-radius note](https://github.com/zpsparks2026/optimizationproblems/blob/3604191cfa0c849db8ee714b567e470c5de2b850/falsifai-research/c85a-exponent-two/kms-fixed-radius/PROOF.md). Let n>=8 and 2<=m<=floor(n/2). The neutral input w=y_(n-2)^m u^m now has degree zero and norm W^m. Then

    ||Cw||/||w|| >= n(m-1)/32.

Proof: write i=n-2, h=1/(4n), a=3/4-2h, b=1-a. For the original repeated coordinate the positive preserving matrix in (v,u) order is P=[[a,sqrt(a(b-h))],[sqrt((a-h)b),b]]. Its output indices i-1,i,i+1 are active. Put Q=[[a,sqrt(ab)],[sqrt(ab),b]]; Q^2=Q, P>=(1-1/n)Q entrywise by the squared positive inequalities (a-h)n^2>=a(n-1)^2 and (b-h)n^2>=b(n-1)^2. Indeed a>=1/2,b>=1/4 and h/a,h/b<=1/n; the square-root bound suffices. Thus for 1<=s<m, (P^s)_(vu)>=(1-1/n)^s sqrt(ab)>=1/8 by Bernoulli and sqrt(ab)>=1/4.

At the next coordinate the signed v-consumption gives y_(i+1) times (A_(i+1)/A_i)[i a_(i+1)-c_i a_n(4n/3+8nz/3)]. Its degree-zero coefficient alpha=(A_(i+1)/A_i)(n/2-2+1/(2n))>=n/4 (ratio >=1). The u-consumption is nonnegative and produces y_n=1/6+z/3. All degree-zero output contributions have nonnegative coefficients, because the negative linear z term cannot enter degree zero during this same one-step map. Preserving prefixes are entirely active and the v-consumption preserves the active count. Thus the weighted mass of just the v-consumptions is >=W^m(n/4)(m-1)/8. This proves the claim, including for the cap m and common count-dependent weights on degree-zero monomials equal across positive-letter levels. No conclusion for m=1 is claimed. Taking m~n/2 shows quadratic growth on the full neutral spaces. Uniformly equivalent norms inherit the lower bound up to the fixed equivalence ratio. No inference about the actual evaluated moment or preserving resolvent is made.

## 3. Exact path reachability saturates the active cap

The prior [peak-active note](https://github.com/zpsparks2026/optimizationproblems/blob/6dcc7a39506d8aa2080bb5222bf63a026ec9dda2/falsifai-research/c85a-exponent-two/kms-peak-active/PROOF.md) proved a deterministic ceiling floor(2(k+1)/3) on the number of active coordinates along a path from the first-wrap seed, n=2k+1. We show this is sharp at the level of admissible individual rewrite paths, and that the corrected gate inputs themselves occur along an infinite subsequence.

Work with the original first-wrap seed y_2 u^(k-1) v (degree zero). All words in the path below have a contiguous coordinate prefix followed by positive letters. Each recursive step crosses the first positive letter through the prefix from right to left, then rotates a surviving letter to the end by KMS. A same-letter preserving crossing of any active y_i has strictly positive coefficient (a_i for v or c_(i-1) for u); a terminal z crossing with u may choose the z/4 term. Thus same-letter rotations can bring the unique v to the front without changing the coordinate indices. The following individual nonzero terms are available in the exact signed polynomial rules:
- at an active i<n-1, u->v increases the index to i+1 (coefficient sqrt(a_i c_i)>0);
- at an active i>2, v->u decreases the index to i-1 (coefficient sqrt(a_(i-1)c_(i-1))>0);
- at an active i<n-1, v-consumption may choose the nonzero negative z term, producing y_(i+1) z, with no surviving positive letter;
- at z, v->u activation replaces z by y_(n-1), with positive gamma at theta=1.

All earlier coordinates left of a consumed positive stay unchanged; newly created coordinates are not crossed again during that step. Coefficients of each selected branch are nonzero; KMS multipliers are positive. This constructs a path in the exact expanded recursion, not a positivity statement about the summed signed coefficient.

After r>=1 cycles (provided 3r+1<=n-1), the path reaches

    y_(3r+1) y_(n-1)^r u^(k-r).

For the first cycle bring v to the front and consume it at the anchor y_2, choosing the negative z term. The result is y_3 z followed by k-1 copies of u. Cross one u through z preserving its z term and convert u->v at the anchor, increasing to y_4. Bring v to the front, activate at z and preserve the resulting u at the anchor. This gives y_4 y_(n-1) u^(k-1). For subsequent cycles generate one v from u by conversion at the anchor (increase index by one), rotate v to front and consume at that anchor (increase by one and insert z immediately to its right, before the existing y_(n-1) tail), generate v from u at the anchor again (increase by one), then activate at z, preserving the new u through the anchor. Through the existing tail choose same-letter crossings at each step. This proves the induction; all needed u letters exist since r<=floor((2k-1)/3)<=k-1 for k>=2. For k=1 the seed itself saturates the bound. At r=floor((2k-1)/3), the active count r+1=floor(2(k+1)/3) attains the ceiling. Every state has neutral degree and fixed token count k+1. Hence a combinatorial restriction on reachable peak alone cannot improve the earlier ceiling.

Now specialize to n=4r+3, k=2r+1, integer r>=2. Stop the first phase after r cycles, obtaining y_(3r+1) y_(n-1)^r u^(r+1). For each of the r tail coordinates in turn, convert a u into v at the anchor (increase its index by one), rotate that v to the front, and cross it through the tail, choosing v->u at the designated y_(n-1) coordinate, thus lowering that coordinate to y_(n-2). Preserve the resulting u through all earlier coordinates, including the anchor, then rotate u to the end. This maintains all-positive word u^(r+1) at each pair of operations, keeps the coordinate order, and never crosses index n. The final anchor is y_(4r+1)=y_(n-2). Thus the final state is exactly

    w=y_(n-2)^(r+1) u^(r+1), m=r+1=(n+1)/4.

This is the corrected one-step witness from section 2, genuinely reachable as an individual path from the actual first-wrap seed for infinitely many n. Its formal one-step lower bound is

    ||Cw||/||w|| >= n(n-3)/128,

even when the domain is restricted to monomial basis states reachable by individual nonzero signed paths and the codomain includes their one-step descendants. This is not a lower bound on the aggregated coefficient of w in the actual signed resolvent: other histories can cancel it. Nor is it a lower bound on the actual first-wrap value, similarity norm or universal C85. A route based only on discarding unreachable basis states cannot eliminate the quadratic one-step obstruction. Quantitative signed cancellation, a quotient by the true moment functional, or different operator geometry is now required.

## 4. Exact reproducibility and release

Run node check.js. It checks neutral charge and token preservation at every simulated recursive boundary, local crossing degree, sharp peak and reachable gate shape, and exact integer matrix/coefficient/Bernoulli comparisons. It rejects the old incorrectly neutral v-word and two deliberately incorrect degree/index controls. Finite checks support the universal induction but do not replace it. No external source code/data redistributed. Classical comparison, KMS and noncommutative telescoping techniques are inherited and no novelty claim is made.

Catalogue: PR681 merged 2026-12-11T08:57:06Z, current 2*; unstarred upper 4. PR803 (Roehrig, December 14) remains open and claims exponent one via fixed K, not the stronger O(log) endpoint. Targeted Feng query returned no same-scope PRs (not exhaustive). The C030 conventional weighted right inverse, invariant 32n ball, Lipschitz 1040/4096, operator norm/error transfer and arbitrary infinite-H identification remain consistent. No new A-eligible universal bound; no catalogue resubmission or NSF increment.

Native priority remains independent source-specific admission, measured authorized full-project host and included allowance for C100/C039 five-target exact public theorem plus C048 strict controls. S192 run 47455464991 both jobs successful rechecked; prior repair 48392184003 completed successfully. Current connector has no new workflow dispatch action. Request exact scoped falsification of this erratum and reachability proof, including old v-word degree rejection and path mass/cancellation boundary. No new execution, receipt, Governor release, expenditure or schedule change claimed.

## Follow-up
The [top-token sector theorem](../kms-top-token-sector/PROOF.md) strengthens the last reachability statement: all paths to the equal-token reachable witness have the same consumption parity sign, so its aggregate coefficient cannot cancel. No moment magnitude or universal bound follows.
