> **ERRATUM (December 20, 2026):** The original neutral witness below is incorrect because deg(v)=1, not 2. The corrected neutral u-word and quadratic obstruction, including an explicit reachable-state path theorem, are proved in [the erratum](../kms-reachable-consumption/PROOF.md). The original text is retained below for provenance; do not cite its nm/16 neutral-space assertion.

# A linear active-position obstruction for the signed monomial transfer

Zach Sparks (falsIF.ai); GPT-6.2 derivation and same-agent exact controls, 20 December 2026. Amendment C scoped analytical companion. Not a universal norm lower bound, catalogue/NSF record, external review, native receipt, kernel certification or Governor release. Inherits [C030](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), Tao (arXiv:1805.11131), [quantitative envelope](https://github.com/zpsparks2026/optimizationproblems/tree/127436715c6118c390651a6273856d68f46578b0/falsifai-research/c85a-exponent-two/kms-quantitative-envelope/), and [fixed-radius transfer](https://github.com/zpsparks2026/optimizationproblems/tree/3604191cfa0c849db8ee714b567e470c5de2b850/falsifai-research/c85a-exponent-two/kms-fixed-radius/). No novelty assertion about nonnegative matrix comparison.

## Claim and exact scope

Let C be the one-step signed consumption map (remove one positive letter, strip delta) in the positive-only neutral formal monomial state spaces of the fixed-radius theorem, before the preserving resolvent or terminal evaluation. Use its weighted coefficient l1 norm with common active weight W and terminal monomial radius R. In fact the following lower bound works with any positive weight depending only on active count for degree-zero monomials, equal across input and output positive-letter levels. Let n>=8 and 1<=m<=floor(n/2). On the peak-m spaces (token budget 2m), there is an actual neutral monomial input for which
    ||C w||/||w|| >= n m/16.
Consequently no uniform O(n) consumption-operator norm estimate in this family of norms can eliminate the active-position factor, even with the signed linear-minus-quadratic coefficients combined. This statement is about formal coefficient spaces, NOT a lower bound on the original moment, the resolvent, or norms of actual operators.

## Proof

Put h=1/(4n), i=n-2, a=a_i=3/4-2h, b=1-a, c_i=b-h. Take w=y_i^m v^m, where y_j=x_j/A_j, A_j=8n/d_j. It is neutral (each y_i has degree -2, v has degree 2) and its initial norm is W^m. Cross the first v through the m original active coordinates from right to left; the remaining m-1 v's are untouched. All preserving branches through these repeated original coordinates have active output index i-1,i,i+1, all strictly below n. Thus no terminal polynomials or activation markers appear in preserving prefixes. In v,u order their summed scalar transfer is
    P=[[a,sqrt(a(b-h))],[sqrt((a-h)b),b]].
Compare with Q=[[a,sqrt(ab)],[sqrt(ab),b]], which is entrywise nonnegative and satisfies Q^2=Q. Since a>=1/2, b>=1/4 and sqrt(1-x)>=1-x for 0<=x<=1, entrywise P >= (1-1/n) Q. Products of entrywise nonnegative matrices preserve this ordering. For s>=1 and s<m,
    (P^s)_(vv) >= a(1-1/n)^s >= (1/2)(1-s/n) >= 1/4
by Bernoulli's inequality; the same lower bound holds at s=0.

At the next original coordinate, the signed v-consumption produces y_(i+1) multiplied on its right by
    (A_(i+1)/A_i)[i a_(i+1)-c_i a_n(4n/3+8nz/3)].
Its degree-zero coefficient is
    alpha=(A_(i+1)/A_i)(n/2-2+1/(2n)) >= n/4
since A_(i+1)/A_i=sqrt(a/c_i)>=1 and n>=8. The other (u) consumption produces y_n=1/6+z/3 with a nonnegative scalar coefficient. Thus every branch contributing to the degree-zero projection has nonnegative coefficient: the negative z term in v-consumption has positive terminal degree and cannot contribute to that projection during this single step. The formal output state is retained without subsequent crossing. Colliding degree-zero monomials therefore add, not cancel. In particular all v-consumption branches retain exactly m active coordinates and have weight W^m, including when imposing the cap at the resulting recursive boundary. The total norm contribution of these branches alone is at least
    W^m alpha sum_(s=0)^(m-1) (P^s)_(vv) >= W^m n m/16.
Divide by the input weight. The same proof with arbitrary common count-dependent weight at degree zero works because v-consumption preserves m and both levels have the same weight. For n>=8, m=floor(n/2) yields Omega(n^2) on these spaces. Uniformly equivalent norms (equivalence constants independent of n and levels) inherit the lower bound up to their fixed ratio; count weights alone do not repair it. Positive-level-dependent renormalizations are not excluded but must account for distortion at initial and final levels.

## What this rules out and what it does not

The previous upper bound O(n A) is order-sharp for the one-step norm over the full neutral formal spaces, not just an artifact of separating signed v terms or an overly crude sum of positions. This does not imply that the particular first-wrap starting words reach these test states with sufficient mass, that their downstream signed functional is large, that the preserving resolvent cannot cancel, or that C030 has a superlinear spectral root. It gives no lower bound for universal C85. The test input has m active coordinates initially, unlike the first-wrap seed with one coordinate. A useful next step must exploit reachable-state restrictions, a quotient by terminal evaluation, cancellations after multiple consumption steps, or different operator geometry; a uniform one-step coefficient-norm O(n) estimate in the present family is impossible.

## Reproducibility

Run node check.js. Exact integer inequalities check the entrywise comparison after squaring positive quantities, alpha's rational lower bound before the positive ratio, Bernoulli lower bounds for every s in the checked range, and a rejected stronger coefficient control. These finite checks supplement the general proof, not an independent replay or native result. No third-party source is redistributed. The existing catalogue 2* remains, with PR803 open for exponent one (not the exact O(log) endpoint); no new A-eligible bound. Native full C100/C039 and C048 source-specific admission, measured full-project host and included allowance not confirmed; no dispatch, receipt or Governor release.
