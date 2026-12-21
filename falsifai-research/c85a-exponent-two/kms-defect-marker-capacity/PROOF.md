# KMS capacity obstruction to defect-tagged outer projection extraction

Zach Sparks (falsIF.ai), analytical derivation and same-agent exact controls by GPT-6.2, December 21, 2026. Amendment C scoped analytical companion; not a new catalogue record, external independent verification, native validation, or Governor release. No novelty claim for KMS cyclicity, column polar normalization, or noncommutative normal ordering. Inherits [C030](../PROOF.md), [actual weighted-gauge KMS model](../kms-moments/NOTE.md), and [projected outer trace](../kms-projected-outer/PROOF.md), pinned parent 112ff88c381ac1b7a5babd4552e1b27103b7656d.

## 1. The homogeneous column capacity lemma

In the concrete C030 Cuntz algebra, use t=(sqrt(5)-1)/2, u degree 2, v degree 1, inner state phi satisfying phi(ab)=t^g phi(ba) for homogeneous a of degree g. If a finite family a_j has degrees g_j and sum_j t^(-g_j)<1, its column operator cannot be bounded below. Indeed if P=sum a_j* a_j >= cI for c>0, then P is in the degree-zero C*-algebra. Inverse-closedness and continuous functional calculus give P^(-1/2) there. Put q_j=a_j P^(-1/2), homogeneous of degree g_j. Then sum q_j* q_j=I, hence each q_j is a contraction. KMS gives phi(q_j* q_j)=t^(-g_j) phi(q_j q_j*)<=t^(-g_j). Summing contradicts phi(I)=1. Thus there are common approximate kernel unit vectors xi_k with sum ||a_j xi_k||^2 ->0. This is an actual operator argument, not a finite moment relaxation. Strict inequality is essential: v*,u* have degrees -1,-2, their capacity t+t^2=1 and their column is an isometry by the Cuntz range partition.

## 2. Normal ordering reduces rightmost-defect contexts

Use actual D=D0, X=X0, R=[D,X]-I=e_(1,n)r and block projection P_i=e_(i,i)I. D and X have combined degrees +1 and -1, R degree zero; e_(j,k) has degree k-j. For nonnegative K let M_K be the linear span in B(H^n) of L R W where L is any bounded left multiplier and W any word in D,X with at most K D letters (unlimited X letters). This includes every defect-containing word whose rightmost defect has at most K D letters after it. It is also the span of L R X^b D^a for 0<=a<=K,b>=0. Proof: within the suffix exchange DX=XD+I+R. The swapped term reduces inversion count; the identity term decreases suffix length; the extra-defect term moves the rightmost R to that insertion, absorbs all preceding factors into L and leaves a shorter suffix with no increase of D count. Induction in lexicographic order of suffix length and inversions terminates. The converse is immediate. Arbitrarily long and arbitrary-norm left multipliers are allowed; no similarity condition number is used.

For each sorted suffix, R X^b D^a P_i has only block (1,i) possibly nonzero, call its inner coefficient c_ab. Its inner degree is g_ab=a-b-(i-1), by subtracting the matrix-unit degree from the combined word degree. Zero coefficients may be treated as having the indicated degree. The total column capacity over ALL sorted suffixes with a<=K is

    S(i,K) = sum_(a=0)^K sum_(b>=0) t^(i-1-a+b)
           = t^(i-3) sum_(a=0)^K t^(-a)
           = t^(i-5-K) (1-t^(K+1)).

Here 1-t=t^2. This count uses a geometric series, not an assertion of operator-norm convergence of the suffix sum. Any particular linear combination involves only finitely many suffixes, so the column lemma applies if S(i,K)<1.

## 3. Uniform similarity-invariant obstruction

For any T in M_K with S(i,K)<1, choose unit vectors in P_i H^n annihilated approximately by all the finitely many right factors in a sorted expansion of T. Then ||T xi_k||->0 and P_i xi_k=xi_k. For any bounded invertible similarity S on the full H^n, apply S and normalize the vectors: ||S xi_k||>=1/||S^-1||, hence

    || S(P_i-T) S^-1 || >= 1.

By continuity this holds for the norm closure of M_K, and simultaneously for every bounded invertible S, even one depending on n. It also holds for any target acting identically on P_i H^n. For all i>=5, K<=i-5 gives S(i,K)<=1-t^(K+1)<1. For i=4,K=0 the exact capacity is t<1. In particular for terminal F=P_n, n>=5, a defect-tagged norm approximation of error <1 requires a context with at least n-4 D letters after its rightmost defect; for penultimate E=P_(n-1), n>=6, at least n-5. For i>=6 the simple capacity test fails at K=i-4 (S>1); this is not an existence statement. Pure X contexts, even arbitrary degree and arbitrary left multipliers, are excluded for i>=4.

This rejects a large class of proposed short projection-extraction formulas, including X^(n-1)R as a marker to be inverted merely from the left. It does not exclude defect-free words, longer D contexts, or reconstructing the marked cycle without reconstructing its projections. It does not show a superlinear norm-product obstruction and does not rule out a new geometry. The exact next obligation is to use long D-context capacity or exploit a defect-free spectral calculus for the actual pair, rather than assume cheap projection extraction. The existing projected probe spectral scale does not by itself give a universal exponent.

## 4. Reproduction and assurance

Run node check.js. Exact Q(t) arithmetic checks the geometric identity and its strict threshold through i=512, and rejects the next threshold for i>=6. Exact finite 2x2 matrices verify rightmost-defect normal ordering for all D/X suffixes of length <=9 with R defined as their commutator minus I; these are structural controls, not near-identity commutator witnesses. The Cuntz range partition gives the exact analytic boundary counterexample. Same-agent checks are not independent or native execution.

The actual C030 weighted inverse, invariant point-source ball, 32n nonlinear ball, Lipschitz 1040/4096 and arbitrary infinite-dimensional Hilbert-space norm/error transfer were reread. Current catalogue 2*; PR681 merged 2026-12-11, unstarred upper 4; PR803 open with fixed-K exponent 1+2/K implying exponent one, not exact O(log). Targeted same-scope Feng PR search empty, nonexhaustive. No new A-eligible bound. Source-specific independent native admission, measured full-project host and included allowance for C039/C048 remain unconfirmed; no new execution or Governor release.
