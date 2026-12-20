# Corner-weighted factorial-tail obstruction for C030

Zach Sparks (falsIF.ai); mathematical derivation and same-agent exact controls by GPT-6.2; 20 December 2026. Amendment C scoped analytical result, not a new catalogue/NSF record, independent review, native validation, kernel certificate or Governor release. Classical KMS cyclicity and trace spectral radius arguments; no novelty claim.

## Statement and scope
Use the concrete weighted-gauge C030 construction in the [pinned original proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) and [KMS factorial-tail note](https://github.com/zpsparks2026/optimizationproblems/tree/f82eda4c93d1906febf0450d340e1f4852611ef0/falsifai-research/c85a-exponent-two/kms-factorial-tail/). D=D0, X=X0 on H^n, E=[D,X]-I=e_(1,n)r, degrees D=+1, X=-1, E=0. The inner Cuntz gauge gives a KMS state phi_H with parameter t=(sqrt(5)-1)/2; outer weights w_i=t^(-i)/sum_l t^(-l). The restriction of phi(Y)=sum_i w_i phi_H(Y_ii) to the degree-zero C*-algebra is a trace. Let a,b,e>0 bound the three operator norms after any one bounded invertible similarity, OR suppose the joint spectral radius of {D/a,X/b,E/e} is <=1. Set M=ab, x=(1-t)M, h=floor(n/2), w=w_1=(1-t)t^(n-1)/(1-t^n). Then the following strengthened necessary condition holds:

    1 <= e sum_{m=h}^infty lambda_(n,m) x^m/m!,
    lambda_(n,m)=(1/(m+1)) sum_{j=0}^m min(1,w t^(-j)).

The bound is strictly stronger at each positive x than the unweighted factorial-tail criterion, since w<1 and its j=0 term is strictly smaller. This statement applies only to this concrete weighted-gauge construction (or systems with the same hypotheses), not arbitrary approximate commutators.

## Proof
By the prior trace spectral-radius lemma, every degree-zero word with m copies each of X,D and one E has absolute trace at most e M^m; any cyclic rotation obeys the same spectral upper bound via the given similarity or joint-radius assumption (take powers of the normalized word). For A_j=X^j E X^(m-j) D^m, KMS cyclicity gives phi(A_j)=t^(-j)phi(E W_j), W_j=X^(m-j) D^m X^j. Here E W_j has degree zero and range in the outer first summand. Its first diagonal block T=r(W_j)_(n,1) has inner degree zero. Its other diagonal blocks vanish. The restriction of E W_j to the invariant first summand is T, so ||T^k||<=||(E W_j)^k|| for all k. By spectral radius formula and the tracial-state lemma on the inner fixed C*-algebra, |phi_H(T)|<=rho(T)<=rho(E W_j)<=e M^m. This holds even if the common similarity does not preserve the outer summands or gauge. Thus |phi(A_j)|<=min(1,w t^(-j)) e M^m.

Define F_k=phi(X^k D^k), A_k=(-1)^k(1-t)^k F_k/k!. The exact recurrence from the previous note is (t-1)F_k=kF_(k-1)+Delta_k, with Delta_k=sum_(j=0)^(k-1) phi(X^j E X^(k-1-j) D^(k-1)). The C030 block path gate gives Delta_k=0 for k<=h; A_h=1, and |A_k|<=x^k/k! implies A_k->0. The corner estimate bounds |A_(m+1)-A_m|<=e lambda_(n,m)x^m/m!. Telescope and take absolute values to conclude. For odd n=2h+1 the actual first-wrap coefficient K=w phi_H(r_h u^h) satisfies phi(A_j)=t^(-j)K at m=h (previous path/charge identity), hence |K|<=w e M^h. Also
    |1+(-1)^h (1-t)^h K sum_(j=0)^h t^(-j)/(h+1)!|
       <= e sum_(m=h+1)^infty lambda_(n,m)x^m/m!.
This bounds K but does not evaluate its nonlinear coefficient recursion.

## Exact rate and linear budget
Put L=-log t. Since (1-t)t^(n-1)<=w<=t^(n-1), the j=m term and the maximum term yield
    (1-t)/(m+1) min(1,t^(n-1-m)) <= lambda_(n,m) <= min(1,t^(n-1-m)).
If x/n->c>0, the log of the weighted tail divided by n converges to
    f_t(c)= (1+log(2c)-L)/2,  0<c<=t/2;
             c/t-L,          t/2<=c<=t;
             1+log c,        t<=c<=1;
             c,              c>=1.
Proof: for m/n->y>=1/2, Stirling gives exponent y(1+log(c/y))-L max(1-y,0); the multiplicative lower factor (1-t)/(m+1) has vanishing log/n. On [1/2,1] the strictly concave expression has derivative log(c/(ty)); on [1,infty) derivative log(c/y). Maximize on the two intervals, yielding the displayed four pieces. To justify the infinite sum upper rate, restrict m<=Bn for fixed B>max(2,2c), use uniform Stirling error O(log n) on this compact interval and at most Bn terms; for m>Bn the upper envelope is one and consecutive term ratio <=x/(Bn)<1 eventually, so the tail is bounded by a fixed multiple of its first term. Taking B sufficiently large places that term below the finite maximum. For the matching lower bound choose m nearest the maximizing y n with m>=h. If c=0, monotonicity and arbitrarily small positive c rule out any positive error exponent.

For log(1/e_n)/n->gamma>0 and M_n/n->mu finite, necessarily gamma<=f_t((1-t)mu). In particular for C030 target e_n=65 n 2^(-(n-1)), gamma=log 2 lies strictly between 1+log t and 1. Hence
    liminf M_n/n >= 2/(exp(1)(1-t))=(3+sqrt(5))/exp(1).
The liminf conclusion follows by applying the preceding argument to any finite convergent subsequence; if M_n/n has no bounded subsequence the claim is automatic. This strengthens the previous log(2)/(1-t) coefficient by the factor 2/(exp(1) log 2)>1. It is still linear, not a superlinear endpoint exclusion.

## Finite rational separation
For x/t>=n-1 and x<n+1, split the coarse upper envelope at n. The terms of t^(n-1) sum_(m=h)^(n-1) (x/t)^m/m! are nondecreasing, so
    sum_(m=h)^infty lambda_(n,m)x^m/m!
       <= n x^(n-1)/(n-1)! + [x^n/n!]/[1-x/(n+1)].
Use x=71n/100 and e=65n/2^(n-1). The included checker uses the exact rational upper enclosure t<618034/1000000 (verified by polynomial sign) to certify the ratio hypothesis. For n=1024 and 2048 the new upper bound times e is <1, but a single term at m=floor(71n/100) of the OLD tail times e is >=1. Thus the old necessary test does not exclude these budgets, whereas the new one rigorously does. This is a finite rational screening consequence of the universal corner proof, not a finite-dimensional witness of a near-identity commutator.

## Reproduction and limits
Run node check.js; the exact rational controls test weight envelopes, KMS cyclicity on finite matrix units, corner trace normalization, wrong-sign negatives, and the finite screening inequality. No finite-dimensional matrix is used as an approximate identity witness. The exact C030 weighted inverse, source invariant ball, nonlinear contraction 1040/4096<1 and universal norm/error transfer were re-read. PR681 merged 11 December 2026; catalogue 2* remains provisional, PR803 open (14 Dec) claims exact exponent one via fixed K, not the exact O(log) endpoint. Targeted Feng PR search empty, not exhaustive. No new amendment A-eligible universal bound. The original C100/C039 exact five-target source and C048 strict controls remain the primary independent native replay obligation. No source-specific admission, measured full-project host/allowance, new workflow dispatch, native receipt or Governor release. Next: evaluate or sharpen actual neutral scalar K via the nonlinear recursion, or exploit higher mixed return corner traces; do not infer a superlinear bound from this linear refinement.
