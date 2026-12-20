# Factorial-tail obstruction for weighted-gauge approximate commutators

Zach Sparks (falsIF.ai), GPT-6.2 derivation and same-agent exact scalar checks, 20 December 2026. Amendment C scoped analytical note, not a new universal bound, catalogue record, independent verification, kernel certificate, native receipt or Governor release. The factorial argument is related to the classical Popa/Wintner–Wielandt method reproduced in Tao (2019, Theorem 0.1); KMS trace methods are classical. No novelty claim.

## Theorem (weighted-gauge class, arbitrary bounded similarity)

Let A be a concrete unital C*-algebra with a continuous circle action alpha and a state phi satisfying phi(ab)=t^d phi(ba) whenever a is homogeneous of integer degree d, with 0<t<1. Let D and X be homogeneous of degrees +1 and -1 respectively, E=[D,X]-I, and a,b,e positive real numbers. Suppose either (i) some bounded invertible similarity S on the ambient Hilbert space satisfies ||SDS^-1||<=a, ||SXS^-1||<=b and ||SES^-1||<=e, or (ii) the joint spectral radius of {D/a,X/b,E/e} is at most one. Put x=(1-t)ab. For an integer h>=0 assume

    Delta_k = sum_{j=0}^{k-1} phi(X^j E X^(k-1-j) D^(k-1)) = 0  (1<=k<=h).

Then necessarily

    1 <= e T_h(x),    T_h(x) = sum_{j=h}^infty x^j/j!.

In particular ab >= log(1/e)/(1-t) when e<1. The same statement for e=0 under (i) is impossible. No assumption on S preserving the grading or C*-algebra is made.

### Proof

The degree-zero algebra A_0 is a unital C*-subalgebra. tau=phi|A_0 is a normalized trace. For any T in A_0, |tau(T)|<=rho(T): for R>rho(T), the norm-convergent series P=sum_{l>=0}(T*)^l T^l/R^(2l) satisfies P>=I and T*PT=R²(P-I). Hence P^(1/2) T P^(-1/2) has norm <=R; the trace is invariant under this similarity within A_0. Let R decrease to rho(T). Spectra of T in A_0 and the ambient B(H) agree by unital C*-spectral permanence. Under (i) any balanced word (same number of D and X) with p copies of each and q copies of E has spectral radius <=(ab)^p e^q by the norm of its conjugate. Under (ii) the same conclusion follows by taking all powers of the normalized word in the joint radius definition; no common quadratic norm assumption is required. Therefore the same upper bound holds for the absolute trace of each such word.

Write F_k=phi(X^k D^k), F_0=1. Expanding [D,X^k] by the derivation identity and moving the leading D using the KMS relation gives

    (t-1)F_k = k F_(k-1) + Delta_k.

The two words in the commutator expansion and all summands of Delta_k have degree zero. In particular |F_k| <= (ab)^k and |Delta_k| <= k e (ab)^(k-1). Define

    A_k = (-1)^k (1-t)^k F_k/k!.

Then A_0=1, A_k -> 0 by |A_k|<=x^k/k!, and

    A_k-A_(k-1)=(-1)^(k+1)(1-t)^(k-1)Delta_k/k!,
    |A_k-A_(k-1)| <= e x^(k-1)/(k-1)!.

Since A_h=1, telescope from k=h+1 to infinity and apply the triangle inequality. This proves the asserted tail gate. Taking T_h(x)<=exp(x) yields the logarithmic necessary bound. If e=0 in (i) the increments are zero, contradicting A_k->0.

## Actual C030 application

Use the exact [C030 proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), blob a519ff3530de769d84485ccd122347beb81db779, and the concrete weighted circle action and state constructed in the [preceding KMS moments note](https://github.com/zpsparks2026/optimizationproblems/tree/ce6616b4996640a0a59f2793724bffcec6320873/falsifai-research/c85a-exponent-two/kms-moments/). There t=(sqrt(5)-1)/2, u has weight 2, v weight 1, e_ij weight j-i. Inner prefix state is phi_H(W_a W_b*)=1_(a=b)t^(2 Z(a)+O(a)), outer weights w_i=t^(-i)/sum_j t^(-j). The coefficient degree identities give D=D0 of degree +1, X=X0 of degree -1 and E=e_1n r of degree 0. The KMS relation follows on prefix monomials by cancellation and extends by norm continuity. Ordinary D,X block steps increase the row index by at most one; E goes from n to 1. For k<=floor(n/2), each Delta_k word contains 2(k-1)<n-1 ordinary letters so cannot contribute to any diagonal block. Hence h=floor(n/2) is valid. This gives the exact necessary condition

    1 <= e T_floor(n/2)((1-t)ab)

for unrestricted similarity or the normalized joint radius gate of this concrete construction. In particular ab >= ((3+sqrt(5))/2) log(1/e). The latter constant is 1/(1-t), not a universal commutator constant; arbitrary D,X need not admit this grading/state. This uses full balanced operator words, not finite-dimensional compressions, and improves the earlier XD individual spectral-moment gate in a different norm-product scope.

For odd n=2h+1 and K=w_1 phi_H(r_h u^h), the first-wrap identity in the pinned moments note gives Delta_(h+1)=K sum_{j=0}^h t^(-j). Telescoping after that term also yields

    |1+(-1)^h (1-t)^h K (sum_{j=0}^h t^(-j))/(h+1)!|
       <= e T_(h+1)((1-t)ab).

This is an additional necessary constraint on the actual neutral scalar, not its evaluated value. In particular it remains valid when higher mixed terms do not vanish.

## Linear budget asymptotic phase

If log(1/e_n)/n -> gamma>0 and ab/n -> mu finite, the tail gate implies (write c=(1-t)mu)

    gamma <= f(c),
    f(c) = c if c>=1/2, otherwise (1+log(2c))/2 for 0<c<1/2.

For c>=1/2, use the exp(x) upper bound and the term j=max(floor(n/2),floor(x)) with Stirling's formula for the matching exponential lower rate (at the boundary use j=floor(n/2) if needed). For c<1/2, the initial term at h=floor(n/2) has exponential rate (1+log(2c))/2 by Stirling, and every subsequent term is at most the previous one times x/(h+1), bounded strictly below one eventually. Thus the upper and lower rates coincide. c=0 is excluded by monotonicity and arbitrarily small positive c bounds. Equivalently mu>=gamma/(1-t) for gamma>=1/2 and mu>=exp(2 gamma-1)/(2(1-t)) for 0<gamma<1/2. In particular gamma=log 2 requires mu>=log(2)/(1-t). This does not exclude all linear budgets; no superlinear or universal lower bound is proved.

## Exact finite screening

For any rational x>=0 and L>=h with x<L+2, set S=sum_{j=h}^L x^j/j!. Then

    S <= T_h(x) <= S + [x^(L+1)/(L+1)!]/[1-x/(L+2)].

This follows by the term ratio bound, and permits strict rational exclusion whenever e times the upper bound is <1. For the golden-ratio t use a rational upper enclosure of x, preserving monotonicity. The checker uses only Python 3 standard library. Its finite Gibbs ladder (with residual norm N, not a near-identity witness) tests the exact recurrence and sign, the abstract path gate tests the zero-prefix cutoff, and rational tail checks test the geometric remainder. These controls do not independently prove the operator theorem or evaluate K.

## Publication and native scope

Current catalogue still lists exponent 2* (Sparks, PR681 merged 11 Dec 2026), unstarred 4, and provisional 3*. Röhrig PR803 remains open, claiming exact exponent one using fixed-K upper exponents 1+2/K, not the stronger O(log) endpoint. Targeted Feng PR search empty, not exhaustive. C030 conventional weighted inverse, invariant ball, contraction 1040/4096 and norm transfer reaudited; no new universal improvement. This is amendment C scoped work. Full native verification still requires independent source-specific admission and measured qualified full-project host/allowance for C100/C039 five targets and C048 controls. No new native execution, independent certification, Governor release or expenditure. Next: use actual coefficient recursion to bound or evaluate K; test stronger mixed-word spectral gates without assuming the full normalized joint radius, or redesign inner geometry.
