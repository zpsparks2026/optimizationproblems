# Leading-coefficient repair and an exponential quotient-conditioning gate

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, 15 December 2026. Scoped research note under publication-first amendment C. No new universal commutator bound, catalogue record, independent verification, native execution or kernel certificate. Inherits Tao's companion construction (arXiv:1805.11131), André Röhrig's matching method (PR803), our [fixed-block series](https://github.com/zpsparks2026/optimizationproblems/tree/91ae66fa9ad1ad3551462ceaec6d293bd9e1041f/falsifai-research/c85a-exponent-two/fixed-block-series) and [Laurent transfer](https://github.com/zpsparks2026/optimizationproblems/tree/2313207842dd0a140f88afea265fff436df8e685/falsifai-research/c85a-exponent-two/laurent-pencil). Standard polynomial division is not asserted novel. No third-party source redistributed.

## 1. Leading-coefficient invertibility is repairable

Take the actual three-vertex matching system with n>=4, tau=1/n, r=1/100. Write F(z) for its polynomial intertwiner through degree n, F(0)=I, ||F||_r<=3. Write P(z), W(z) for its two degree <=n-1 pencils, with P(0)=W(0)=A, ||A||=1, ||P-A||_r,||W-A||_r<1/10. Here ||B||_r=sum_j r^j||B_j||. The defect (P+z^2 I)F-tau z^3 F'-FW vanishes through degree n.

Replace F_n by F_n+4 r^(-n) I. Its inverse exists by the Neumann series since ||F_n||<=3 r^(-n), and the modified coefficient norm is <=7. Matching through n is unchanged: the only new term of degree <=n is the commutator of A with a scalar identity, zero. Thus leading-coefficient invertibility alone is no longer an unproved premise. This does NOT imply a bounded inverse-tail or a small reduced defect.

## 2. Exact padding identity after scaling

Set q=200, t=qz, R=qr=2. Put F0(t)=F(t/q), Pq=P(t/q), Wq=W(t/q), K=Pq-Wq, and F_lambda=F0+lambda t^n I for a scalar lambda, assumed to have invertible leading coefficient. Define E0=(Pq+t^2 I/q^2)F0-(tau/q^2)t^3 F0'-F0 Wq and E_lambda analogously. Since tau n=1,

    E_lambda=E0+lambda t^n K.

The derivative term is essential. Let rem denote right-module remainder with divisor F_lambda on the left, as in the Laurent transfer note. Multiplication by t is invertible in that module since the constant coefficient is I. Let K1=[t]K, G=F0(K-tK1)/t^2 (an ordinary polynomial because K(0)=0). The exact residual identity is

    rem(t^(-2) E_lambda)
      = rem(t^(-2) E0) + lambda t^(n-1) K1 - rem G.

Indeed lambda t^n K is congruent to -F0 K; F0 K1/t is congruent to -lambda t^(n-1)K1. No commutation of operator coefficients is used. The normalized companion residual column is -n q^2 times the coefficients of the left side, in reverse order; all nonlast residual columns vanish.

For the actual three-vertex graph ||K1||>=1/q. Choose a color-zero center at index h=1 and its first leaf at index 2. The forward matrix entry in P is z, but the reverse-color partition places that center with a different parent (index 0), not in the selected leaf's block; W has zero at that entry. Hence the first coefficient of the difference has the claimed norm lower bound. This uses the graph itself, not an assumed nonzero coefficient.

## 3. Exponential global remainder-conditioning gate

Use the coefficient l1 norm at radius 1. Define L_n as the operator norm of rem on all operator polynomials of degree <=2n, with the coefficient l1 norm on input and output. It is finite for every fixed n with invertible leading coefficient, and >=1 because rem fixes degrees <n. We have ||F0||_R<=3, ||K||_R<1/5, ||G||_R<=3/20. Also ||E0||_R<7 by the derivative estimate tau j<=1 on F0 and the bounds on P,W. Since E0 vanishes through degree n, ||t^(-2) E0||_1 <= 7*2^(-(n+1)); the shift does not change this l1 norm. All polynomials to which rem is applied here have degree <=2n.

The direct coefficient of t^(n-1) in G has norm <=(3/10)2^(-n). Its tail of degrees >=n has l1 norm <=(3/20)2^(-n), so the corresponding coefficient after reduction differs by at most L_n times that tail bound. The residual identity therefore gives, with eta the actual norm of the full commutator error,

    eta/(n q^2) >= |lambda|/q - (3/10+(73/20)L_n)2^(-n).

On the other hand reduction of t^n I has constant coefficient -([t^n]F_lambda)^(-1). Consequently L_n>=1/(|lambda|+3*2^(-n)). Combining the two bounds and using L_n>=1 gives

    1 <= L_n eta/(n q) + 793 L_n^2 2^(-n),

where 793=3+q*(3/10+73/20) for q=200. In particular for eta>0,

    L_n >= min(n q/(2 eta), 2^(n/2)/sqrt(1586)).

For eta=0 the second term alone is necessary. Thus **any scalar leading-coefficient padding with exponentially small actual residual requires exponentially large worst-case remainder conditioning**. This excludes a proof by a uniform or polynomial bound on the full remainder map for this padding class. It does NOT exclude special cancellation of the actual source, a different transfer, or a universal logarithmic upper bound. For the radius-preserving padding of Section 1, lambda=4*2^(-n), and already L_n>=2^n/7.

## 4. A uniformly bounded inverse-tail construction with necessarily large residual

Choose lambda=8 in scaled coordinates. This is deliberately outside the original fixed-radius budget for F, but preserves the formal matching through n and gives a uniformly bounded scaled companion. Its leading coefficient has inverse norm <=1/(8-3*2^(-n)); the sum of the norms of all lower coefficients is <=3. Each leading-term elimination in polynomial division therefore never increases the coefficient l1 norm: replacing the offending coefficient by lower coefficients costs at most 3/(8-3*2^(-n)) times its norm. Thus L_n=1.

In the notation of the preceding Laurent note, f_i=-[t^(n+1-i)]F_lambda, Y=J+C_f, C_l=q^(-l) A_(l+1), where A_k=[z^k]P. Then ||Y||<=12, sum_{i>=2}||f_i||<=3, sum_l||C_l||<=q/10=20. Summing the exact backward triangular identities C_l=sum_i f_i h_(l+i-1) gives

    (8-3*2^(-n)-3) sum_j||h_j|| <= sum_l||C_l||,
    sum_j||h_j|| <= 5,   ||N|| <= (1+2*11)*5=115.

The second bound follows from the operator Schur estimate in the Laurent note. The exact normalized D=q^(-1)U+nq Y hat(A_0)+n hat(A_1)+nN has norm <=2526 n, since ||A_0||=1 and ||A_1||<=10; hence the product is <=30312 n. But by Section 3, for n>=8,

    eta >= n q^2 (8/q - (79/20)2^(-n)) >= 800 n.

Thus the uniformly conditioned repair solves the invertibility and inverse-tail bounds simultaneously, but fails badly on the final residual. A finite checker or formal matching alone would miss this. The two extremes of the padding strategy are now separated by the explicit global-conditioning gate. The next obligation is to exploit actual source cancellation in an ill-conditioned quotient, change the terminal column, or allow controlled nonlast residuals. Neither endpoint of this padding tradeoff proves a universal lower bound.

## 5. Verification and record boundary

Run node check.js. Deterministic exact 2x2 noncommutative matrix arithmetic over F_1009 tests the padding identity, quotient identity and wrong multiplication order / derivative omission controls. Integer checks support the scalar thresholds and tradeoff algebra. These tests are supplemental, not complex operator norm certification. The inequalities above are conventional analytical arguments under the stated hypotheses. No independent external or native verification obtained.

C030's public proof at 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9 was reread: the complete weighted norm, TL=I-E, source invariant ball, nonlinear Lipschitz 1040/4096, and arbitrary infinite-dimensional H norm/error transfer are internally consistent. The exponent-two catalogue entry 2* was already merged in PR681. As of Dec 15 PR803 claiming exponent one is open; targeted Feng PR search zero, not exhaustive. The preceding provisional O(s(log s)^2/log log s) quantitative candidate is unchanged. No new catalogue submission or NSF record. Actual independently admitted C048 then C039 strict native replay remain priority; no new native receipt or Governor release.
