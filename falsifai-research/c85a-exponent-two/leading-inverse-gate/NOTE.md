# Actual source-remainder gate in the leading-inverse parameter

Zach Sparks (falsIF.ai), derivation and exact supporting checks with GPT-6.2, 15 December 2026. Scoped analytical research note under publication-first amendment C, not a new catalogue bound, NSF record, universal commutator lower bound, independent verification, native execution or kernel certificate. Inherits Tao's companion template (arXiv:1805.11131), André Röhrig's matching construction (PR803), our fixed-block series (91ae66fa9ad1ad3551462ceaec6d293bd9e1041f), Laurent transfer (2313207842dd0a140f88afea265fff436df8e685) and operator-padding gate (269f237a8f883b4290fe2f466e2cebd44129e3a4). Standard polynomial projection and Banach-space techniques are not claimed novel; no third-party source is redistributed.

## 1. Weighted division on the actual source, not worst-case unweighted reduction

Use the previous operator-padding note's notation: n>=4, q=200, R=2, F0(0)=I, ||F0||_2<=3, ||Pq-A||_2,||Wq-A||_2<1/10, E0 vanishes through degree n with ||E0||_2<7. Throughout, ||p||_2=sum_j 2^j ||p_j|| is the weighted coefficient l1 norm, NOT a Hilbert-Schmidt or Euclidean norm. Take bounded T commuting A, F=F0+t^n T, B=[t^n]F invertible, b=||B^(-1)||, M=||T||, Flo=F-t^n B. In particular ||Flo||_2<=3. For any operator polynomial p divide on the correct side, p=FQ+rem(p), deg rem<n. Such division is finite and unique because B is invertible; coefficients do not commute.

Let Pi be projection onto degrees >=n. It is contractive for the weighted norm. Then exactly

    Q=B^(-1) t^(-n) Pi(p-Flo Q).

Indeed t^(-n) Pi(t^n B Q)=B Q. This identity yields, when a=3 b 2^(-n)<1,

    ||Q||_2 <= b 2^(-n) ||Pi p||_2/(1-a),
    ||rem(p)||_2 <= ||p_{<n}||_2 + a ||Pi p||_2/(1-a).

In particular if a<=1/2, ||rem(p)||_2<=||p||_2 (the lower and upper input parts have disjoint coefficient supports). The weaker bound <=2||p||_2 will suffice below. This is a weighted estimate on the actual polynomials. It does not assert small unweighted global reduction norm, nor require an unweighted inverse-tail bound. It holds for arbitrary finite degrees and noncommuting coefficients. The crucial factor 2^(-n) arises from moving the projected high-degree polynomial down by n, not from assuming uniform ordinary division conditioning.

## 2. Actual source-specific residual obstruction

Recall H=Pq T-T Wq, H1=[t]H, G=Flo B^(-1)(H-t H1)/t^2. The exact quotient identity from the preceding note is

    rem(t^(-2) E_T) = rem(t^(-2) E0) + t^(n-1) H1 - rem G.

The actual commutator error eta is n q^2 times the operator norm of the column of reversed coefficients of this remainder, and hence at least n q^2 times the norm of any one coefficient. Spectral separation in the actual three-vertex blocks gives ||H1|| >= (b^(-1)-3*2^(-n))/(4q). Also ||t^(-2)E0||_2<=7/4 and ||G||_2 <=3 M b/20 (since ||H||_2<=M/5 and H(0)=0). The vanishing assumptions ensure both inputs are ordinary polynomials. Using the weaker factor 2 from Section 1 and extracting degree n-1 gives

    ||[t^(n-1)]rem(t^(-2)E0)|| <= 7*2^(-n),
    ||[t^(n-1)]rem G|| <= (3/5) M b 2^(-n).

Therefore, for 6 b<=2^n,

    1 <= 4 b eta/(n q) + 5603 b 2^(-n) + 480 M b^2 2^(-n).       (1)

Derivation: multiply the reverse-triangle lower bound for eta/(nq^2) by 4qb; q=200, 3+28q=5603 and 12q/5=480. This is a necessary condition on actual source cancellation, now expressed in the leading inverse b, not the global remainder norm L_n.

If M is bounded and eta<=C exp(-c n) for fixed C,c>0, b must grow exponentially: the complementary case 6b>2^n already does so; in (1) use h=max(1,b) and 5603 b+480 M b^2<=(5603+480M)h^2. For eta>0,

    h >= min(2^n/6, nq/(8 eta), sqrt(2^n/(2(5603+480M)))),

with the middle term omitted for eta=0. This excludes subexponential leading inverse for every bounded operator padding, even though it does not rule out exponentially large leading inverses. Linear product cost forces bounded M by the actual block argument in the preceding operator-padding note.

## 3. Scalar padding must itself be exponentially small

Let T=lambda I. Since B=lambda I+[t^n]F0 and ||[t^n]F0||<=3*2^(-n), the reverse triangle on unit vectors implies |lambda|<=b^(-1)+3*2^(-n). (For invertible B, its minimum modulus is b^(-1).) If 6b<=2^n, b|lambda|<=3/2, and (1) improves to

    b^(-1) <= 4 eta/(nq)+6323*2^(-n).

If 6b>2^n then b^(-1)<6*2^(-n), so the same bound holds without invoking weighted division. Thus, unconditionally for every scalar padding with invertible B preserving the actual source,

    |lambda| <= 4 eta/(nq)+6326*2^(-n).                         (2)

In particular, fixed nonzero scalar padding fails even if arbitrary global quotient conditioning is allowed. Any exponentially small actual error forces exponentially small scalar padding and an exponentially large leading inverse. The estimate also extends to operator padding if b||B||<=kappa uniformly: when 6b<=2^n, bM<=kappa+1/2 and b^(-1)<=4eta/(nq)+(5843+480kappa)2^(-n). The complementary case is automatic as above. Hence ||T||<=4kappa eta/(nq)+(kappa(5843+480kappa)+3)2^(-n). This includes well-conditioned B at vanishing scale, not only uniformly invertible B.

No assertion that such tiny or ill-conditioned padding works. In particular (2) does not rule out all scalar padding; it gives a necessary amplitude bound in terms of the actual error.

## 4. Limit of the inverse-tail system for the remaining small-padding regime

The exact Laurent note has C_l=q^(-l) A_(l+1), h_j=N_(n,j), d<=n-1, h_j=0 for j>=d, and C_l=sum_(i=1)^(d-l) f_i h_(l+i-1), f_i=-[t^(n+1-i)]F. Extend zero coefficients to degree n-1 and zero h_j for j>=d. On setting k=n+1-i=l+r, this becomes

    C_l = -sum_(r=2)^(n-l) [t^(l+r)]F h_(n-r)     (1<=l<=n-2).

This is exact, including multiplication order. Suppose there is a sequence n->infinity with ||N||<=K, ||T||->0 (as forced by (2) for scalar padding if eta->0), and the actual fixed-block pencils and F0 have coefficientwise operator-norm limits A_j^infty, F_j^infty. The latter condition holds if the finite-order normalized root/source recursion is used consistently as tau=1/n->0: at each fixed order the only new source coefficient is solved by the same bounded inverse L of the linear residue map, while the other terms are finite sums and products of previously determined coefficients and tau with fixed nonzero spectral denominators. The normalized column recursions then give F_j by the same finite operations. This is a coefficientwise statement, not an assertion of convergence of the degree-n leading coefficient or inverse B. Alternatively the necessary condition below may be used explicitly conditional on this coefficient convergence.

For each r>=2, h_(n-r) is bounded by K. On the actual separable space E=ell^2(Z), a diagonal subsequence of bounded operators converges in the weak operator topology to H_r (use a countable dense set of pairs of vectors). The finite block row (H_2,...,H_s) has norm <=K for each s, by WOT lower semicontinuity and the same bound on the corresponding reversed row of N. Thus these H_r define a bounded row operator from the direct sum of copies of E to E, of norm <=K (first on finite-support vectors and then by completion). For fixed l, the contribution of T in the exact sum is bounded by K||T|| and vanishes. The remaining tails are uniformly bounded by 3K 2^(-(l+R+1)) for r>R, using the weighted F0 bound. For the finitely many remaining terms, norm convergence of the left F coefficient and WOT convergence of the right h coefficient permit passage to the limit. We obtain the necessary infinite Hankel system

    q^(-l) A_(l+1)^infty = -sum_(r>=2) F_(l+r)^infty H_r,   l>=1,
    ||(H_2,H_3,...)|| <= K.                                  (3)

All series converge in operator norm. This converts the remaining small-padding inverse-tail issue to a source-specific range condition; it is not a sufficient commutator construction. Even a solution to (3) would not establish finite-n tail bounds or the remaining residual. No solvability assertion is made. Next test actual static source coefficients against this Hankel range condition, rather than additional global remainder norm tuning.

## 5. Reproduction, record and native status

Run node check.js. Deterministic exact arithmetic in F_1009 verifies the ordered projected quotient identity, reconstruction and Hankel coefficient reindexing; noncommuting wrong-order and wrong-index controls reject. Integer checks cover the denominator and scalar constant. These support algebra and constants, not the analytic norm estimates or actual infinite-dimensional limit. Results are GPT-generated, not independent replay or native validator execution.

The C030 conventional nonlinear contraction, complete operator norm transfer and all-epsilon estimate were reread at 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9; no new flaw found. It is already catalogue-listed 2* (PR681 merged 2026-12-11); no duplicate PR. PR803 (created 2026-12-14) remains open and claims exponent 1, not the O(log(1/epsilon)) endpoint. Targeted same-scope Feng PR query empty, not exhaustive. Prior provisional O(s(log s)^2/log log s) unchanged. No A-eligible new universal improvement. C048 5614d99336ae478771bbfee5a78b0e56211f3c5a and strict C039/C047 ea14364fac6df09a3e673af014d4dfc895f140b9 remain priority for separately admitted actual execution. No new Governor release, spending or schedule change.
