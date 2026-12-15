# Division-free two-sided Hankel companion transfer

Zach Sparks (falsIF.ai); analytical derivation and exact checks with GPT-6.2, 15 December 2026. Scoped research under publication-first amendment C, not a new universal commutator bound, catalogue record, independent verification, native execution or kernel certificate. Inherits Tao's companion template (arXiv:1805.11131), André Röhrig's cycle matching (PR803), and our pinned fixed-block, Laurent-pencil and leading-inverse notes (91ae66fa9ad1ad3551462ceaec6d293bd9e1041f, 2313207842dd0a140f88afea265fff436df8e685, b1f2e238b5c6f393a1a492288ebea3202f471149). Standard Toeplitz and Hankel algebra not claimed novel. No third-party source redistributed.

## 1. Exact finite transfer without leading inverse

Let E be a complex Hilbert space, F(t)=I+sum_(p=1)^n F_p t^p an arbitrary operator polynomial, including singular or zero F_n. All coefficients are bounded. Let H_r (r>=0) be bounded operators with H_0=H_1=0; for the finite identities only finitely many H_r are needed. Set H_r=0 for r<0. Define

    T_d = sum_(p=0)^n F_p H_(d+p)    (d>=0),
    C_l = -sum_(p=l+2)^n F_p H_(p-l),
    B_l = -sum_(p=l+2)^n H_(p-l) F_p    (l>=1),
    C(t)=sum_(l>=1) C_l t^l, B(t)=sum_(l>=1) B_l t^l.
    N_(i,j)=1_(i>=j) T_(i-j) - sum_(p=n-i+1)^n F_p H_(i-j+p), 1<=i,j<=n.

Let Y=J+C_f, f_i=-F_(n+1-i), with J the lower unit shift and C_f the last-column operator. Then N_(n,j)=H_(n-j), N e_n is the coefficient column of C in reversed degree order, and N e_(j+1)=Y N e_j for j<n. The following exact polynomial computation proves all these identities and the last-column result at once, without any inverse of F_n.

Encode a column (v_i) by p(t)=sum_i v_i t^(n-i). Let Hext(t)=sum_(r>=2) H_r t^(-r); projection onto nonnegative and strictly positive degrees is denoted by P_+ and P_> respectively. For polynomial p of degree<n,

    N p = F P_+(Hext p)+ C p.                         (1)

Indeed the degree n-i coefficient for input t^(n-j) is sum_(k=0)^(n-i) F_k H_(i-j+k) if i>=j, and -sum_(k=n-i+1)^n F_k H_(i-j+k) if i<j, after cancelling C's coefficients. Formula (1) has no coefficients of degree>=n: in such degrees the full F Hext p product coincides with F P_+(Hext p) and cancels with C p. Multiplication by Y is exactly (p-F p(0))/t, which is a polynomial of degree<n. For j<n, writing s=n-j>=1, P_+(Hext t^s)=t P_+(Hext t^(s-1))+H_s. Thus N t^s = t N t^(s-1)+F H_s, with constant coefficient H_s by the last-row identity. This gives N e_(j+1)=Y N e_j.

For the last column put f=(I-F)/t. Then P_+(Hext f)=-P_>(Hext F)/t=B/t. Also N1=C and C(0)=0. Therefore

    ([N,Y] e_n)(t)=(F B-C F)/t.                     (2)

It is a polynomial of degree<n despite the apparently larger individual products. Reversing either multiplication order is not valid. This calculation includes F_n=0 and needs no Laurent inverse powers of Y.

## 2. Norm and exact commutator residual

Suppose H(z)=sum_(r>=2) H_r z^r is bounded analytic on the unit disk with norm K. For a bounded analytic operator-valued function the lower triangular Toeplitz compression with coefficients H_r has norm <=K, by the elementary vector Hardy-space multiplier estimate (integrate the squared norms on circles and let radius increase to one). The bilateral compression of z^(-p)H on the unit circle likewise has norm <=K; equivalently take radial dilations and pass to the finite coefficient limit. The p-th shifted sequence H_(d+p), d>=0, defines an analytic function of norm <=(p+1)K: subtract the first p coefficients, divide by z^p, apply the maximum-modulus principle on radius r<1 and let r increase to one. Each correction term in the formula for N is the compression of z^(-p)H followed by projection onto the last p rows and left multiplication by the block diagonal F_p. Consequently

    ||N|| <= K (sum_(p=0)^n (p+1)||F_p|| + sum_(p=1)^n ||F_p||).

If the weighted coefficient l1 norm ||F||_2=sum_p 2^p||F_p||<=3, then ||N||<=5K, since p+1<=2^p and ||F_0||=1. Also ||Y||<=1+sum_(p>=1)||F_p||<=2. These are actual operator-norm bounds, not row sampling or a finite scalar norm surrogate.

Take q>0, A0,A1 bounded on E and W1=A1+q[A0,F1]. With U the weighted upper shift U_(i,i+1)=iI, and hats denoting block-diagonal operators, set

    X=qY,
    D=U/q+nq Y hat(A0)+n hat(A1)+nN,
    P_eff(t)=A0+(t/q)(A1+C(t)),
    W_eff(t)=A0+(t/q)(W1+B(t)),
    E_eff(t)=(P_eff(t)+t^2 I/q^2)F(t)-t^3 F'(t)/(nq^2)-F(t)W_eff(t).

The exact commutator is I except in the last column, whose error polynomial is

    r(t)=-n q^2 t^(-2) E_eff(t).                     (3)

To check signs and order: [U,Y]-I contributes -nF+tF' in the last column; [Y hat(A0),Y] contributes -[A0,F]/t^2+F[A0,F1]/t; [hat(A1),Y] contributes -[A1,F]/t; [N,Y] is (2). All nonlast contributions vanish. E_eff vanishes in degrees zero and one by the W1 relation; (3) has degree<n. In particular this is a division-free exact all-column transfer, including singular and zero leading coefficients. The norm product is at most

    2qn (1/q+2q||A0||+||A1||+5K).

## 3. Conditional quantitative endpoint criterion

Apply the construction to the actual unpadded fixed-block pencils in the normalization of the previous notes, q=200, F(t)=F_original(t/q), P(t)=P^v(t/q), W(t)=P^w(t/q), with A0 their common constant, A1=q[t]P and W1=q[t]W. Assume the established formal matching and coefficient bounds from those notes, namely

    ||F||_2<=3,
    E0=(P+t^2 I/q^2)F-t^3 F'/(nq^2)-FW,
    [t^k]E0=0 for k<=n, ||E0||_2<7.

The coefficient l1 norm at radius 1 is denoted ||.||_1. Define target higher pencils C_P=q(P-A0)/t-A1, B_W=q(W-A0)/t-W1. They have no constant coefficient. For any H as above let

    Delta=||C-C_P||_1+||B-B_W||_1.

By (3) and the coefficient norm bound on a column,

    ||[D,X]-I|| <= 7 n q^2 2^(-(n+1)) + 3 n q Delta.        (4)

Proof: ||E0||_1<=7*2^(-(n+1)), and E_eff-E0=(t/q)((C-C_P)F-F(B-B_W)); use ||F||_1<=3. The norm product bound is O(n) if K, A0,A1,q remain bounded. Thus a sequence of actual finite-n two-sided Hankel solutions with K bounded uniformly and Delta<=C0 rho^(-n) for fixed rho>1 would prove the exact O(log(1/epsilon)) endpoint, after taking n proportional to log(1/epsilon) and identifying E^n with E (and transporting the separable witness by amplification to every infinite-dimensional H). This is a sufficient criterion, **not a solution**: such H^{(n)} have not been constructed. One-sided matching alone cannot be substituted for Delta, even when the leading coefficient is invertible.

## 4. Stronger necessary static limit of the old small-padding regime

Retain the hypotheses of the preceding leading-inverse-gate note: scalar padding tends to zero, unpadded coefficients have uniform radius-2 coefficient bounds and norm limits at fixed degree, ||N_n||<=K and eta_n->0. Extract a diagonal WOT subsequence H_r=lim h_(n-r), H_0=H_1=0 (on the separable fixed-block Hilbert space). For fixed i,j the reconstructed entries of N_n converge WOT to 1_(i>=j) T_(i-j), where T_d=sum_(p>=0) F_p^infty H_(d+p). Indeed the omitted high-degree tails vanish uniformly by the radius-2 bound and vanishing padding; finite terms pass to the limit by coefficient norm convergence. Every finite Toeplitz compression has norm <=K, hence the infinite analytic Toeplitz multiplier has norm <=K. For completeness, the formal coefficient sequence T_d defines an analytic function T(z) on |z|<1; evaluate the adjoint multiplier on the vector-valued reproducing kernel (1, conjugate z, conjugate z squared, ...) to obtain ||T(z)||<=K. This is stronger than merely a bounded operator row.

Here F^infty is invertible in the coefficient algebra, with G=(F^infty)^(-1) of weighted coefficient norm <=3: use the static G^v,G^w normalized intertwiners, whose norms are <=3/2 and inverse norms <=2. With bounded H_r, absolutely convergent ordered convolutions give

    H_d=sum_(p>=0) G_p T_(d+p).

Thus H(z) is bounded analytic with norm <=sum_p(p+1)||G_p|| K<=3K, by the shifted analytic function estimate from section 2. This conclusion uses the whole norm of N_n, not just its last row.

The old inverse-tail identities give C_P^infty=-P_>(F^infty Hext). The reverse-ordered counterpart is also necessary. Formula (3) holds for each finite reconstructed N_n, and the actual residual going to zero forces the fixed-degree coefficients of E_eff to go to zero WOT. The right Hankel coefficients converge WOT by the same uniform tails. Compare with the static matching equation (derivative coefficient 1/n tends to zero). The common left pencil and F_0^infty=I imply by triangular coefficient induction that B_W^infty=-P_>(Hext F^infty). In particular the prior necessary left Hankel range must be replaced by a **two-sided, bounded-analytic** range condition. Even a static solution would not by itself give the finite-n uniform approximation rate in (4).

For the actual static three-vertex graph, a useful simplification for the next range test is exact: if a is the center label and the other two labels are the remaining cube roots of unity, the characteristic polynomial of its block is
    lambda^3-1-(3a/2)s(lambda+a),
where s is its center source. This follows from the determinant of the star block and the identities a+b+c=0, bc=a^2. The normalized center eigenvalue lambda_c therefore determines s=2(lambda_c^3-1)/(3a(lambda_c+a)); the denominator is invertible as a formal series near lambda_c=a. The matching recursion sets lambda_c(y)=lambda_leaf(y,parent)-sigma_y z^2, sigma_y=+1 on color zero, -1 on color one. This expresses the static source via one scalar recurrence per vertex; no numerical source data are assumed. For a finite vertex set its ancestor closure is finite because h maps to floor(h/2), and the h=0 ancestors cycle through the six color/label pairs. Coefficientwise recursion uses the same invertible L as the fixed-block note. This gives an exact route to actual source and intertwiner coefficients for testing the two-sided Hankel range, not evidence that the range equation is solvable.

## 5. Reproduction and status

Run node check.js (standalone deterministic exact arithmetic mod 1009). The checker directly builds noncommuting 2x2 block matrices; 270 cases, including 180 singular leading blocks, 90 of those zero. It compares 67,680 scalar entries of nonlast recurrences, 8,640 last-row entries, 8,640 left-Hankel entries, 8,640 last-column commutator entries, 76,320 full commutator entries and 9,720 high-degree/low-degree vanishing entries. Wrong multiplication order, incorrect use of the left Hankel expression for the right expression, and omission of the derivative are each rejected in all 270 cases. These finite-field controls support the algebra, not analytic norm claims, static range solvability or universal witness closure. The analytic estimates are justified separately above.

Historical exponent-two proof C030 (8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9) reread, no flaw identified in contraction or norm transfer; already catalogue-listed 2* (PR681 merged 2026-12-11). PR803 exponent-one claim remains open as of 2026-12-15; catalogue unstarred upper 4, lower 1. Targeted Feng same-scope PR search returned zero, not exhaustive. No new A-eligible universal improvement. Prior provisional O(s(log s)^2/log log s) unchanged. No full native receipt, external verification, kernel certification or Governor release is claimed. The next specific obligation is actual n-dependent two-sided range construction or dual obstruction with bounded analytic norm, not leading-inverse conditioning.
