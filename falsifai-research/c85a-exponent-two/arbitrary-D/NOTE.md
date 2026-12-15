# Arbitrary-D stability and obstruction for the fixed-block companion

Zach Sparks (falsIF.ai), with GPT-6.2, 15 December 2026. Scoped analytical research note under amendment C; not a universal lower bound, a new catalogue record, independent verification or native/kernel certification. Inherits Tao's companion template (arXiv:1805.11131), Röhrig's cycle matching (PR803), and our [division-free transfer](https://github.com/zpsparks2026/optimizationproblems/blob/69c2da374bf027abfbada993bebd0c419556fedf/falsifai-research/c85a-exponent-two/two-sided-hankel/NOTE.md) and [exterior analytic obstruction](https://github.com/zpsparks2026/optimizationproblems/blob/27dc6fe3d5b035bd78243ff8b45b38caf385f7aa/falsifai-research/c85a-exponent-two/exterior-analytic/NOTE.md). The latter's finite-ancestor algebraicity and regular descendant argument is an inherited conventional proof, not independently certified. No third-party code or data redistributed.

## 1. Scope and new claim

Keep exactly the unpadded fixed-three-vertex normalized F_n of those notes, with original-variable coefficient norm sum_p 30^(-p)||F_(n,p)||<=3, and X_n=q_n Y_n, where Y_n p=(p-F_n p(0))/t on polynomials of degree <n, t=q_n z (here F_n in the Y formula is scaled into t). Assume q_n in a compact subinterval of (30,infinity). **D_n is now completely arbitrary** in B(E^n); no exact nonlast-column equations, prescribed correction shape, or correction degree assumption. Claim: if eta_n=||[D_n,X_n]-I|| tends to zero, then ||D_n||||X_n||/n tends to infinity. Consequently redistributing small residuals across ALL columns or adding an arbitrary bounded operator correction to D cannot give the O(log(1/eps)) endpoint for this fixed-X family with n proportional to log(1/eps). This is not a statement about other X.

## 2. Exact stability lemma for any operator polynomial

Let F=I+sum_(p=1)^n F_p t^p, Y p=(p-F p(0))/t, p in E^n with ascending powers t^k. For arbitrary block operator N write p_s=N t^s and H_s=p_s(0), 0<=s<n (operator-valued column notation, right multiplication by input coefficient). Put R_s=[N,Y]t^s for 1<=s<n. Since Y t^s=t^(s-1), direct substitution gives

    p_s=t p_(s-1)+F H_s-t R_s.                          (1)

Define h_ext=sum_(r=1)^(n-1) H_r t^(-r), C=H_0-P_>(F h_ext), B=H_0-P_>(h_ext F), where P_> takes strictly positive Laurent powers. Define the corrected operator Nhat by its columns

    phat_s=t^s C+F sum_(r=1)^s t^(s-r) H_r.             (2)

All terms of degree >=n cancel: there F P_+(h_ext t^s) equals the corresponding terms of F h_ext t^s and the latter cancel with the positive projection in C. Its constant coefficient is H_s, including s=0. Subtracting adjacent columns gives phat_s=t phat_(s-1)+F H_s; hence [Nhat,Y] vanishes in every nonlast (s>=1) column.

For s=0 let f=(I-F)/t=Y1. Formula (2), or linearity on polynomial columns, gives Nhat f=C f+F P_+(h_ext f)=C f+F(B-H_0)/t. Also Y C=(C-F H_0)/t. Thus

    [Nhat,Y]1=(F B-C F)/t.                              (3)

These identities include H_0,H_1 (not assumed zero) and singular leading F_n. In particular H_0 is a diagonal correction, and H_1 alone gives Nhat=Y diag(H_1)+diag(F_1 H_1).

Write Z=N-Nhat, with blocks Z_(k,s) in ascending degree. Its degree-zero row vanishes. By (1), z_s=t z_(s-1)-t R_s. Iteration from the bottom row for k<=s and from the top-degree boundary z_(s,n)=0 for k>s yields the exact formulas

    Z_(k,s)=-sum_(h=1)^k R_(k-h,s-h+1)       if k<=s,
    Z_(k,s)= sum_(h=1)^(n-k) R_(k+h-1,s+h)   if k>s.    (4)

All indices of R are valid nonlast columns. For the second identity, step diagonally toward degree n, using Z_(k+1,s+1)=Z_(k,s)-R_(k,s+1). Therefore if max_(s>=1)||R_s||<=d, each block of Z has norm <=n d, and ||Z||<=n^2 d by the block Schur bound. In addition, the s=0 column of [Z,Y] has every block bounded by n d (1+sum_(p>=1)||F_p||): Zf is an ordered sum with right factors F_p, and Y z_0=z_0/t because z_0(0)=0. This latter entry estimate is crucial: it avoids an extra n loss when passing to fixed coefficients. The lemma is algebraic and holds on arbitrary E, no finite-dimensional reduction.

## 3. Arbitrary-D transfer to the static equation

Use the baseline D0=U/q+nq Y diag(A)+n diag(v) of the division-free note, with A the common cube-root diagonal and v,w the fixed linear pencil coefficients; W1=w=v+q[A,F_1] (F_1 scaled). The baseline commutator minus I has only the last column. Write N=(D-D0)/n. Since ||X||>=q from a nonlast column, bounded P_n/n=||D||||X||/n along a subsequence implies ||D||/n bounded. Also ||Y||<=2 from the uniform coefficient envelope, so ||D0||/n bounded and ||N|| uniformly bounded. On nonlast columns ||R_s||<=eta/(nq). Thus by (4) every block of Z=N-Nhat has norm <=eta/q, and every block of [Z,Y]1 has norm <=3 eta/q (sum_{p>=1}||F_p||<=2). In particular the actual last-column error for Dhat=D0+n Nhat, divided by n, tends to zero ENTRYWISE: it is the original last-column error divided by n minus q[Z,Y]1. No bound on ||Dhat-D||/n is needed in this limit. For reference, the coarse full norm repair bound is ||Dhat-D||<=n^2 eta/q, and ||[Dhat,X]-I||<=(1+4n^2)eta. This provides an exact finite transfer to an all-nonlast-exact candidate at polynomial loss when eta is exponentially small.

The H_r are actual last-row blocks of N, hence uniformly bounded; extend by zero for r>=n. By separability, extract WOT limits H_r for every fixed r and q_n -> q in the given compact interval. Original-variable F_n coefficient convergence entrywise, finite support of individual rows/columns and uniform weighted coefficient bound are precisely the inherited hypotheses of the exterior-analytic note. They justify taking limits of ordered products against the H_r: for fixed coefficient, tails are geometric since inf q_n>30; at each fixed degree multiplication uses only finitely supported F rows/columns. On 1/q<|z|<1/30 put h(z)=sum_(r>=1)q^(-r) H_r z^(-r), C(z)=H_0-P_>(Fh), B(z)=H_0-P_>(hF). By (3) and the baseline residual identity from the division-free note, fixed coefficients of the actual repaired last-column error divided by n yield

    [A,F]+z(vF-Fw)+z^2 F+z(CF-FB)=0.                  (5)

The differential term vanishes coefficientwise as 1/n ->0. The degree-zero and degree-one terms are zero by F_0=I and the relation W1=w. The H_0 and H_1 contributions are included, not discarded. Let L=H_0+P_<=0(Fh), R'=H_0+P_<=0(hF). Then CF-FB=LF-FR' by cancellation of the identical FhF terms. L and R' are holomorphic on the exterior disk |z|>1/q and bounded at infinity by Laurent coefficient estimates.

## 4. Apply the inherited local growth contradiction

Equation (5) is precisely the exterior identity used in sections 3–4 of the pinned exterior-analytic proof, with L,R' bounded at infinity. That proof supplies a finite ancestor-closed region and continuation sector, with an entry F_ij/z^2 tending to a nonzero constant, and all entries of the finite supports needed in row i and column j and the v,w products O(z^2). The left side z^2 F_ij of the rearranged (5) has order four with nonzero leading coefficient; [A,F]_ij is O(z^2), z(vF-Fw)_ij and z(LF-FR')_ij are O(z^3). Contradiction after division by z^4. The constant H_0 and additional r=1 Laurent term do not affect the exterior boundedness or the local growth argument. This proves the new arbitrary-D statement, conditional on the inherited conventional proof and actual coefficient/transfer hypotheses, pending independent review.

## 5. Reproduce and boundaries

Run node check.js. Exact finite-field 2x2 noncommuting block controls verify (1)–(4) via direct matrix multiplication and independent diagonal sums; tests include singular and zero leading F_n, arbitrary N, nonzero H_0/H_1, and incorrect order, sign and omitted-boundary controls. They do not prove weak compactness, operator norm bounds or algebraic continuation. No independent/native validation, kernel certificate or Governor release is claimed.

C030's public exponent-two proof was reread this run: the weighted right inverse, point-source invariant ball, nonlinear Lipschitz 1040/4096<1, and actual norm product <=50000 n^2 remain internally consistent. Already catalogue-listed 2* (PR681 merged Dec 11); PR803 claims exponent one and has independent replay reported but remains open; its stronger exact linear-log endpoint explicitly open. No new amendment-A catalogue-eligible bound. Targeted Feng PR search empty, not exhaustive. Next: change X itself, rather than search arbitrary D for this fixed companion; an alternative source geometry must avoid the inherited exterior-growth obstruction. Native source-specific admission, included resource/authorized execution and C048/C039/C047 replay still pending. No new resource, schedule change or release authority.

## 6. Necessary movement of X (corollary)

For each fixed compact q interval and finite K, the new theorem implies that there exist delta(K)>0 and N(K) such that for n>=N(K), every D with ||D||||X_n||<=K n has ||[D,X_n]-I||>=delta(K). Otherwise a subsequence with eta->0 and bounded P/n contradicts the theorem. The constant is non-effective. For a redesigned X'_n with ||X'_n-X_n||=o(1/n), bounded ||D_n||||X'_n||/n implies ||D_n||=O(n), since ||X_n||>=inf q>30. Then ||[D_n,X_n]-I||<=||[D_n,X'_n]-I||+2||D_n||||X'_n-X_n|| ->0 if the redesigned error tends to zero. This is impossible by the arbitrary-D statement. In fact if ||[D_n,X'_n]-I||->0 and ||D_n||||X'_n||=O(n), then liminf n||X'_n-X_n||>0 (otherwise extract a subsequence), without any assumptions on the new X'_n. Thus an o(1/n) perturbation of the old companion cannot rescue linear cost. This is a necessary, not sufficient, displacement condition.

Exact local checker returned 390 cases, including 260 singular/zero leading blocks; 109200 nonlast entries, 12480 last-column and 12480 last-row entries, 121680 arbitrary-residual and 121680 high-degree entries verified. Wrong residual sign and omitting H_0 rejected in 390/390 cases; wrong multiplication order and omission of H_1 rejected in 380/390 cases, with 10 degenerate n=2 zero-leading cases where the altered higher coefficient is identically absent. These are deterministic finite controls, not independent review.
