# Positive-correlation transfer from the first Hermite coefficient alone

2026-12-12 — Zach Sparks, falsIF.ai; GPT-6.2 author-side proof and exact rational diagnostics. The proposed general-graph 62569/100000 and fallback 62319/100000 endpoints are unchanged. This is an optional simplification of the Gaussian part of the existing conventional proof, not a new approximation result, independent human review, native receipt or kernel proof.

## Universal inequality

Let X,Y be jointly standard d-dimensional Gaussian vectors with cross covariance s I, 0<=s<=1. Let f:R^d -> R^k be measurable, E||f(X)||^2=1. Define b_i=E[X_i f(X)], p(x)=sum_i b_i x_i, r=f-p, q=sum_i ||b_i||^2. Finite orthogonality gives E[X_i r(X)]=0 and E||r(X)||^2=1-q, so 0<=q<=1. Gaussian conditional expectation E[Y_i|X]=s X_i (including s=0,1) gives E[r(X).p(Y)]=0, and by exchangeability E[p(X).r(Y)]=0. Direct covariance gives E[p(X).p(Y)]=s q. Cauchy-Schwarz on the residual, using identical marginals, gives E[r(X).r(Y)]<=1-q. Hence

  F_f(s)=E[f(X).f(Y)] <= s q+1-q = 1-q(1-s).

This argument needs neither infinite Hermite completeness nor a likelihood ratio, determinant, chi-square divergence or six-dimensional Gaussian integration. It is valid for every such L2 function, not just polynomials. The residual must not be dropped from an upper bound: for the scalar polynomial x+He_3(x), the exact correlation is s+6s^3 (norm squared 7), not at most s. The normalized example gives the same counterexample to the corresponding normalized wrong bound. A constant residual attains the Cauchy bound for unrestricted functions; no claim of sharpness for the oblate odd function.

## Bind to the published theorem

For the unit oblate direction u in the original manuscript section 4, q is precisely the first Hermite coefficient c_(u,1). The existing exact five-decimal certificate and three-base-integral recurrence certify q>=84377/100000=L, independently of this derivation. See the pinned [coefficient enclosure](https://github.com/zpsparks2026/optimizationproblems/blob/c3256c29395d49c2731bec2d161d0c84f39b229b/falsifai-research/c50a-quantum-max-cut/moment-recurrence/RESULT.json), row kind u, degree 1; the floor is 84377. Since 1-s>=0, F_u(s)<=1-L(1-s).

Retain the already published finite-projection lower-bound proof for s=-x (https://github.com/zpsparks2026/optimizationproblems/blob/aa55de27443cece02055c1c319b74a828cb6213d/falsifai-research/c50a-quantum-max-cut/finite-gaussian-transfer/PROOF.md), section 1. For 0<=s<=1/3, target gate z=0, crossed terms vanish, ZZ in [0,1], YY<=1-c2, c2=exp(-2lambda), lambda=31/500, and the negative Y-axis coefficient is at least -1. Thus the twice-energy numerator is >= c2-ZZ F_u(s) >= c2-[1-L(1-s)]. The last inequality uses 1-L(1-s)>=0 and ZZ in [0,1]; if F_u(s) is negative the inequality still holds.

Using exp(-2lambda)>=1-2lambda=219/250, the margin over alpha(1-3s), alpha=6257/10000, is bounded below by the affine function

  9407/100000 + (103333/100000)s.

Both endpoints are strictly positive: 9407/100000 at 0, 65777/150000 at 1/3. This covers the complete positive-correlation region, including the zero relaxed edge objective at 1/3. The stricter coefficient threshold for this particular sufficient affine certificate is L>7497/10000; at equality the left margin is zero. It is not a threshold on the actual approximation algorithm.

Consequently the previous density-ratio argument in section 2 of finite-gaussian-transfer/PROOF.md may be omitted entirely. All negative-correlation, physical operator, circuit, exact scalar and finite algorithm dependencies and the existing energy buffer are unchanged. The same positive-s inequality also suffices for the weaker fallback and five-decimal alternate ideal ratios because they are smaller and the relaxed objective is nonnegative.

## Reproduction and scope

Run node verify.cjs and compare RESULT.json. The exact rational diagnostic uses the Wick recurrence M(a,b)=(a-1)M(a-2,b)+b s M(a-1,b-1) for standard correlated scalar Gaussian moments (with the zero-index cases); it checks first-chaos residual orthogonality and the bound on combinations of He_1,He_3,He_5, constant-residual equality, endpoint arithmetic and two deliberately invalid sufficient-bound controls. These finite polynomial checks are not the universal proof; the covariance and Cauchy argument above is. The diagnostic ran in V8 on the author side, not native falsIF.ai or an independent reviewer. No new native admission, receipt, Governor disposition or human-contributor review. Existing S191/S192 plans remain unadmitted; current upstream CONTRIBUTING.md requires actual human contributor verification before catalogue submission. No upstream PR or new record claimed. Inherited oblate rounding and circuit credited to Eriksson AIRR v2 as in the original manuscript; no third-party implementation copied.
