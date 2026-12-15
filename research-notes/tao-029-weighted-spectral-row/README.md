# Weighted spectral row inequalities with an exact four-point lift
Zach Sparks — falsIF.ai; GPT-6.2 derivation and exact checks. December 14, 2026. Supplementary mathematical cut for hypothetical 43-point five-dimensional kissing configurations; not an unrestricted upper bound, novelty claim, external validation or native/kernel certification.

## Universal matrix lemma

Let K be a real symmetric positive-semidefinite N by N matrix with constant diagonal d>0 and K_ij <= -a for i!=j, a>0. Let R be symmetric with 0 <= R <= K in Loewner order. Write J=11^T, L=2(d+a), h=L-Na. From 1^T K 1>=0 we get d>=(N-1)a for N>=2, hence h>0 (also for N=1). For every real vector v, set s=v^T Rv, y=Rv, t=1^T y. Then

    ||y||^2 <= 2d s,
    h (L s - ||y||^2) >= a t^2.                         (1)

Proof without spectral or matrix square-root machinery. W=dI-K is symmetric and entrywise nonnegative, with x^T W x<=d||x||^2 from K>=0. By entrywise nonnegativity, -x^T W x<=|x|^T W |x|<=d||x||^2. Thus K<=2dI and R<=2dI. For u=Rv, expand (2d v-u)^T R(2d v-u)>=0 and upper-bound u^T R u by 2d||u||^2. Division by 2d proves the first inequality.

Now B=W-a(J-I) is symmetric and entrywise nonnegative; K+aJ=(d+a)I-B is PSD. Repeat the absolute-value argument with B to obtain K+aJ<=L I. Hence R<=Dmat:=L I-aJ. Set u=h y+a t 1, so Dmat u=L h y by direct expansion. From R>=0 and R<=Dmat,

    0 <= (Lh v-u)^T R(Lh v-u)
       <= (Lh)^2 s - 2Lh u^T y + u^T Dmat u
        = Lh [Lh s - h ||y||^2 - a t^2].

Divide by Lh>0. This proves both inequalities for every real v. No discretization, determinant or invertibility of R is required. The argument is classical quadratic-form algebra, not a claim of novel general matrix theory.

## Exact application to spherical kissing codes

For distinct unit vectors x_i in R^5 with x_i dot x_j<=1/2, write normalized Gegenbauer kernels P_k as in the inherited public spectral margin note. Let F=P_2+sum c_k P_k, with k in {1,3,4,5,9}, and R_ij=(F-P_2)(x_i dot x_j). The exact inherited identity is F(t)=c0-H(t)/1280000000 where H>=135 on [-1,1/2], c0=-209161/2000000. All c_k are positive, so by the classical harmonic addition theorem, K_ij=F(x_i dot x_j) and R are PSD and K-R is PSD. The ordinary Gegenbauer positivity can also be proved by a Fischer inner-product sum of squares (classical harmonic projection); no native certification is claimed. The off-diagonal hypothesis follows directly from the inherited interval certificate. Exact constants are

    d = 11857749/2500000
    a = 5354527/51200000
    L = 6205030663/640000000
    h (N=43) = 6653944801/1280000000.

For v=1, put S=sum_ij R_ij, T=sum_i(sum_j R_ij)^2. Then (1) gives the two exact cuts

    T <= 2d S,
    h(L S - T) - a S^2 >= 0.

Here R_ii=d-1. For distinct indices R_ij=c0-H(t)/1280000000-(5t^2-1)/4. Thus S is a pair sum, T a triple sum and S^2 a quartet sum, including repeated indices. Also S=43*(d+42*c0)-sum_{i!=j}H(t_ij)/1280000000-5Q/4, where Q=tr((sum_i x_i x_i^T)^2)-43^2/5. This connects the new row constraint to the existing frame-variance cut. The formula itself is valid for every N with the corresponding h and N substituted; no 43-point physical example is assumed.

For S>2h=6653944801/640000000, the rank-one corrected envelope L S-a S^2/h is strictly smaller than the uniform envelope 2d S. At S=15 the two bounds on T are approximately 140.9038861409 and 142.292988, respectively. The abstract row vector with first coordinate 119/10 and 42 other coordinates 31/420 sums exactly to 15, has T=25020366/176400 and lies strictly between these bounds, so the corrected scalar envelope is not identical to the uniform one. This is an abstract control only, not a physical code, not an actual feasible full-cone moment profile, and not evidence of numerical separation. Existing complete relaxation blocks might imply the new cut; that question is open.

## Exact quartet lift

Let T4 be a uniformly random 4-subset of the N labels, N>=4. Each ordered monomial in h L S-h T-a S^2 uses m distinct labels, 1<=m<=4. Multiply its contribution on T4 by binom(N,m)/binom(4,m). Its expectation is precisely that monomial's global coefficient, by inclusion probability. Summing gives an exact four-point expectation equal to the left-hand side. Repeated labels are handled separately by m, not by word length. For the linear pair and triple cut the same procedure works. The checker independently enumerates all ordered words and all quartets on six D5 prefixes (N=4..9), verifying exact equality after multiplying by 12 binom(N,4). This does not assert the per-quartet polynomial is nonnegative; the global expectation is.

## Evidence and reproduction

Run `node verify.js` and compare to OBSERVED.json. The checker was executed in the GPT JavaScript environment and independently replayed from committed file bytes; standalone Node CLI was not executed. Exact rational half-integer root dots are evaluated by scaling by 512*1280000000. Tests: 2,560 scalar checks on all 40 D5 prefix sizes and 32 deterministic vectors; 1,344 scalar checks on 42 abstract PSD Z-matrix sizes with 16 vectors each; 252 explicit quartets across six prefixes; exact strict-envelope and false-lower-ceiling controls. Initial execution failed because the evaluation scale was not divisible by 512 on every half-integer argument; the committed code corrects it. These tests are regressions and not substitutes for the universal proof. The abstract PSD matrices are built by a weighted graph Laplacian plus nonnegative diagonal slack; no 43-point kissing witness is asserted.

Prior source: [S07 exact spectral margin, Claude original polynomial and GPT-6.2 extraction](https://github.com/zpsparks2026/optimizationproblems/blob/c0ba586b85aef4f17debb42e72bcd3fe01b65a59/research-notes/tao-029-spectral-margin-recovery/README.md), including all Gegenbauer coefficients, proof and original checker. Classical prior art: Delsarte, Goethals and Seidel, Spherical codes and designs (1977); elementary PSD quadratic form and nonnegative-matrix arguments. Tomar October 27, 2026 preprint DOI 10.5281/zenodo.23638108 reports unrestricted upper bound 43; Tao's catalogue still lists 40–44. No strictly better unrestricted bound, external independent review, complete formalization, native falsIF.ai admission/execution or Governor release. No third-party datasets copied. The new cut is proposed for integration and actual solver testing, not proven to improve any of the five full-cone branches.
