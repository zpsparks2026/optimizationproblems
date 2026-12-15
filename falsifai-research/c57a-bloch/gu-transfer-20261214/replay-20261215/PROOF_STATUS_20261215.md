# Source-dependent computational proof of B < 0.471856745322

Zach Sparks (falsIF.ai), 15 December 2026; GPT-6.2-assisted derivation, alternate replay and source audit. **Author-side conventional computational proof, proposed starred bound; not independently verified or catalogue accepted.** This addendum supersedes the earlier conditional status assessment, not the original files or their dates. No new extremal construction is claimed.

## Exact scope and credited dependencies

B is the classical Bloch constant, with no restriction to a subclass of analytic functions. Retain Alex Gu's fixed-parameter equal-circumradius construction and all its analytic reductions from [pinned proof and original checker](https://github.com/FireflySentinel/optimization-constants-llm-experiment/tree/93d0b95156ebb653abf58e8f7fa80616efc75eb7/bloch-constant). Gu's original source is MIT licensed (notice in UPSTREAM_LICENSE.txt). Gu's [catalogue PR #841](https://github.com/teorth/optimizationproblems/pull/841) merged at 2026-12-15 06:02:21 UTC with bound B < 0.47185675*. Our contribution is the sharper energy estimate for the same construction, not its geometric discovery. Gu's original numerical upper expression was approximately 0.471856747718626.

The inherited developing-map premise is from Teng Zhang, [The Bloch constant is strictly smaller than the Ahlfors–Grunsky constant, arXiv:2610.16808v1](https://arxiv.org/abs/2610.16808), 12 October 2026. After initial access failures, the actual v1 PDF was recovered through https://borowiecki.dev/pdf/2610.16808 and pp. 5–7 reviewed. Lemma 2.5, Lemma 3.1 and Proposition 3.2 supply the locally finite hyperbolic triangulation, equilateral developing-map restrictions on the closed faces, local degree two at vertices, and the normalization c*=1/(sqrt(3) A_AG). This uses the developing map and classical normalization, not Zhang's improved-bound theorem or his numerical Lemma 8.3. The source proof is cited, not redistributed.

The earlier alternate replay and exact geometric reductions are in [GEOMETRY_ANALYTIC_AUDIT.md](GEOMETRY_ANALYTIC_AUDIT.md) and [INTERVAL_RESULTS.json](INTERVAL_RESULTS.json). The historical note records the then-unavailable source; the retrieval and source review above resolve that access issue. The additional constant checks (gu_final_source_checks.py and .log) confirm sign conditions, the omitted-chain tail cutoffs and logarithm/derivative/panel error budgets. All eight vertex classes, 42 distinct disks, 97 indices per class, both strips and overlap, and Fourier and energy enclosures were reproduced author-side using an alternate interval implementation. Approximate coordinate matches only corroborate the exact adjacency identities, not establish equality. In the output, q and W intervals respectively enclose the computed lower-bound and upper-bound expressions, not necessarily the true q and W values.

## Proof transfer

Retain Gu's t=3/400, d=(1+2 sqrt(1-9t^2/4))/3, a=(1-d)/(dt^2), b=(1-d^2-t^2)/(dt^2). In each deformed cell the symmetric energy matrix has determinant 1 and trace T=d+(1+t^2)/d. Its exact operator norm is N=(T+sqrt(T^2-4))/2; undeformed cells have norm 1, so this is a global bound.

Gu's original checker and analytic argument establish W<0.500746, q>0.00045706, X0>0.21767, 0.086738<E0<0.086739. Our alternate interval replay reproduced these conservative inequalities. Set es=0.000161, eg=10^(-6)*0.56375*sqrt(21). The two errors from Gu's analytic estimates can be retained without coarse rounding:

    ex = (2 sqrt(W)+eg)eg + es(sqrt(W)+eg)^2/2
    eb = (1/d+tb/2)(es(sqrt(W)+eg)+eg)+t(a-b/2)eg.

Thus X >= X0-ex and ||Bfield-B0|| <= eb. For Gu's zero-trace projection V, <B0,V>=||V||^2=E0, so <Bfield,V> >= E0-eb sqrt(E0). Instead of the original coarse choice of test-gradient coefficient, take -t lambda V with lambda=(1-eb/sqrt(E0))/N>0. Its quadratic energy contribution is at most -t^2(sqrt(E0)-eb)^2/N. Consequently

    log k <= -6tq/d + t^2(aW - b(X0-ex) - (sqrt(E0)-eb)^2/N).

Use rational outward bounds for each quantity, including positivity of b, X0-ex and sqrt(E0)-eb. The classical gamma expression A_AG is less than 0.471861653452681784874468793612 (the earlier directed-integer gamma computation is [pinned here](https://github.com/zpsparks2026/optimizationproblems/tree/49f462f30be2ed2f357c32ed30cb2d9baf9c2d20/falsifai-research/c57a-bloch), and the alternate interval check agrees). Gu's construction gives B <= B_f <= A_AG k. For the strictly negative rational upper bound L on log k, exp(L) <= 1+L+L^2/2 by Taylor's theorem. The [standard-library exact rational verifier](../verify.py) freshly reran without modification and gives the outward ceiling

    B <= 0.471856745320836129882808605224 < 0.471856745322.

The upper ceiling is strictly smaller than the reported Gu evaluated expression, not merely smaller than his catalogue rounding. No assertion of a sharp value of B or a global optimum in the deformation parameter is made.

## Reproduction and limitations

Use the commands in [README.md](README.md), followed by python gu_final_source_checks.py and python ../verify.py, with assertions enabled. Raw logs are included. Original pinned Gu checker uses python-flint/Arb; that dependency was unavailable in our environment. Our alternate code uses mpmath 1.3.0 interval arithmetic at 45 decimal digits with exact integer coefficient convolution and separately exact rational transfer. It does not execute or replace Gu's original Arb checker; its mathematical formulas and source remain publicly available. The original verifier's printed label "conditional scalar transfer" properly describes the standalone scalar script's scope; the proof here supplies the cited inherited premises through the complete published source argument and replay supplement. This is an author-side source-dependent computational proof presented for review with an asterisk, not independent certification. No native falsIF.ai verification receipt, Governor release, kernel certification or external referee confirmation obtained. Human contributor review is still needed before catalogue PR submission under the catalogue's AI-use rules.
