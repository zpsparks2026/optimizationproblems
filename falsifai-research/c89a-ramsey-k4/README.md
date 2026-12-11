# A computational upper bound for the Ramsey multiplicity of K4
Zach Sparks — falsIF.ai — 10 December 2026

Proposed strict upper bound: C89 < 0.0301388350. Exact rational certificate:
544415968719034969018282985262847925446787823673 / 18063603610809804744643931800845172819844136960000.

This is a conventional computer-assisted proof, submitted for external scrutiny, not a claim of completed Lean certification or independent third-party validation. The search was performed with GPT-6.2 and the separate recount implementation with Claude; both are author-side checks.

## Proof
Let a_N be the minimum fraction of monochromatic K4 in two-colorings of K_N. Induced uniform m-subsets show a_N >= a_m for N >= m >= 4; hence the limit exists. For any finite step graphon W with red probabilities in [0,1], assign each of N vertices independent block labels and color each edge independently conditional on those labels. Each four-vertex set has expected monochromatic indicator equal to the graphon density F(W), including repeated block labels. Therefore a_N <= F(W) for all N and C89 <= F(W).

Use the equally weighted n=3840 block graphon of Iqbal with integer red matrix R and denominator D=2^20; B=D-R. The unrefined raw monochromatic numerator is S(R)+S(B), where S(M)=sum over ordered i,j,k,l of Mij Mik Mil Mjk Mjl Mkl. Its denominator is n^4 D^6.

For each mode r, the supplied book witness specifies a symmetric zero-diagonal integer amplitude matrix A^r. Refine each block by independently uniform signs sigma_r in {-1,+1}, one per mode, and define red probability between refined labels (i,sigma),(j,tau) as (Rij+sum_r A^r_ij sigma_r tau_r)/D. The joint capacity test sum_r |A^r_ij| <= min(Rij,D-Rij) makes every probability valid. Independent signs for each of the four sampled vertices imply that a perturbation term survives averaging only when each used mode's edges form an even-degree subgraph of K4. Its nonempty possibilities are a triangle or a four-cycle; no two such subgraphs can be edge-disjoint. Thus only one mode can occur in any surviving nonconstant term. Expanding the six factors for red and blue gives an additive exact numerator change per mode:
```
Delta(A) = 4 sum_ijkl Aij Ajk Aki (Ril Rjl Rkl - Bil Bjl Bkl)
         + 3 sum_ijkl Aij Ajk Akl Ali (Rik Rjl + Bik Bjl).
```
The factors 4 and 3 count the triangles and unoriented four-cycles of K4. The sums are over ordered block labels, so no distinct-block restriction is made.

The prior exact recount and generic closed-walk replay give:
* S(R) = 4347525749574714773367495662280747417382535450880
* S(B) = 4363129905016370302137679359058597051177306312960
* sum Delta = -155086525571212647257133777661411236585072
* 1920 modes, 49458 amplitude records; 47320 distinct nonzero perturbed pairs (47360 including zero-only pairs); joint capacity passes.

Substitution in (S(R)+S(B)+sum Delta)/(3840^4 D^6) yields the displayed rational, strictly below 0.0301388350 and below the exact prior Iqbal value 0.030138835535903140049254875066... . The recount exploits verified vertex automorphisms and integer-valued, bounded binary64 matrix products; digit splitting and integer contraction avoid rounding error. This gives a finite exact computational certificate of the bound.

## Reproduction
The two base inputs must be obtained from the original pinned source, not from an unpinned latest version:
https://github.com/abdulrahimiqbal/rsi-library/tree/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a
The upstream construction is MIT licensed; it is credited to Iqbal and its antecedents, and is linked rather than redistributed here.

```sh
python -m pip install numpy==2.1.3
root=https://raw.githubusercontent.com/abdulrahimiqbal/rsi-library/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a
curl -fL "$root/c89_stepgraphon_3840_D20.json.gz" -o c89_stepgraphon_3840_D20.json.gz
curl -fL "$root/automorphisms.json" -o automorphisms.json
python recount.py selftest
python delta.py selftest
python recount.py run c89_stepgraphon_3840_D20.json.gz automorphisms.json base-result.json
python delta.py run c89_stepgraphon_3840_D20.json.gz . delta-result.json
```
Check the three exact numerators above and the endpoint fraction, capacity result and strict upper-bound comparison. The prior separate recount and delta runs were GitHub Actions 48190747938 and 48191691453; the author-side controls included literal refined-graphon comparisons, altered cycle coefficients and capacity violations. Native falsIF.ai evidence is scoped to particular arithmetic and universal lemmas; complete native kernel linkage and Governor certification remain unfinished. No full fresh rerun is claimed for this publication assembly.
