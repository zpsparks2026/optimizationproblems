# Simultaneous seven-pair ladder and disjoint-edge moments for hypothetical 43-point kissing configurations in dimension five

Zach Sparks, falsIF.ai; derivation, numerical discovery and exact verification by GPT-6.2, 2026-12-15. Supplementary necessary conditions, not an unrestricted kissing-number bound or novelty claim.

## Theorem

Let C be N unit vectors in R^5 with x·y <= 1/2 for distinct vectors. Write E_a(C) for the unordered pairs with x·y < -a (strict). For the following N and a, exact certificates give |E_a(C)| at least the displayed numbers (zero means only the trivial bound):

| a | 43 | 41 | 39 | 37 | 35 | 33 | 31 |
|---|---:|---:|---:|---:|---:|---:|---:|
| .60 | 21 | 16 | 11 | 6 | 4 | 2 | 1 |
| .65 | 17 | 11 | 6 | 2 | 0 | 0 | 0 |
| .70 | 9 | 3 | 0 | 0 | 0 | 0 | 0 |
| .72 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |
| .73 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |

Additionally, for N=43,41,39,37,35,33,31 respectively, there exists a strict negative pair at threshold a=(730,711,688,659,629,616,603)/1000. Consequently any hypothetical 43-point code contains seven vertex-disjoint pairs whose inner products are strictly below the negatives of these respective thresholds, **simultaneously**. Indeed choose the first edge, remove its two endpoints and apply the next row. In fact any first pair with dot < -.730 extends to the remaining six thresholds. No exact antipodality, near-orthogonality or special anchors are assumed.

## Proof of the edge certificates

Use normalized Gegenbauer polynomials on S^4, P_0=1, P_1=t, (k+3)P_(k+1)=(2k+3)t P_k-k P_(k-1). The spherical addition formula gives sum_{x,y in C} P_k(x·y)>=0 (Delsarte, Goethals, Seidel, Spherical codes and designs, Geom. Dedicata 6 (1977), 363–388). For each row the verifier specifies rational coefficients of f=sum_k f_k P_k, f_k>=0, with f<=0 on [-a,1/2] and f<=1 on [-1,-a]. The diagonal contributes N f(1). The ordered off-diagonal contributions are at most 2|E_a|. Hence
  |E_a| >= ceil[N(N f_0-f(1))/2].
The overlap endpoint -a is a nonedge and the first inequality includes it. Both intervals are certified in exact rational Bernstein form: all coefficients nonpositive imply nonpositivity, and midpoint de Casteljau subdivision covers the original closed interval without gaps. The code checks every coefficient and interval sign and the exact bound. No sampled-grid inference is used. The positive constant negative control is rejected. The numerical discovery used degree<=18 sampled LP, followed by rational rounding and inward shift; the frozen polynomials have degree<=10. Python Fraction and separate JS BigInt replay agree on all 22 rational bounds and 359 total leaves. The 43-point rows reproduce prior thresholds (not new records).

## Exact four-point transfer

Define D_ab(C) to count ordered pairs (e,f) of unordered edges with e in E_a, f in E_b, and e∩f empty. In a 43-point code, each e leaves a 41-point subcode. Thus D_ab>=L_a(43)L_b(41), where L denotes the above lower-bound table. Swapping labels gives the maximum of that and L_b(43)L_a(41). The resulting matrix in threshold order .60,.65,.70,.72,.73 is

| a / b | .60 | .65 | .70 | .72 | .73 |
|---|---:|---:|---:|---:|---:|
| .60 | 336 | 272 | 144 | 64 | 16 |
| .65 | 272 | 187 | 99 | 44 | 11 |
| .70 | 144 | 99 | 27 | 12 | 3 |
| .72 | 64 | 44 | 12 | 0 | 0 |
| .73 | 16 | 11 | 3 | 0 | 0 |

For a=b the number of unordered two-edge matchings is D_aa/2, giving at least 168,94,14 for .60,.65,.70 respectively. The zero entries are not assertions of nonexistence; the previous maximum-matching proof supplies some stronger zero-cell consequences. D_ab is exactly one quarter of the sum over ordered distinct quadruples (x1,x2,x3,x4) of 1{x1·x2<-a}1{x3·x4<-b}. Each pair of unordered edges contributes four orientations. Equivalently, in an unordered four-subset measure, sum over its three perfect matchings and both assignments of thresholds to edges. This is an exact linear inequality in a threshold-refined four-point measure, including the same-threshold factor of two. It has not yet been wired into or solved by the campaign's global optimizer. For a continuous polynomial-only SDP, the indicator partition must be explicitly represented or replaced by a proved relaxation; it is not a polynomial kernel.

## Higher matching counts

Let M_r(C) count unordered r-edge matchings of E_.60. Every first edge leaves a code with N-2 points. Each r-matching is counted r times by selecting one of its edges first. Thus uniform integer lower bounds recursively satisfy B(N,0)=1 and B(N,r)=ceil(L_.60(N) B(N-2,r-1)/r). For N=43 and r=1..7 these are 21,168,616,924,740,249,57. Every chosen edge with threshold at least .65 leaves at least B(41,6)=19 six-edge .60 matchings. This does not assert 57 distinct geometric frames or any near-orthogonality.

## Reproduction and scope

Run node verify.js; output is results.json. Classical LP attribution above; this extends the earlier campaign's S30/Claude S06 and public obtuse-matching note (https://github.com/zpsparks2026/optimizationproblems/tree/99dc24f0a7b80bdbda7d0e0876474b60285d2f8c/research-notes/tao-029-obtuse-matching). It uses independent subcode sizes and simultaneous deletion rather than assuming separately guaranteed matchings are nested. Tao catalogue still lists 40–44 (https://teorth.github.io/optimizationproblems/constants/29a.html); Tomar's October 27, 2026 preprint reports unrestricted 43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/); no same-scope stronger Feng result located by limited search, not exhaustive. Nyam-Osor's six-antipodal-pair exclusion is different and does not imply the present thresholds without exact antipodes. No third-party data redistributed. No unrestricted record, catalogue submission, full Lean/kernel certification, external independent verification or Governor release. Native falsIF.ai admission/execution pending; exact public material available for the existing qualified operator route.
