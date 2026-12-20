# Conditional band-transfer reduction — real Grothendieck constant (10a)
2026-12-20. Zach Sparks / falsIF.ai research. **Conditional research note (Category C), not an established bound, catalogue submission, native validation receipt or Governor release.** Computational checks by GPT-6.2; human contributor review pending.

## Reduction
Use the earlier source-linked direct mixture gate R=(1-p)D+pL, p=774264019/10^15, cutoff 2403. The finite-head functional W is 1-Lipschitz in coefficient l1. Retain a proxy prefix through degree 1603 in the archived Du CPU intervals and put zero in the remaining 400 odd slots (1605,...,2403) for evaluation only. If true D-prefix distance to some such proxy is <= e and true band mass M=sum |D_k| on those 400 slots is bounded, the head error is <= e+M. The full tail after 2403 is separately debited using the certified fourth-derivative cap, not set to zero. For the mixture the corresponding head debit is (1-p)(e+M). The lower gate B already incorporates the stopping-kernel terms. With S=10^60, B and tau integers bounding the gate and derivative tail respectively, D0=10^15, q=D0-774264019, and pi_U=31415926535897932385/10^19, the strict target n/d is certified whenever
2*n*10^19*(B*D0-q*(tau+E*10^42)) > 31415926535897932385*d*S*D0,
where E is total head error in units 10^-18. This is an exact integer test, not a decimal fit.

Two routes for prefix validity: (i) valid archived low CPU intervals and inherited analytical error <=2e-15; (ii) the source author's reported fresh low-degree run, valid intervals with total widths <=1.30e-11 and coordinatewise overlap with archived CPU intervals. Select one point per overlap. The true prefix lies within 1.30e-11+2e-15 in l1 of a vector in the archived CPU box. This latter route does not require the archived low box itself to enclose true coefficients. It does require the reported fresh run's actual validity and error bound. Both routes require same physical polynomial, scaling and analytical transfer as the earlier gate. These are explicit premises, not conclusions of the archival comparison.

Exact maximum sufficient additional band mass (units 10^-18), using the zero proxy:
| cap | target | direct valid low prefix | overlap/width proxy |
|---|---|---:|---:|
| 847012311/1024 | 1.77966647401 | 65065838 | 52065838 |
| 847012311/1024 | 1.7796664744 | 258488601 | 245488601 |
| 823827 | 1.77966647401 | 1372922813 | 1359922813 |
| 823827 | 1.7796664744 | 1566345576 | 1553345576 |

The tests check both the largest sufficient integer and its successor, including analogous spliced-box cases. The original high-cutoff archive's 400-slot norm upper bound is 3279909e-18; that number is **not** a proved physical norm. It is much smaller than the required mass thresholds, suggesting an aggregate band proof could replace historical authentication of the full high-cutoff computation.

## Archival compatibility
All 802 odd low CPU intervals are contained in the high archive; all 802 reported GPU intervals overlap it. Zero aggregate disjoint gap. Six controls rejected. This is corroboration only, not independent witness validation. Reported GPU binary/provenance not established. No upstream coefficient data redistributed.

## Pure-P derivative lemma audit
Writing x=u^2/(1+t), Price differentiation gives F_p=(2/pi)(1-t^2)^(-p+1/2) exp(-x) P_p(t,x), P_1=1, and
P_(p+1)=(1-t^2)partial_t P_p-(1-t)x partial_x P_p+[(2p-1)t+(1-t)x]P_p.
Exact recurrence matches the four source polynomials. For t in [(p-1)/p,1], coefficientwise j! P_(p,j)(t)<=P_(p,0)(t) follows by nonnegative Bernstein coefficients after t=(p-1+s)/p. This gives exp(-x)P_p(t,x)<=P_p(t,0) for x>=0. The positive Hermite-square series justifies the monotone replacement rho=max(r,(p-1)/p). Six coefficient dominance checks and one mutation control. This independently verifies that algebraic sublemma only, not all numerical cap enclosures.

## Pinned source / replay
- Du low source: https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245 ; files upper-bound-exact/certificate/c10a_v2_eng1_p181.json (blob cc3c48376b87887d3dc40b27882af8cf54092ef0), c10a_v2_eng2_p181.json (451c5042befaf4e5eff96d778aa75af1d9beaa5b). Source README reports a fresh recomputation and overlap. Credit Du.
- High archive mirror: https://github.com/theslyprofessor/real-grothendieck-c10a/blob/83b3035a648c7351fb87e0da286871b6cf574eaa/nw_cert/head_2403.json (blob f62b12697ba2222d12ac68cd8a851c26a9ce0166), Wright source computation. Attribution: Wright, Du, Tiruviluamala, Gu, Peng and Ren for inherited source mathematics and record development.
- Earlier direct gate: https://github.com/zpsparks2026/optimizationproblems/blob/58391d3ada8daa827a0da825748307175f578bea/research-artifacts/falsifai-10a/oneshot-full-head-20261219/direct-mixture-ingress/direct.mjs (blob 0d6ee2ce732f3f19b0d8568b58499d5e554e842b).
- Run node cross.mjs LOW_CPU.json LOW_GPU.json HIGH.json; node band.mjs LOW_CPU.json HIGH.json direct.mjs; node pure_feature.mjs. Git blob identities enforced by wrappers. Arithmetic cores executed in V8; standalone filesystem/child-process wrappers were not OS-executed this sprint. Results supplied. The band gate intentionally uses proxy boxes; do not interpret its results as validating a physical witness.
- Previous conditional source rounding note: https://github.com/zpsparks2026/optimizationproblems/tree/c6b743b137d0e99bfd4993d87c373e389549513a/research-artifacts/falsifai-10a/oneshot-full-head-20261219/original-rounding/

## Status
Current detailed Tao 10a comparator 1.7796664745* (Tiruviluamala, Dec 18); both frozen targets still conditional. No catalogue PR. Publication-critical missing proposition: independently establish the true D-band norm <=52065838e-18 under the inherited cap and valid overlap-prefix route (or <=1359922813e-18 with valid hybrid cap), OR establish the original high computation's source/profile validity. Cap and prefix dependencies must be valid. No new independent external verification, kernel certification, native admission or receipt, Governor release. No exhaustive pair/panel replay or paid compute. 
