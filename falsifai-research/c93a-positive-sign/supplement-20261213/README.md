# 93a: author-side exact verification supplement — 2026-12-13

Zach Sparks / falsIF.ai, with GPT-6.2 research assistance. This is a verification supplement to the [existing strict lower-bound proof](https://github.com/zpsparks2026/optimizationproblems/blob/df7ceb9892891fa5a6959f8f4dd89235889bde5a/falsifai-research/c93a-positive-sign/README.md), not a new numerical record.

The existing endpoint remains C93 > 0.30294082147108108081. We retain the source-dependent qualification and the catalogue asterisk. The underlying witness and compact interval argument are due to Feng, building on the work credited in the original proof (including Tomar and Abi-Farah). No upstream witness data are redistributed here.

## Source and reproduction

Obtain continued.json from kelvinfkr/tao-93a-certificate-20261207 at commit b297386770dc3bec3042062442ee39325517ec00. Git blob 20619f5bca2f11c91b847f197a8cb15171502e87; raw SHA-256 dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0 (51564 bytes). The raw digest was independently recomputed during this author-side audit. The three original JavaScript verification sources are provided here. Their arithmetic functions were executed using exact BigInt intervals in a tool-enabled author-side environment, in segments where necessary. The standalone Node command wrappers have not themselves been independently replayed. The scripts and exact result files allow such replay; no floating-point approximations are used for acceptance tests.

## What was established

Use the definitions of h, phi, W and rho in the original proof, with r=0.5504006 and R=r+10^-9.

* verify-tail.cjs: exact endpoint derivatives through order 7, Hermite L1 eighth-derivative estimate and uniform integration-by-parts bound on y>=1000. W_r(y)>0.0014 there; the underlying outward lower endpoint is approximately 0.0014773527393769624. The Gaussian loss is <10^-10. The script also verifies |h_r(r)|<4 and the Hilbert–Schmidt contraction bound <0.944 for both r and R. Four negative controls were rejected.
* verify-moments.cjs: independent composite closed Newton–Cotes verification on 961 nodes, with degree 48, 20 panels, and all 49 monomial identities checked exactly. A Cauchy derivative estimate in a strip of radius 1/21 bounds quadrature error; the outward total error is approximately 4.09343e-14. The sum of absolute residual polynomial coefficients at R through degree 120 is approximately 3.125094859e-9, with rigorous remaining high-series bound <10^-100. Including quadrature error gives <3.126e-9 before the shift. The reported after-shift bound is <2.713e-8. Two deliberately corrupted controls fail.
* verify-high-tail.cjs: 48 integrations by parts, combining the sine and cosine boundary coefficients into a phase-independent amplitude bound. Exact interval arithmetic, with 24 accepted dyadic cells covering the full reciprocal-frequency interval (not sampling), establishes W_r(y)>1/2000 for every y>=125. The derivative remainder is <5.127e-7 and Gaussian loss <3.444e-8. An unsupported larger margin was rejected.

## Transfer to R

Only the point-mass frequency changes. Write delta=10^-9. From the original derivative bound |h_r'|<4e9 and the newly verified endpoint |h_r(r)|<4, the change of phi on the old interval has magnitude <5 delta and on the two added shells |h_R|<9. Thus the L1 change is <24 delta. The new residual is <2.713e-8<5e-8; the contraction remains <0.944.

On R<=y<=125, the inherited compact certificate W_r>=10^-5 loses at most 1000 delta from the cosine and 24 delta from the Fourier change. On 125<=y<=1000 the new high-tail bound loses at most 8024 delta. Above 1000 the verified absolute Gaussian and Fourier envelope is independent of the changed cosine frequency (whose amplitude is unchanged), losing at most 24 delta. Consequently the original proof's m=1.5e-6 and e=5e-8 remain valid, with m>2 R e/(1-0.945). The original strict rational squared endpoint is unchanged.

## Remaining scope

The inherited compact claim W_r(y)>=10^-5 on [r,125] remains to be independently replayed. The original Feng compact proof is still cited for this interval. This supplement removes the need to inherit the old residual, contraction, and tail estimates and shortens the remaining inherited interval from [r,1000]. No independent third-party verification, full native falsIF.ai receipt, Governor release, Lean/kernel certification, or catalogue acceptance is asserted. The original bound remains a source-dependent starred submission. These are author-side calculations and proof components only.
