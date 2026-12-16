# Bidisc Bohr radius: normalized finite-Schur replay, December 16, 2026

Zach Sparks (falsIF.ai), with GPT-6.2 mathematical and computational assistance.

This corroborates the existing exact finite upper bound, not a new numerical record:

`K_2 < 0.302825279490987594821834194063173855725667276928270628`.

Original proof: [pinned December 10 package](https://github.com/zpsparks2026/optimizationproblems/tree/2c194c8b616f61670044a092a2da4518286746fb/falsifai-research/c59a-bidisc-upper). Original README Git blob 985d62377beb964ee9f941200647dcd7d222314e; original replay.cjs blob ccb3cfde2db9ac1e9f0cd098e21954fab9d94fcc. The exact rational t in the new code was checked against all three original integers a,b,d: a/d=(1-t²)/(1+t²), b/d=2t/(1+t²), t=b/(a+d). All passed. The same established two-state Schur family, parameter inherited from Feng, degree 128 and E=10^70 are retained.

## A normalized witness removes the tiny Cayley scale

Let c=(1-t²)/(1+t²), s=2t/(1+t²), N=1+i s(z+w)-zw, D=1-c(z+w)+zw, H=N/D and f=(E-H)/(E+H). The original unitary-resolvent proof gives Re H>0 on the open bidisc, hence f is Schur. Define G=(E+1)H/(E+H)=N/((ED+N)/(E+1)). Then f=1-2G/(E+1), G(0,0)=1, and for E>1 the finite Schur majorant violation at radius r is **equivalent** to

sum_{1<=j+k<=128} |[z^j w^k] G(rz,rw)| > 1.

This exact cancellation is not an approximation as E tends to infinity. It avoids resolving a difference of order 10^-124 in the original f majorant.

Write L=r(Ec-is)/(E+1), J=-r²(E-1)/(E+1). The normalized coefficient recurrence is g[j,k]=p[j,k]+L(g[j-1,k]+g[j,k-1])+J g[j-1,k-1], with p the coefficients of N(rz,rw), missing indices zero. The code forms a common exact rational denominator for all coefficients, so there is one final floor per real and imaginary component, rather than repeated interval multiplication. For scale S=10^digits, the component floor error is <1/S. In the complex L1 norm, multiplication by L has operator norm <= |Re L|+|Im L|. The exact inequality beta=2(|Re L|+|Im L|)+|J| <3/4 holds on each tested case. Induction on total degree therefore gives L1 error <8/S for every coefficient: the initial coefficient is exact and 2/S+beta*(8/S)<8/S. The Euclidean norm error is no greater than the L1 error. For integer centers X,Y and m=floor(sqrt(X²+Y²)), the true magnitude lies between max(0,m-8)/S and (m+9)/S. Summing these outward bounds proves the strict finite violation. Continuity of the finite majorant then implies K_2<r, not merely <=r.

## Actual execution (Python standard library, zero floating point)

Run `python normalized-replay.py`. Exact executed source SHA-256: 3a2f3193123e9ed52589571e0039b95411ca2b99f42523a653ca7d71b67bf539; Git blob ae63bcc5bfaa7ef7f7b3cd3ef54fb007a5773abd. The raw JSON output SHA-256: da39931c048cbee3195ac1d3e66d9c845aa3f7bdf625c9c1e9c650abf19bf0c6.

For each row below the margin is sum of normalized nonconstant magnitudes minus 1. Numerators are exact signed integers, denominator 10^digits.

| Case | Degree | digits | Terms | Lower numerator | Upper numerator |
|---|---:|---:|---:|---:|---:|
| frozen r | 128 | 80 | 8384 | 356288589248796516670151387 | 356288589248796516670293877 |
| frozen r | 128 | 90 | 8384 | 3562885892487965166702227305936690186 | 3562885892487965166702227305936832714 |
| degree control | 94 | 80 | 4559 | -104026030781462686053855974111966 | -104026030781462686053855974034463 |
| r minus 10^-54 | 128 | 80 | 8384 | -170752867070020143912310431 | -170752867070020143912167941 |
| zero rotation | 128 | 80 | 8384 | -13127865775198324776262564925823273902980274864497351598357974669183213223733798 | -13127865775198324776262564925823273902980274864497351598357974669183213223647022 |

All three controls are strictly negative for their respective finite truncations; they do not prove a lower bound on the unknown Bohr radius. An initial test used beta<2/3 and refused the zero-rotation control at the contraction guard. The corrected uniform bound beta<3/4 with error 8/S was verified exactly for every case; all five executions passed. Both 80 and 90 digits corroborate the prior 150/170-digit direct-f recurrences. The normalized positive margin is >3.5628e-54. Exact difference from Feng's effective radius (listed ceiling minus 10^-42) is 82930767932343/250000000000000000000000000000000000000000000000000000 >0.

## Attribution, scope and verification

The family and rational parameter are inherited from the prior Patel/Jacob/Jiu/Feng work; see [Feng's pinned witness](https://github.com/kelvinfkr/tao-59a-certificate-20261207/tree/9202eb38a0f6dd76b556b76de73bbee11bd30a94) and the original proof's references. This supplement provides a different author-side numerical verification and a simple contraction error proof, not a stronger endpoint or new extremal family. No upstream code or restricted source data is reproduced. No independent third-party review of our refinement, new native falsIF.ai receipt, Governor release, or full Lean theorem is claimed. Retain the catalogue asterisk. The existing proposed catalogue submission still requires human contributor verification and authenticated submission, per current guidelines. No lower-bound claim is made here.
