# 93a: phase-sensitive tail verification supplement — 2026-12-13

Zach Sparks / falsIF.ai, GPT-6.2 research assistance. This is an author-side exact arithmetic supplement to the previously posted source-dependent starred lower bound C93 > 0.30294082147108108081. It does not change the numerical bound or claim external verification, native falsIF.ai admission/receipt, Governor release, or Lean certification.

## Exact scope
Let r=2752003/5000000, h=1-v_ac+psi and W_r=1-v_ac+Fourier(h 1_{[-r,r]}) as in Feng's certificate and our [previous supplement](https://github.com/zpsparks2026/optimizationproblems/tree/3ce62d56ef4ed532f0ef41f3d585044cf3d6e87f/falsifai-research/c93a-positive-sign/supplement-20261213). The prior author-side exact calculation gives all normalized endpoint derivative intervals D_j=h^(j)(r)/785^j (0<=j<48) and a bound on 2 integral_0^r |h^(48)|/785^48. These are pinned inherited inputs to the present checker, not independently regenerated here.

For y>=Y, put omega=2*pi*y and u=785/omega. Repeated integration by parts for even h, with odd derivatives zero at 0, gives W_r(y)=1+A(u) cos(r omega)+B(u) sin(r omega)+error, with
A(u)=-199/200+u^2 sum_{j=0}^{23} 2(-1)^j D_(2j+1) (u^2)^j/785,
B(u)=u sum_{j=0}^{23} 2(-1)^j D_(2j) (u^2)^j/785.
The absolute error is at most G(y)+E u^48, where G bounds the absolute Gaussian part of v_ac and E bounds the normalized derivative integral. For all y>=90, the translated Gaussian centers <=75 and widths >=2 give exponents >200, so their contribution is at most 2^-200 times the corresponding absolute weights. The Fourier Gaussian part uses pi>157/50, exact width-group sums, lower square roots and a positive finite Taylor lower bound for exp(x) inverted upward. The Gaussian loss decreases for y>=90. The separate derivative bound uses pi<22/7, Hermite L1 bounds and the absolute Gaussian Fourier moment recurrence, with the interval length 2r rather than 6/5 for the oscillatory terms. The polynomial has degree 40 and contributes zero at order 48.

The interval checker partitions the entire reciprocal-frequency range from 0 through an outward upper bound for 785/(2*pi*Y). For each closed cell, it bounds G using a valid lower integer frequency and E u^48 using the upper endpoint. Where the phase-independent amplitude sqrt(A^2+B^2) cannot prove the target, it instead encloses sin(r*785/u) and cos(r*785/u) by Machin pi intervals, Taylor series with remainder, and a Lipschitz expansion about the phase midpoint. No sampling is used for acceptance. All interval operations are directed BigInt; diagnostic floating values do not enter acceptance.

## Results
- Phase-independent check: W_r>10^-5 for y>=112 (267 cells), while the uniform 110 test fails.
- Exact derivative decomposition at orders 32,34,...,48: order 48 gives E<4.918e-7, compared to the previous bound <5.127e-7. The oscillatory Fourier term dominates at smaller orders.
- Phase-sensitive local-bound check: W_r>10^-5 for every y>=106, using 61 amplitude cells and 47 phase cells, maximum dyadic depth 12. All integer cutoffs 106 through 112 passed; 105 failed to close at depth 23. This is a failure of this enclosure, not a counterexample to W_r positivity.
- The unsupported margin 0.006 is rejected. Indeed along y=k/r tending to infinity W_r tends to 1-199/200=0.005 (Riemann–Lebesgue and Gaussian decay).

Thus the remaining inherited compact interval for author-side independent-of-source-checker replay is [r,106] instead of [r,125]. For 106<=y<=1000, the original shift R=r+10^-9 loses at most 8024*10^-9, leaving >1.976e-6>1.5e-6. Above 1000 the earlier tail proof applies unchanged. The previous after-shift residual and contraction estimates remain unchanged. The original catalogue asterisk and source-dependent qualification remain. The standalone Node wrappers were prepared, not separately executed; the arithmetic bodies ran in GPT's tool environment.

## Reproduce
Fetch the original continued.json from [Feng's pinned source](https://github.com/kelvinfkr/tao-93a-certificate-20261207/blob/b297386770dc3bec3042062442ee39325517ec00/continued.json), blob 20619f5bca2f11c91b847f197a8cb15171502e87. Fetch high-tail-result.json from the previous pinned supplement, blob 2e8f70a0dd427c09859bd5b3b106ecab5567319e. No upstream data are redistributed here.

Run:
```sh
node verify-envelope.cjs continued.json high-tail-result.json
node verify-order-bounds.cjs continued.json > ORDER_BOUNDS.replay.json
node verify-phase.cjs continued.json high-tail-result.json ORDER_BOUNDS.json
```
The final wrapper checks Git blob identities, including the published ORDER_BOUNDS.json. Compare the generated order-bound values to the published JSON (an exact replay file can have different trailing whitespace, which is why the third command uses the pinned file). The result files preserve exact outward endpoints, cell counts, and failed controls.

Attribution: original Gaussian triples Abi-Farah, refitted polynomial and compact certificate Feng, dual method and Arb checker Tomar; previous high-order endpoint calculations and this supplementary recombination Sparks/falsIF.ai with GPT-6.2. This is a proof-component supplement, not a new record or independent certification.
