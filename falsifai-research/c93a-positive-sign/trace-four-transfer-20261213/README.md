# Fourth-power trace improvement to the positive sign-uncertainty lower bound (#93a)

Zach Sparks / falsIF.ai; mathematical derivation and independent coordinator arithmetic by GPT-6.2. December 13, 2026 Central (December 14 UTC). Source-dependent ordinary computational proof for starred review; not an independent human review, native falsIF.ai receipt, Governor release, Lean certificate or catalogue acceptance.

The new strict lower endpoint in the catalogue normalization \(C_{93}=A_+(1)^2\) is
\[
 C_{93} > 0.302940834277802397901156.
\]
It exceeds the preceding public falsIF.ai bound 0.30294083357989442161 by exactly \(697907976291156/10^{24}\), and Feng's catalogue endpoint 0.30294082048036 by exactly \(13797442397901156/10^{24}\). It is a further transfer of the existing witness, not a new optimized Gaussian mixture. The shared expansion worker reported the endpoint earlier on December 13; this package records a separate exact rational replay of the decisive transfer.

## Pinned dependencies and attribution

All definitions, Gaussian/poly coefficient bounds, high-order endpoint, residual and phase-tail derivations and dual exclusion are those of the [preceding public transfer](https://github.com/zpsparks2026/optimizationproblems/blob/f2cd54473552265459ae5197a2c7850c0fb85ceb/falsifai-research/c93a-positive-sign/shift-supplement-20261213/README.md), including its [exact result](https://github.com/zpsparks2026/optimizationproblems/blob/f2cd54473552265459ae5197a2c7850c0fb85ceb/falsifai-research/c93a-positive-sign/shift-supplement-20261213/RESULT.json) (Git blob 71173d91f6bd3537662dfe9a612a74e29f05c083), and the [original dual argument](https://github.com/zpsparks2026/optimizationproblems/blob/df7ceb9892891fa5a6959f8f4dd89235889bde5a/falsifai-research/c93a-positive-sign/README.md). The compact margin \(W_r\ge10^{-5}\) on \([r,106]\) is inherited from [Feng's pinned complete Arb certificate](https://github.com/kelvinfkr/tao-93a-certificate-20261207/tree/b297386770dc3bec3042062442ee39325517ec00), which covers \([r,1000]\) and provides runner, exact inputs and archived receipts, with [Tomar's checker](https://github.com/tejasvi/sign-uncertainty-constant/tree/fc089b812283a19f805502127442672ce58dbea9). Tomar supplies the Fourier-antisymmetric dual argument, Feng the refitted polynomial and interval proof, and Bassem Abi-Farah the original Gaussian triples. Retrieve dependencies from their original repositories; no third-party code or witness table is redistributed here. Full independent compact Arb replay has not been performed by the author/coordinator; rerun from a fresh receipts directory according to the pinned original dual proof. The cited finite algorithm and archived complete proof are the source-dependent basis of this starred claim, not a new assumption of compact positivity.

## Exact trace norm certificate

For \(R=r+\delta,\ r=2752003/5000000,\ \delta=12535/10^{12}\), the real restricted cosine operator has symmetric kernel \(\cos(2\pi xy)\) on \([-R,R]\). It is compact self-adjoint and Hilbert-Schmidt, so \(\|K_R\|^4\le {\rm tr}(K_R^4)\). Under the unitary change of variables to \([-1,1]\), its kernel is \(R\cos(2\pi R^2 uv)\).

Use rational endpoints \(p=3.14159265358979323846\), \(p_h=3.14159265358979323847\) bracketing \(\pi\), verified by alternating arctangent series in Machin's formula. Set \(z=2pR^2\). The polynomial kernel divided by \(R\) is \(P(u,v)=\sum_{i=0}^{12} a_i u^{2i}v^{2i}\) with \(a_i=(-1)^i z^{2i}/(2i)!\). Uniformly for \(u,v\in[-1,1]\),
\[
|\cos(2\pi R^2uv)-P(u,v)|\le\eta=2(p_h-p)R^2+(2p_hR^2)^{26}/26!,
\]
by the mean-value bound and alternating cosine remainder, since \(2p_hR^2<2\). In particular \(|P|\le1+\eta\).

Let \(M_{ij}=2a_i/(2(i+j)+1)\), \(0\le i,j\le12\). Integration of the four factors around a cycle, or finite-rank trace, gives the polynomial operator fourth trace exactly as \(R^4\sum_{ij}(M^2)_{ij}(M^2)_{ji}\). A telescoping four-product difference bounds the actual fourth trace from above by this expression plus \( (2R)^4\,4\eta(1+\eta)^3\). Exact Fraction arithmetic verifies that this upper bound is less than \(0.929048^4\). The outward upper value is below 0.744991526, whereas the fourth power is above 0.744993718. Thus \(\|K_R\|<0.929048\), replacing the earlier Hilbert-Schmidt ceiling 0.944.

## Transfer and endpoint

Use the conservative rational enclosures \(H_0=3.015875462232378\), \(H_1=26406.648478714\), \(H_2=2117374677287.630\), \(e_{\rm old}=0.000000003125135793414564\) and \(T=0.002346052569863439\) (the last is a lower bound). All five are outward relative to the pinned RESULT.json intervals; the coordinator separately checked those inequalities using exact integers. With \(d=199/200\), the prior derivation gives
\[
 B=H_0+H_1\delta+H_2\delta^2/2+5\delta,\qquad
 L=\delta(2p_h d r^2+2B),\qquad
 e=e_{\rm old}/(1-120\delta/r)+10^{-79}+L.
\]
The four uniform positivity lower bounds are \(10^{-5}-2p_h d\,106\delta-L,\ 2\cdot10^{-5}-2p_h d\,125\delta-L,\ 1/2000-2p_h d\,1000\delta-L,\ T-L\). These cover all \(y\ge R\) by the prior compact, phase-sensitive and absolute tail proofs. The checker verifies each exceeds \(2Re/(1-0.929048)\). The smallest surplus is greater than \(3.81\cdot10^{-9}\). The transfer test fails at \(\delta=12550/10^{12}\) with the same conservative contraction ceiling; this is not a disproof at that radius. As established in the pinned original dual exclusion argument, the strict positivity and contraction imply \(C_{93}\ge R^2\). Report the strict smaller rational square \((R-10^{-12})^2=0.302940834277802397901156\), without asserting attainment.

## Reproduction and status

Run `python3 verify_trace_transfer.py` (Python standard library only); optionally supply the exact prior RESULT.json as the first argument to check its Git blob hash and the five outward enclosures. The exact rational core and larger-displacement control were executed in a separate local coordinator Python calculation. The input identities and five enclosure comparisons were checked separately via the retrieved prior JSON. The new packaged optional filesystem wrapper has not been separately executed against a local copy of that JSON. The underlying pinned earlier computational inputs, full Arb compact computation and source proofs have not been freshly replayed in this invocation. No claim-specific native receipt or independent external verification is asserted. Independent review, actual native integration and formal certification remain outstanding. The catalogue asterisk must remain. Human contributor review of all AI-provided information is required before submission under the external contribution policy. No human review is attested by this note.
