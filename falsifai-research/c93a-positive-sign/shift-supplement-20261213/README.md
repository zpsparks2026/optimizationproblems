# Sharper continuation of the positive sign-uncertainty lower bound (93a)

Zach Sparks (falsIF.ai), 13 December 2026; mathematical derivation and verification assisted by GPT-6.2. This is an openly reviewable, source-dependent ordinary computational proof for the catalogue's starred route, not independent third-party verification, full native falsIF.ai validation, Governor release, or Lean certification.

For the catalogue normalization \(C_{93}=A_+(1)^2\), the strengthened strict endpoint is

\[
C_{93}>\frac{30294083357989442161}{10^{20}}=0.30294083357989442161.
\]

This is larger than Feng's exact recorded endpoint by \(1309953442161/10^{20}\), and than our previous source-dependent endpoint by \(1210881334080/10^{20}\). It is the same inherited Gaussian mixture and degree-40 polynomial; only the point mass and its matching cosine move. No refitting or redistribution of the original data is involved. This new bound supersedes our earlier candidate, which was not accepted in the catalogue.

## Pinned dependencies and review scope

Use the definitions of \(v_b,h_b,\phi_b,W_b,\rho_b,K_b\) and the dual exclusion argument in [our original proof](https://github.com/zpsparks2026/optimizationproblems/blob/df7ceb9892891fa5a6959f8f4dd89235889bde5a/falsifai-research/c93a-positive-sign/README.md). Put \(r=2752003/5000000\), \(d=199/200\). The only new numerical premise inherited from the original interval checker is \(W_r\ge10^{-5}\) on \([r,106]\), which is a restriction of Feng's published full compact proof. The exact-source Arb runner and Tomar's checker are linked below and can be rerun with empty receipts; the complete compact replay has not been independently performed by this author. The proof is source-dependent in that sense. An independent full replay remains necessary for removal of the asterisk.

- [Feng's exact certificate, runner, and proof receipts](https://github.com/kelvinfkr/tao-93a-certificate-20261207/tree/b297386770dc3bec3042062442ee39325517ec00), in particular continued.json, Git blob 20619f5bca2f11c91b847f197a8cb15171502e87; SHA-256 dddf49a4e1e131b4ac1a3d1bd2c6fec9c4978f280bc5167bf327efa2716333f0. The Gaussian triples originate with Bassem Abi-Farah; the compact certificate and refitted polynomial are Feng's.
- [Tomar's pinned checker](https://github.com/tejasvi/sign-uncertainty-constant/blob/fc089b812283a19f805502127442672ce58dbea9/checker/check_cert_pm.py), blob 64b25489efbc0a03d7dbeb8cd2561abb8efd6739. The Fourier-antisymmetric dual argument and Arb checker are Tomar's. The compact proof uses second-order Taylor interval enclosure with explicit Gauss-Legendre/Bernstein ellipse error for all three derivatives used, and recursively covers closed rational intervals. Floating values in its compact report are diagnostics after the Arb acceptance inequality.
- [Earlier exact endpoint, moment and tail supplement](https://github.com/zpsparks2026/optimizationproblems/tree/d3d3c3714dc264df5b8085b272e89b2b05db041d/falsifai-research/c93a-positive-sign/supplement-20261213), including high-tail-result.json (blob 2e8f70a0dd427c09859bd5b3b106ecab5567319e) and moments-result.json (blob 7fb3c4ede6ef62f379698484270d9e2631ca1ff9).
- [Exact phase-sensitive tail supplement](https://github.com/zpsparks2026/optimizationproblems/tree/d3d3c3714dc264df5b8085b272e89b2b05db041d/falsifai-research/c93a-positive-sign/phase-tail-supplement-20261213), including PHASE_RESULT.json (blob 97fe38bcd54c78ef72dfb1994cb7f426da3f6750). Its arithmetic body and the preceding supplement's arithmetic bodies were run author-side in a tool environment. Their standalone Node wrappers have not been separately replayed. The present calculation pins and checks their resulting interval data; it does not assert a fresh execution of all underlying computations.

## 1. Improved local perturbation

Set \(\delta=12/10^9\) and \(R=r+\delta=0.550400612\). In the original certificate replace both the radius and the single point-mass location by \(R\); keep the Gaussian triples and polynomial unchanged. The numerical endpoint reported below is deliberately smaller than \(R^2\).

For \(|x|\le r\),
\[
|h_R(x)-h_r(x)|\le 2\pi d |x|\delta,
\]
so its integral on the old interval is at most \(2\pi d r^2\delta\), not a bound using the worst pointwise value throughout.

The pinned high-order endpoint data enclose \(|h_r(r)|<3.016\) and \(|h'_r(r)|<26690\) (the derivative normalization is \(785^j\)). The new exact checker reads all 1,130 coefficients and verifies their absolute sum \(w<2.2\cdot10^6\), \(\sum |q_j|(3/5)^{2j}<250000\), and \(P_2=\sum_{j\ge1}2j(2j-1)|q_j|(3/5)^{2j-2}<34000000\), with \(2\le a\le2048,0\le s\le75\).

For a translated Gaussian \(f(x)=e^{-\pi a(x-s)^2}\) the uniform real second derivative bound \(6\pi a\) follows from \(|u|^2e^{-u^2}\le1\). For the Fourier Gaussian envelope \(g=e^{-\pi x^2/a}\), use \(|g'|\le2\sqrt{\pi/a}<3,\ |g''|\le6\pi/a<12\). The cosine frequency is \(2\pi s<600\); the second derivative of \(2a^{-1/2}g\cos(2\pi sx)\) has magnitude less than \(2(12+2\cdot3\cdot600+600^2)\). Together with the two translates, this is below \(10^6\) per Gaussian pair. Thus
\[
H_2=10^6w+P_2+25<3\cdot10^{12}
\]
bounds \(|h_r''|\) on \([-3/5,3/5]\). The 25 term bounds the old point-cosine second derivative. Let \(H_0,H_1\) be outward upper bounds read from the endpoint intervals. On either new shell \(r\le |x|\le R\), Taylor's theorem and the bound \(2\pi d(3/5)<5\) give
\[
|h_R(x)|\le B=H_0+H_1\delta+\tfrac12 H_2\delta^2+5\delta .
\]
Therefore the entire Fourier perturbation is bounded by the explicit norm
\[
\|\phi_R-\phi_r\|_1\le L=\delta(2\pi d r^2+2B)
<9.511928\cdot10^{-8}.
\]
The checker uses the full outward values, not the displayed roundings.

## 2. Four bands of positivity

The earlier phase-sensitive proof at cutoff 106 accepted 61 amplitude cells and 47 phase cells with target \(m_0=10^{-5}\). In amplitude cells its squared gap \((1-G-Eu^{48}-m_0)^2-(A^2+B^2)\) is bounded below by more than \(2.0100\cdot10^{-5}\); the threshold before squaring is positive and at most one. Increasing the target by \(10^{-5}\) reduces its square by at most \(2\cdot10^{-5}\). The gap also implies that threshold is bigger than the increment. Phase-cell direct lower slacks exceed \(0.0025\). Consequently those exact same closed cells certify \(W_r>2\cdot10^{-5}\) for all \(y\ge106\); the verifier compares the actual scaled integer gaps, including a two-unit rounding guard. Separately the pinned 125-tail result gives \(W_r>1/2000\) for \(y\ge125\).

For \(R\le y\le106\), \(106\le y\le125\), and \(125\le y\le1000\), respectively, the original lower margins \(10^{-5},\,2\cdot10^{-5},\,1/2000\) lose at most \(2\pi dY\delta+L\) where \(Y=106,125,1000\). All these bands include their endpoints.

Above 1000 the cosine displacement is not estimated by an unbounded frequency difference. Instead let \(D_j=h_r^{(j)}(r)/785^j,\ u=785/(2\pi y)\). The high-order integration-by-parts certificate bounds the absolute Fourier integral by
\[
2(2\pi y)^{-1}\sum_{j=0}^{47}|D_j|u^j+E u^{48}
\]
with its pinned normalized remainder \(E\). The absolute Gaussian contribution decreases above 125, so its pinned upper bound at 125 suffices at 1000 and beyond. Taking the outward upper value of the displayed expression at 1000 and subtracting it and that Gaussian bound from \(1-d\) gives more than 0.002346 before subtracting \(L\). This argument is independent of the point-cosine phase and hence valid uniformly for \(W_R\).

The four new lower margins, rounded for explanation only, are \(1.9526300776\cdot10^{-6},\,1.0527226659\cdot10^{-5},\,4.2488364816\cdot10^{-4},\,0.0023459574506\). Each is checked by directed integer arithmetic.

## 3. Residual and contraction

The earlier moment calculation bounds the sum of absolute weighted coefficients through degree 120, including its quadrature error and high tail, by \(3.126\cdot10^{-9}\) at the earlier radius \(r+10^{-9}\), hence at \(r\). On the larger radius \(R\) the first 61 terms increase by at most \((1+\delta/r)^{120}\le (1-120\delta/r)^{-1}\). Since the polynomial has degree 40 and \(2\pi rR<3,\ \|\phi_r\|_1<12\cdot10^6\), the remaining absolute series is at most \(24\cdot10^6\,3^{122}/122!<10^{-100}\). The checker adds a larger \(10^{-79}\) allowance. Therefore
\[
\sup_{[-R,R]}|\rho_R|
\le e = \frac{e_{\rm old}}{1-120\delta/r}+10^{-79}+L
<9.824442\cdot10^{-8}.
\]
Here \(e_{\rm old}\) is the pinned outward moment total; the Fourier change is bounded by \(L\).

The contraction is recomputed at the new radius, using
\[
\|K_R\|^2\le\|K_R\|_{\rm HS}^2
=2R^2+\frac{\operatorname{Si}(4\pi R^2)}{2\pi}.
\]
With \(z=4\pi R^2<4\), the series in the second term is \(2R^2\sum_{j\ge0}(-1)^j z^{2j}/((2j+1)(2j+1)!)\). The terms decrease (already the first ratio is less than \(16/18\)); the even truncation at 20 gives an upper bound, not an equality. Machin's formula supplies outward rational intervals for \(\pi\). The resulting upper square is below \(0.891132017<0.944^2\).

All four exact lower margins exceed \(2Re/(1-0.944)\), whose outward upper value is below \(1.9312066320\cdot10^{-6}\). The smallest strict margin surplus exceeds \(2.1423\cdot10^{-8}\). Thus the dual exclusion argument in the original proof applies to radius \(R\): any nonzero self-Fourier admissible function nonnegative outside this radius would contradict the strict margin and contraction inequality. Dilation and self-Fourier symmetrization as in the original proof give \(C_{93}\ge R^2\). Reporting the strictly smaller rational square \((5504006119/10^{10})^2\) proves the displayed strict inequality without claiming attainment or strictness at \(R^2\). A shift of \(13\cdot10^{-9}\) fails this sufficient transfer test (not a counterexample to the conjectured bound).

## 4. Reproduction and limitations

Use the four pinned JSON files listed above (obtain from their original authors/repositories rather than redistributing them). Run:

    node verify-shift.cjs continued.json high-tail-result.json moments-result.json PHASE_RESULT.json

The wrapper verifies all Git blob identities. The arithmetic function ran with directed BigInt intervals at scale \(10^{80}\) in the author-side tool environment; the exact output is RESULT.json. The wrapper itself has not separately been executed. To reproduce the inherited computations, first follow the previous supplement instructions for the exact endpoint, moment, phase and remainder inputs; for the compact premise rerun Feng's pinned Arb runner on a fresh receipts directory (including the split-early block) using the pinned Tomar checker and original certificate, as specified in the original proof. No new claim-specific native falsIF.ai receipt, Governor approval, full independent compact replay, Lean theorem or external verification is asserted. Asterisk retained. No source data copied here.
