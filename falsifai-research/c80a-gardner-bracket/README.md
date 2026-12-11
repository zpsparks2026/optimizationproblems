# A narrower certified bracket for the scalar Gardner root (zero-margin Ising perceptron)
Zach Sparks — falsIF.ai, 11 December 2026. GPT-6.2 assisted the derivation, independent directed numerical calculation, review and drafting.

## Result and scope
The unique scalar Gardner free-energy root in the parameter rectangle of Shmalo (2026) satisfies
```
0.8330785997395792 < alpha_star < 0.8330785997395793.
```
The endpoints are exact decimal rationals, not rounded floating-point estimates. This interval is 1000 times narrower than the previously catalogued bracket (0.8330785997395, 0.8330785997396), Kairui Feng, 8 December 2026. Its interpretation as the zero-margin Gaussian Ising perceptron capacity C80 uses **Shmalo's computer-assisted Theorem 1.1**, not a new proof of the global Huang and Ding–Sun hypotheses. Shmalo reports a full source-bound proof and subsequent internal replay, but explicitly states no independent reproduction or peer review. Retain the verification asterisk on the capacity interpretation; if that theorem is not accepted, this is solely a scalar-root refinement. No claim of independently establishing capacity, formal Lean certification, native falsIF.ai claim-specific validation, Governor release or external referee review is made. The enclosed computations were produced by GPT-assisted local MPFR arithmetic as part of the falsIF.ai research workflow; native substantive validation remains pending.

## Proof of the scalar bracket
Let Z be a standard normal, phi its density, Q its upper tail, H=phi/Q, s=1-q and b=sqrt(q/s). Put
```
P(psi) = E[tanh^2(sqrt(psi) Z)]
R_alpha(q) = alpha/s E[H(b Z)^2]
L(q) = E[log Q(b Z)]
C(psi) = E[log(2 cosh(sqrt(psi) Z))]
F(alpha,q) = P(R_alpha(q))-q
G(alpha,q,psi) = -psi*s/2+C(psi)+alpha*L(q).
```
Gaussian reflection permits either sign of bZ in the expectation. These are the fixed-point equations and Gardner free energy used in Ding–Sun and Shmalo. Work with alpha in [0.833078599,0.833078600] and q in [0.56394907949,0.56394908030]. The following rigorous derivative checks are computed by uniform.cpp, covering every q and alpha in these intervals. For positive psi,
```
b' = b/(2 q s)
R_q = alpha E[H(bZ)^2/s^2 + 2 b' Z H(bZ) H'(bZ)/s]
P_psi = E[(Z/sqrt(psi)) tanh(sqrt(psi) Z) sech^2(sqrt(psi) Z)].
```
The hazard derivative satisfies H'(t)=H(t)(H(t)-t)=1-Var(Z|Z>t), with 0<H'<1 (conditional mean H(t)>t and positive variance). Hence H(t)<=1+|t|. Integrating derivative terms over cells of width 1/128 on [-12,12] with directed endpoint enclosures and bounding the omitted Gaussian tail gives R_q in [11.0159,11.5280], P_psi in [0.06337,0.06866] and P_psi R_q in [0.69817,0.79143]. The complete parameter box gives 1<psi<4. For u=|Z|, b<2, b'<5 and s>2/5 bound the absolute R_q integrand by 25/4+50u+75u^2 and the P_psi integrand by u. The two-sided tail integrals are <1e-24 by the moments below. Positivity of R_q and P_psi and the affine dependence of R on alpha give F_alpha>0 and F_q<0. The four signs at the outer alpha endpoints in uniform.log, with brackets inside the full q rectangle, imply F crosses zero exactly once throughout the alpha interval (by monotonicity in alpha at the q rectangle edges). The root q(alpha) is increasing and differentiable. The root psi(alpha)=R_alpha(q(alpha)) is increasing too; uniform.log encloses both outer roots in Shmalo's stated psi interval [2.5763513100,2.5763513224].

Integration by parts in the Gaussian gives E[ZH(bZ)]=b E[H'(bZ)]. Combining with H'=H^2-tH yields E[H^2]=(1+b^2)E[H']. Thus L'=-b' b E[H']=-E[H^2]/(2s). Likewise C'=(1-P)/2. Consequently G_q=(psi-R)/2 and G_psi=(q-P)/2, both zero on the fixed-point branch. Along that branch dG/dalpha=L(q)<0. The two strictly opposite signs of G proved below therefore enclose its unique zero, which is the claimed scalar root.

## Rigorous quadrature error used by the endpoint program
For each unscaled expectation use a trapezoidal grid h=1/384 with 9217 nodes kh from -12 to 12. Define T=12+h/2, r=1/32. For complex z=x+iy with |x|<=T, |y|<=r, we have b<1.14, |t|=|bx|<13.69 and |delta|=|by|<=0.035625. Along the vertical segment the relative change in Q(t+i delta) from Q(t) is bounded by
```
|delta| H(t) exp(|t delta|+delta^2/2) < .035625*14.69*1.64 < .9.
```
So Q is nonzero, log Q has an analytic branch real on the real axis, and |H(t+i delta)|<250. The real bound |log Q(t)|<=1+|t|+t^2/2 follows by integrating H from 0 (for t<=0 use Q(t)>=1/2). The analytic log correction is at most -log(1-.9)<3. For the spin integrands |Im sqrt(psi)z|<1/16; cosh(a+iv)/cosh(a)=cos(v)+i tanh(a)sin(v) differs from 1 by less than .07. Thus its analytic logarithm and tanh are bounded, with |tanh|<2. Each integrand including standard Gaussian density is bounded on the rectangle by 10^6 exp(-x^2/2); this deliberately loose constant also bounds the hazard square. At either vertical edge the bound is <6e-26.
Apply the residue theorem to f(z) cot(pi z/h)/(2i) along the rectangle, with poles at the grid nodes. On the horizontal sides cot differs from its limiting values -i and +i by at most 2/(exp(2pi r/h)-1); at the half-grid vertical edges its modulus is <=1. Shift the two horizontal integrals back to the real segment by Cauchy's theorem. The total horizontal discrepancy is bounded by 4T*10^6/(exp(24pi)-1), and the vertical plus shift terms by 4r*6e-26. Use pi>25/8 and exp(75)>3e32. The real Gaussian tail moments of orders 0,1,2 beyond 12 on one side are bounded by phi(12)/12, phi(12), (12+1/12)phi(12). With phi(12)<6e-32 and the unscaled real integrands bounded before density by 1+4u+4u^2, the two-sided tail is <1e-27. The sum of these error bounds is <1e-24 for each expectation. check-envelope.py checks the needed rational exponential estimates and comparator inequalities by finite series with remainder. R scales its expectation error by alpha/s.
All node arithmetic is MPFR 192-bit directed rounding, including erfc, tanh, cosh, log and exp. Evaluate psi and G on the entire q-root interval rather than just a floating-point root. The program prints outward decimal intervals:
- at alpha=0.8330785997395792, q in [0.5639490800845616094601,0.5639490800845616094606], F at the left >6.0718e-23 and at the right <-6.5267e-23; G in [3.66045e-17,3.66206e-17].
- at alpha=0.8330785997395793, q in [0.5639490800845616890114,0.5639490800845616890120], F at the left >7.7470e-23 and at the right <-7.4162e-23; G in [-7.20749e-17,-7.20556e-17].
These signs, together with strict branch monotonicity, prove the bracket. This is not a finite-N bound or a numerical approximation without an error bound.

## Reproduce
Original executed source and logs are preserved byte-identically from the 9 December research checkpoint. The Linux LP64 MPFR ABI declarations were used because the development header was unavailable. The tested runtime was MPFR 4.2.2. A portable reviewer may substitute the official mpfr.h declarations and revalidate. The uniform program includes the endpoint program with main renamed; an original compiler warning about the renamed, uncalled function does not affect the uniform entry point.
```sh
python3 check-envelope.py
g++ -O2 -std=c++17 interval-direct.cpp /lib/x86_64-linux-gnu/libmpfr.so.6 -o endpoint
./endpoint
g++ -O2 -std=c++17 uniform.cpp /lib/x86_64-linux-gnu/libmpfr.so.6 -o uniform
./uniform
```
The shell may need the appropriate MPFR library location. Original negative controls: replace the first lower q endpoint 5639490800845616094601 by 5639490800845616094606 (exit 3); change first alpha to 0.8330785997395793 and its q endpoints to the corresponding second endpoint pair (exit 4). Logs retained. Source pins (Git blobs):
- interval-direct.cpp: 4fa63f1dbc4ff8935af739c43815f9f4a440a455
- uniform.cpp: 21f92e6f651de1acc91792e903f11b475f36fd29
- check-envelope.py: 047e00958d0ab1db7861eff7357b2c19206886a1
- output-direct.txt: d349bce84b56f1c101024a515190b8caf2395d5e
- uniform.log: a3526d0300820cd144f54e8eb860a3e3a7afb097
- bad-q.log: 2db180a6078d69cc42691bd87498a68fde2eece0
- bad-sign.log: 8e672fda3c7b739885c4e9589f30ce0c4d313ffc

## References
- Yitzchak Shmalo, *The storage capacity of the Ising perceptron: verification of the outstanding numerical conditions*, [arXiv:2607.11010](https://arxiv.org/abs/2607.11010), Theorem 1.1, source [pinned manuscript and verification package](https://github.com/yspennstate/ising-perceptron-capacity/tree/a129750c14e56a4eb62983fffa390435d2f1b25c).
- Kairui Feng, [A narrower interval for the zero-margin Ising perceptron capacity](https://github.com/kelvinfkr/tao-80a-certificate-20261208/tree/8f3e060f48e7aef784fef7e7b7003c209aa56b3e), prior scalar bracket, 8 December 2026, catalogue PR #638. The present MPFR checker and strip-error argument are independently authored, with no copied Feng or Shmalo source data.
- Jian Ding and Nike Sun, *Capacity lower bound for the Ising perceptron*, PTRF 193 (2025), 627–715; Brice Huang, *Capacity Threshold for the Ising Perceptron*, FOCS 2024. The global hypotheses and their claimed verification are inherited from Shmalo; further independent global verification is not part of this submission.
