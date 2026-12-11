# Integrated cutoff refinement for the real Grothendieck constant — conditional research note

**Zach Sparks · falsIF.ai · December 10, 2026 (US Central)**

**Status: source-dependent candidate, not an established record, not a catalogue submission, not peer-reviewed, not fully kernel-certified, and not a Governor release.** GPT-6.2 assisted with mathematical derivation, exact rational implementation, source review and this note. Human contributor review is still pending. This is a public research artifact, not a claim of independent verification. The conditional candidate is $K_G^{\mathbb R}<1.779706022902$. No change to the underlying rounding function or preprocessing polynomial is claimed.

## 1. Provenance and precise inputs

We refine the cutoff summation in Ali Uyar's December 2026 work, not the original five-variable construction of Junyu Ren or Bo Peng's interval-arithmetic head and circle enclosures. See Peng, *Certified Fourier rounding for the real Grothendieck inequality*, [arXiv:2610.24417v1](https://arxiv.org/abs/2610.24417v1), equation (4), Proposition 3.1, equations (38)–(40), Appendix C / exact rational parameters; Uyar, *Certified Two-Sided Bounds for the Real Grothendieck Constant*, [DOI 10.5281/zenodo.24852153](https://doi.org/10.5281/zenodo.24852153), section 3, especially Lemma 3.1 and equation (4), page 6. The [pinned source file](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/145-real-grothendieck/verify_r1.py) (Git blob c2a0719339b412f94b7851922b047c9b8b2ad3f3) contains the exact 41 signed polynomial coefficients and 48 grouped fourth-derivative ceilings. The source is read, not redistributed or executed by our replay.

The imported computational assertions are the finite head floor $c_1-\sum_{3\le n\le403,\ n\ {\rm odd}}|c_n|>0.88263349$ (Peng), and the validity of the 48 grouped ceilings for the first 768 of Peng's 2048 first-quadrant panels (as reported and source-linked by Uyar). Each group consists of 16 consecutive panels. The new replay checks the source polynomial norm and all arithmetic downstream of those asserted ceilings, not the underlying Arb producer or independent validity of the physical witness. A direct comparison of each of the 768 original ancillary panel enclosures and the physical parameters to the pinned grouped ceilings remains to be completed in our present public packet. The published upstream statements are explicitly identified, not claimed as our discoveries.

## 2. Analytical reduction

Let $h(\theta)=H(e^{i\theta})$, where $H(z)=\sum_{n\ {\rm odd}>0}c_nz^n$ is Peng's scalar kernel with real coefficients. Write $g=h^{(4)}$. Peng's boundary regularity and coefficient expansion give Fourier coefficients $\widehat g(n)=n^4c_n$ at positive odd $n$. Normalize circle integration by $1/(2\pi)$. Set $x=2\theta/\pi$ on the first quadrant, $a=7/32$, $b=3/8$. Define the cutoff to equal 1 for $x\le a$, 0 for $x\ge b$, and on the transition define
$$
\chi(x)=C((x-a)/(b-a)),\qquad
C(t)=1-\frac{23!}{(11!)^2}\int_0^t s^{11}(1-s)^{11}\,ds.
$$
Extend it evenly and with period $\pi$. This is Uyar's cutoff, not a new choice. It has matching derivatives through order 11 at both joins. Set $u=\chi g$ and $v=(1-\chi)g$. The latter vanishes near the real-axis singularities and its weak twelfth derivative is the piecewise ordinary derivative: the joins introduce no point masses, since derivatives through order 11 match; the reflection seams lie in a constant-cutoff region. On the far region holomorphic continuation is justified below. For
$S_m=\sum_{n>403,\ n\ {\rm odd}}n^{-2m}$, the triangle inequality, Cauchy–Schwarz and Bessel (or Parseval) yield
$$
\sum_{n>403,\ n\ {\rm odd}}|c_n|
\le \sqrt{S_4}\,\|u\|_2+\sqrt{S_{16}}\,\|v^{(12)}\|_2.
$$
This needs only the positive odd Fourier modes; including all modes in the norm is safe. Because $h(-\theta)=\overline{h(\theta)}$ and $h(\theta+\pi)=-h(\theta)$, the squared norms reduce to integration in the first quadrant, with measure $dx$ after rescaling. The even cutoff preserves these symmetries.

For every $m$ used, convexity of $s^{-2m}$ on the positive line proves
$$
S_m\le \sum_{j=0}^{99}(405+2j)^{-2m}+\frac{1}{2(2m-1)604^{2m-1}}.
$$
Indeed the intervals centered on the omitted odd integers $605,607,\ldots$ partition $[604,\infty)$ and Jensen's inequality bounds each midpoint by its interval average.

## 3. New integrated near energy

Write $G_j$ for the asserted ceiling on $|g|$ on $x\in[j/128,(j+1)/128]$ for $0\le j<48$. Instead of replacing the decreasing cutoff by its maximum on each panel, integrate its square exactly:
$$
\|u\|_2^2\le E=\sum_{j=0}^{47}G_j^2 w_j,
\quad w_j=\begin{cases}
1/128,&j<28,\\
(5/32)\int_{(j-28)/20}^{(j-27)/20} C(t)^2\,dt,&28\le j<48.
\end{cases}
$$
The remaining region contributes zero. The integrand is a degree-46 rational polynomial; the antiderivative is obtained by squaring its coefficients and dividing degree-$k$ coefficients by $k+1$. A previous independently organized positive Bernstein-basis integration gives the same rational energy. No quadrature or floating point is used. The new exact replay verifies all 20 transition integrals, positive decreasing weights, and
$$\sqrt{S_4E}<0.00001730440325.$$
The earlier near ceiling from Uyar is 0.00001736410862; the difference is a tightening of the integration, not an improved head or sign kernel.

## 4. Replayed far energy and analytic justification

The far estimate uses Uyar's same Cauchy-disk and cutoff construction. We give the transfer to the computation explicitly. For complex correlation $z$ with $|\operatorname{Re}z|<1$, diagonalizing the bivariate Gaussian covariance gives factors with variances $1+z$ and $1-z$. Their absolute integrals are respectively $\sqrt{|1\pm z|/(1\pm\operatorname{Re}z)}$, hence the absolute integral of the pair density is
$$ d(z)=\sqrt{|1-z^2|/(1-(\operatorname{Re}z)^2)}.$$
On compact subsets these densities and their derivatives are dominated by integrable Gaussians, so the bounded sign functions can be integrated holomorphically. The five independent Gaussian pairs give $|H(z)|\le(\pi/2)d(P(z))d(z)^4$ wherever both real parts have magnitude less than 1, by the Hermite identity for real correlations and analytic continuation from the unit disk. The continuation agrees with the absolutely convergent boundary series on the arcs in question.

For a disk $|w|\le r$ in the angular variable, let $z=e^{i(\theta+w)}$ and choose a rational $T\ge e^r$. Then $|z|\le T$ and $|z^k-e^{ik\theta}|\le T^k-1$. Put $A=\sum|p_k|T^k$, $Q=\sum|p_k|$ and $R_P=p_1+p_3+\sum_{k\ge5}|p_k|+A-Q$. The checked signs $p_1>0>p_3$ and $p_1+9p_3>0$ make the cubic $p_1t+p_3(4t^3-3t)$ strictly increasing on $[-1,1]$. Thus $R_P$ bounds $|\operatorname{Re}P(z)|$. For a real first-quadrant panel $\theta\in[L,U]$, $R_z=1-L^2/2+L^4/24+T-1$ bounds $|\operatorname{Re}z|$. We use only radii for which both bounds are nonnegative and strictly below 1. The numerator $|1-z^2|$ is bounded by $2\min(1,U)+T^2-1$ by the triangle inequality and $\sin\theta\le\min(1,\theta)$. Also $|1-P(z)^2|\le1+A^2$. Cauchy's derivative estimate yields
$$
\frac{|h^{(4+m)}(\theta)|}{403^m}
\le \frac{\pi}{2}\sqrt{\frac{1+A^2}{1-R_P^2}}
\left(\frac{2\min(1,U)+T^2-1}{1-R_z^2}\right)^2
\frac{(4+m)!}{403^m r^{4+m}}.
$$
This is the formula of Uyar's Lemma 3.1, with outward rational bounds on $\pi$, exponentials and square roots. The code uses 512 panels in $x$, the 28 radii $6/500,8/500,\ldots,60/500$, and the best admissible bound per derivative on every far-support panel. It bounds the polynomial derivatives of $1-C$ on each transition by their exact finite Taylor expansions at the midpoint, summed in absolute value over the half-width. The factor $(2/(\pi(b-a)403))^i$ converts the $i$th $t$-derivative to the scaled $\theta$-derivative. Leibniz's identity then bounds $|v^{(12)}|/403^{12}$ by the sum of products with binomial coefficients. Squaring and integrating the resulting panel constants with weight $1/512$, and restoring $403^{24}$ in the squared Fourier-tail bound, gives
$$
\sqrt{S_{16}}\|v^{(12)}\|_2\le0.00000057010658.
$$
This replay evaluates 400 far-support panels and 10,712 admissible radius-panel pairs. We do not claim a new far estimate or a new analytic lemma.

## 5. Universal transfer and endpoint

The two tail ceilings sum to $0.00001787450983$. Combined with the imported head floor, they yield $\Gamma=c_1-\sum_{n\ge3}|c_n|>\gamma_0=0.88261561549017$. To see the scope of Peng's Proposition 3.1, fix any finite real matrix and a maximizing family of unit vectors (compactness of the finite Gram-matrix set). After a common sign flip if necessary, the linear payoff is its vector optimum $V\ge0$. Every tensor-power family is also feasible, so the absolute degree-$n$ payoff is at most $V$. The signed preprocessing polynomial is realized by the direct sum of tensor powers with weights $\sqrt{|p_k|}$ and signs on one side, using orthogonal padding to complete unit length; the four auxiliary pairs use the reflected right-hand vector. Gaussian sign rounding has expected payoff $(2/\pi)\sum M_{ij}H(\langle x_i,y_j\rangle)$, at least $(2/\pi)\Gamma V$, whereas every realization is bounded above by the sign optimum. Absolute convergence of the scalar series justifies summation. This proves the uniform bound $\pi/(2\Gamma)$ for arbitrary matrix sizes and vector dimensions, not merely a tested finite dimension.

Using Machin's identity with alternating rational arctangent series, $\pi<3141592653589794/10^{15}$. The exact margin is
$$
2\gamma_0(1.779706022902)-3141592653589794/10^{15}
=\frac{15715798793667}{25000000000000000000000000}>0.
$$
Conditional on the upstream head and grouped derivative enclosures, this gives the stated strict universal upper endpoint. The numerical improvement over Uyar's source-reported 1.779706143292 is exactly $12039/10^{11}=0.000000120390$. Tao's [catalogue page](https://teorth.github.io/optimizationproblems/constants/10a.html) was checked on December 10, 2026 and still lists Peng's starred 1.77987164; neither Uyar's newer result nor the present candidate is asserted to have been accepted by that catalogue. No claim of optimality or verified novelty beyond the explicitly described integration change is made.

## 6. Reproduce and review

Obtain the original file from the pinned source link above, for example:
```sh
curl -fL 'https://raw.githubusercontent.com/aliuyar1234/verified-math-bounds/f1705f2ac851a82d3098014261ec5cca8ad899a8/145-real-grothendieck/verify_r1.py' -o verify_r1.py
node replay.mjs verify_r1.py
```
The Node.js 18+ wrapper verifies the exact Git blob and reads the literal inputs only. The exact BigInt rational function was run directly against the fetched pinned source during preparation; the command-line wrapper itself was not separately executed in that environment. The output is recorded in results.json. Three one-unit downward threshold controls fail the corresponding conservative arithmetic comparisons; they are not counterexamples to tighter mathematical bounds. No source files or numerical input arrays from upstream are republished here.

Before treating this note as an independently reviewable record submission: obtain the original Peng v1 ancillary files lawfully, compare the exact preprocessing vector and all first 768 original circle enclosures to the pinned source, validate the head certificate and its stated analytical allowance, and review the source/analytic argument above. Uyar's existing source offers a check against the original Peng ancillary data using its documented --fresh-peng option; this is a certificate-consistency check, not an independent producer rebuild. The whole theorem and physical witness have not yet been certified in Lean. Native falsIF.ai work on this campaign has included scoped finite arithmetic and interface checks, not certification of this complete public corollary; no full matched native receipt or Governor release is claimed. No public catalogue row, starred or otherwise, is requested by this branch. Human review and catalogue acceptance are separate from mathematical replay. This conditional note is not to be counted as a record in the NSF portfolio.
