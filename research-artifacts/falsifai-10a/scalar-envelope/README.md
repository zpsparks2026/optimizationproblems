# Scalar Fourier error envelopes and precision replay — 11 December 2026

Zach Sparks, falsIF.ai; GPT-6.2 assisted. Conditional mathematical and computational supplement for the frozen candidate $K_G^{\mathbb R}<1.779706022902$. Not an accepted record, a full native/Lean receipt, or independent human review. No endpoint change or new energy/pair production. This note expands the inequalities used in the [conventional producer](../conventional/README.md), building on Peng's Appendix B (arXiv:2610.24417v1), Ren's kernel and Uyar's localized cutoff.

## 1. Scalar strip envelope

Put $a=1+r>0$, $A(z)=z+\sum_j a_j\sin(2jz)$, and write a scalar monomial as
$$f(z)=e^{-A(z)^2/a}A(z)^h\prod_{j=1}^4 A^{(j)}(z)^{o_j}.$$
For a real strip height $y\ge0$, set
$$U=\sum_j|a_j|\cosh(2jy),\quad V=y+\sum_j|a_j|\sinh(2jy),$$
and let $E$ be the product of the corresponding uniform derivative bounds with exponents $o_j$. On either boundary of the strip, $|\Re A(x\pm iy)-x|\le U$, $|\Im A(x\pm iy)|\le V$ and $|A(x\pm iy)|\le |x|+U+V$. Thus
$$|f(x\pm iy)|\le E e^{V^2/a}(|x|+d)^h e^{-(\max(0,|x|-U))^2/a},\quad d=U+V.$$
For $0\le x\le d$ discard the last exponential; for $x\ge d$ substitute $t=x-U\ge0$ and extend to zero. With $K=U+d$, the normalized strip integral is at most
$$C_y=\frac{Ee^{V^2/a}}{\pi}\left[\frac{K_1^{h+1}-d^{h+1}}{h+1}+\sum_{j=0}^h {h\choose j}K^{h-j}M_j\right],$$
where $K_1=2d$ and $M_j=\int_0^\infty t^j e^{-t^2/a}\,dt$.

**A necessary clarification of the integration split:** the actual source uses $K=U+d$ for both polynomial terms, rather than $2d$ in the first term. This is valid by taking the split at $x=U$, not at $x=d$. On $0\le x\le U$ the first integral is exactly $((U+d)^{h+1}-d^{h+1})/(h+1)$, and on $x\ge U$ the substitution $t=x-U$ begins exactly at zero. This yields precisely the source formula
$$C_y=\frac{Ee^{V^2/a}}{\pi}\left[\frac{K^{h+1}-d^{h+1}}{h+1}+\sum_{j=0}^h {h\choose j}K^{h-j}M_j\right].$$
The split at $U$ is the proof used here. The moments satisfy $M_0=\sqrt{\pi a}/2$, $M_1=a/2$, $M_j=a(j-1)M_{j-2}/2$. At $y=0$ this gives $C_0$. The normalization is $1/(2\pi)$ in the Fourier transform; the factor $1/\pi$ comes from the two symmetric half-lines. The proof does not assume that a finite collection of sampled strip values bounds the strip.

## 2. Spatial and frequency errors

For real $x\ge Y=31$ the envelope $(x+U)^h\exp(-(x-U)^2/a)$ is decreasing if $x^2\ge U^2+ah/2$; this follows by differentiating its logarithm. The exact source checks that condition. Set $R=Y-U>0$. The omitted scalar grid is bounded by the integral from $Y$ using the usual preceding-rectangle comparison. Substitution $t=x-U$ gives the source's binomial expansion in powers of $2U$ and incomplete moments
$$J_0\le \frac a{2R}e^{-R^2/a},\quad J_1=\frac a2 e^{-R^2/a},\quad J_j=\frac a2R^{j-1}e^{-R^2/a}+\frac{a(j-1)}2J_{j-2}.$$
The first inequality follows from $1\le t/R$ for $t\ge R$; the recurrence follows by integration by parts. Here $U$ is evaluated at $y=0$. Multiplication by $E/\pi$ gives the scalar spatial error in the source.

For the scalar Fourier transform $\widehat f(\xi)=(2\pi)^{-1}\int f(x)e^{-i\xi x}\,dx$, shifting to the appropriate strip boundary gives $|\widehat f(\xi)|\le C_y e^{-y|\xi|}$. The vertical contours vanish because of Gaussian decay uniformly in the fixed strip. Poisson summation at mesh $\eta=1/256$ applied to the integrand $f(x)e^{-i\xi x}$ bounds the infinite trapezoidal error, with the same Fourier normalization, by $2C_y e^{|\xi|y}/(e^{2\pi y/\eta}-1)$. Restricting to $|\xi|\le N\Delta$ produces the source scalar-strip factor. Outside the retained $N=2037$ frequencies the lattice sum is bounded by the exact geometric series
$$2\Delta C_y\frac{e^{-y(N+1)\Delta}}{1-e^{-y\Delta}},\qquad \Delta=\pi/32.$$
Each local transform is bounded in modulus by its real-axis derivative product bound $W_i$. Local strip and spatial errors follow in exactly the same way: the normalized Gaussian contributes $e^{y^2/2}$ upon contour shift, the phase contributes $e^{|\xi|B_{\rm im}}$ and the derivative product contributes $W_y$. The two-sided omitted local grid starts beyond 14 and is bounded by $2e^{-14^2/2}/(14\sqrt{2\pi})$ times $W_i$.

## 3. Poisson translate envelope, with the exact source constants

For $S=\sum_{i=1}^4 B(X_i)$ with independent standard normal $X_i$, write $S=G+\epsilon$ where $G=\ell\sum_i X_i$ is centered normal with variance $s=4\ell^2$ and $|\epsilon|\le4\sum_j|b_j|$. Independence of $G$ and $\epsilon$ is not required. For period $L=64$ put $D=4\sum|b_j|+\sum|a_j|$. Then $|A(S+mL)-(G+mL)|\le D$. For any real $t$,
$$(\max(0,|t|-D))^2\ge t^2/2-D^2.$$
When $|t|\le D$ the right side is nonpositive; otherwise subtract the right side from $(|t|-D)^2$ to obtain $(|t|-2D)^2/2$. Hence
$$|A(S+mL)|^h e^{-A(S+mL)^2/a}\le (|G+mL|+D)^h e^{D^2/a-(G+mL)^2/(2a)}.$$
Complete the Gaussian square. For $c=a/(a+s)$, $\tau=\sqrt{sc}$, $\kappa=1/(2(a+s))$, and $Z\sim N(0,1)$, the expectation of the right side is bounded by
$$e^{D^2/a}\sqrt c\,e^{-\kappa m^2L^2} P(|m|),\quad
P(t)=\sum_{j=0}^h{h\choose j}(D+ctL)^{h-j}\tau^j\mathbb E|Z|^j.$$
The derivative factor of $f$ is bounded by $E$ on the real axis, and the local factors by $\prod W_i$. Absolute normal moments use $\mu_0=1$, $\mu_1=\sqrt{2/\pi}$, $\mu_j=(j-1)\mu_{j-2}$. Because $P(t)$ is a polynomial in $t$ with nonnegative coefficients of degree at most $h$, $P(m+1)\le 2^hP(m)$ for integer $m\ge1$. The Gaussian factor decreases by at least $e^{-3\kappa L^2}$ per step. The source verifies $\rho=2^h e^{-3\kappa L^2}<1$; summing both signs yields
$$\frac{2E\sqrt c\, e^{D^2/a-\kappa L^2}P(1)}{1-\rho}\prod W_i.$$
This is exactly the source translate majorant. No factor $1/(2\pi)$ is missing: with the stated Fourier convention the lattice inversion identity is $\Delta\sum_n\widehat f(n\Delta)e^{in\Delta S}=\sum_m f(S+mL)$. The normalization of the Fourier transform cancels in Poisson inversion. Absolute convergence follows from the strip decay in frequency and the translate estimate in space.

## 4. Outward computation and new actual source replay

For the positive reduced exponential argument $0\le u\le1/4$, the tail after degree 64 is at most $2(1/4)^{65}/65!$ by comparison with a geometric series of ratio less than $1/2$. The source checks $2\cdot2^{b}\le 4^{65}65!$ before using a one-unit outward tail at precision $b$. Halving uses floor/ceil and repeated positive interval squaring reverses the range reduction; negative arguments use reciprocals. The Machin pi series uses alternating-series brackets; square roots use integer square-root floor and ceil. Thus these primitives enclose their real arguments, separately from the observed numerical precision comparison.

The exact pinned original evaluator was actually executed in JavaScript at 400 and 416 bits, not merely inspected. All 70 row identities and each of the four stored upper endpoints per row (total, spatial, frequency, translate) were compared by integer cross multiplication to the archived 384-bit values. All 560 comparisons passed; the worst energy allowance remains approximately $2.6460464242760842\times10^{-17}$ at radius .89 and order $(0,4)$. The original production pad is $10^{-16}$. Six controls reject understated bounds, duplicate/missing rows, wrong term counts and a precision beyond the supported Taylor degree. See RESULTS.json for the full 416-bit rows and exact margins.

Run from this directory, using Node 18+:

```sh
node precision-audit.cjs ../conventional
```

The pure audit function was executed directly on GitHub-connector-fetched bytes with the two immutable input blob IDs matched. The new filesystem wrapper was not executed locally (raw GitHub DNS unavailable). This is a second-precision replay of the same analytical evaluator, not an independent implementation of the whole energy producer. No original Peng ancillary data are redistributed. The earlier 70 numerical energy intervals and exhaustive pair evidence are retained unchanged. The missing actual human contributor review, qualified native full-project compiler feedback, and complete upstream witness/replay assurance remain distinct; no starred catalogue submission or NSF record is claimed.
