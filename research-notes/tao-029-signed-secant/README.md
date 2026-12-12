# Signed-skew secant bounds for the 5D quartet spectral relaxation

Zach Sparks — falsIF.ai. 2026-12-12. GPT-6.2 derived the application and exact polynomial replay. Native verification and independent external review pending. Supplementary solver mathematics, not a kissing-number record or novelty claim.

Let H be a real symmetric trace-zero 5 by 5 matrix, Q=tr(H^2), R=tr(H^3), T=tr(H^4). Sharma and Bhandari, *Skewness, kurtosis and Newton's inequality*, Rocky Mountain J. Math. 45 (2015), 1639–1643, DOI 10.1216/RMJ-2015-45-5-1639, Theorem 1.2, already implies 6QT <= 3Q^3+2R^2. We independently derive a small integer certificate here, not claiming discovery of their bound.

Order the eigenvalues; successive gaps divided by five are a,b,c,d >=0. By replacing H by -H if needed, assume a>=d (this reverses the gaps and leaves the polynomial invariant). Write a=d+e, e>=0. The eigenvalues are x_i=sum_j (5*1_{j<i}-(4-j))*g_j, g=(d+e,b,c,d). Expanding 3Q^3+2R^2-6QT-3750 d^4(e-c)^2 gives 75 strictly positive integer coefficients on monomials in (e,b,c,d). Their smallest value is 7500. The standalone replay constructs this polynomial exactly; no external code or data, no floating arithmetic. Hence the upper bound is valid on the entire orthant. The positive pure b^6,c^6 and e^2 d^4 terms imply b=c=0 and ed=0 at equality, and substitution proves the converse. Up to scaling and reversal equality spectra are (-4,1,1,1,1) and (-1,0,0,0,1). The zero case is included.

## Quartet-compatible signed branches

Use the inherited independently derived lower gap 4QT+2R^2>=Q^3 (proof: https://github.com/zpsparks2026/optimizationproblems/blob/e0db8ec16a6ebb8f6de674e40e3db9af0e4dcd54/research-notes/tao-029-joint-spectral-gap/README.md). For any real l<=h impose the branch lQ<=R<=hQ. Let D=(l+h)R-lhQ. Then QD-R^2=(R-lQ)(hQ-R)>=0. If Q>0, combine both inequalities and divide by Q to obtain the simultaneous affine quartet conditions
  T - Q^2/4 + D/2 >= 0;
  Q^2/2 + D/3 - T >= 0.
If Q=0 then H=0 and both hold as equalities. These are polynomials in Q,R,T,Q^2 with rational coefficients for rational l,h, so can use the existing quartet lift unchanged; add them as nonnegative directions together with R-lQ>=0 and hQ-R>=0 on this branch. No six-point hierarchy needed for these necessary conditions. For a complete partition, include all signed bins, with endpoints covering the entire known skew range; do not discard outside bins.

Moreover 0<=D-R^2/Q<=(h-l)^2 Q/4 for Q>0, by completing the square. Thus secant error in the upper bound is <=(h-l)^2 Q/12 and in the lower bound <=(h-l)^2 Q/8; halves of a bin reduce these errors fourfold. This is an exact convergence guarantee, not a measured solver speedup. For l=-1/4,h=1/4, Q>=4, the upper ceiling Q^2/2+Q/48 improves the inherited 13Q^2/20 by at least 139/60 (the difference is increasing for Q>=4). The lower bound is the previous near-zero-skew bound. For a one-sided bin [0,h], the new upper ceiling uses hR/3 instead of h^2 Q/3, which is no weaker.

At the pseudo-spectrum (Q,R,T)=(4,0,9), the inherited centered and rank PSD blocks are diagonal with nonnegative entries; skew PSD also holds, quartic interval and prior joint lower gap hold, but T<=8+1/12 fails on [-1/4,1/4]. This is a scalar relaxation counterexample, not a realized code. No actual global solver infeasibility is asserted.

## Reproduce and scope

Run node replay.js. It constructs the exact upper gap residual independently and checks the polynomial equality and positivity, integer grid equality cases, negative controls for a stronger false coefficient, and secant algebra. All integer grid checks are supplementary, not the proof of the universal bound. The private pinned quartet implementation was reviewed at commit 34afb67a658866248c1af7e5e46c1fb3fb8d9706; no private or third-party source is redistributed. The public 5D problem catalogue remains 40–44 (https://teorth.github.io/optimizationproblems/constants/29a.html), with Tomar's 2026-10-27 preprint reporting <=43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/). This note establishes no new unrestricted bound. No native receipt, Governor release or external independent review is claimed.
