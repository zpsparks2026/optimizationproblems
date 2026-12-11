# G077 — all-period height-scoped corollary (conventional candidate)
11 December 2026. Zach Sparks, falsIF.ai; GPT-6.2 assisted. Depends only on G077 and its inherited G075 directed Farey certificate, not on the external companion or Chudnovsky. No independent native receipt or world record claim.

Assume a least-period positive shortcut cycle with X>=2^68, Y/X<=97/20, m odd departures and k total halvings. G077 finite theorem forces m>=2^32768. Its section 1 gives gcd(m,k)=1, X0<(97/90)m/Lambda, and the lifted signal local diameter <=X0*delta+m. The physical mark-pair inequality of section 3 holds for every period when cells distinguish strings; the finite Farey certificate is not needed for the following tail.

Put j=floor(log2 m)>=32768. Suppose Lambda>=m^(-7/5). Then X0<(97/90)m^(12/5). Take L=ceil((12/19)*(12(j+1)/5+2)), N=L+1. Since 3^12>2^19, 3^L>4m^(12/5). Even the global lifted diameter (delta<=1) is <(97/90+1)m^(12/5)<2*3^L. Thus identical mark strings in a common-clock cell force identical ranks. All physical mark-pair constraints hold as in G077. Its weighted count gives
  log2 m < log2(2N)+(1626/2500)N+109/2500+N/m.
Here N<(144/95)j+5<=2j, and 2500N<2^j for every j>=32768 by checking the base and monotonicity of 2^j/j. Also log2(2N)<=log2(4j)<=j/1024: if 2^h<=j<2^(h+1), h>=15, then log2(4j)<h+3<=2^h/1024, true at h=15 and preserved by doubling. Hence
  log2 m < j/1024+(1626/2500)((144/95)j+5)+110/2500 < j.
The final affine inequality is strict at j=32768, and its left slope is less than 1, both by integer checks below. This contradicts m>=2^j. Therefore for ANY qualifying large-period cycle 0<Lambda<m^(-7/5). This is a single-cycle necessary condition, not a finiteness assumption. The positive reduced k/m is a continued-fraction convergent by Legendre: |k/m-gamma|<(3/2)m^(-12/5)<1/(2m^2). Its next denominator Qnext satisfies Qnext>ln2/Lambda-m > m^(7/5)/2 (since m^(2/5)>6), by the usual complete-quotient lower bound. No irrationality-exponent hypothesis imported.

The physical product also gives Lambda>m/(3O+1)=m/(2Y)>=m/(2AX), A=97/20, since ln(1+t)>t/(1+t) for t>0. Thus X>m^(12/5)/(2A)>2^78639. For the last strict inequality use 12*32768-5*78639=21 and 97^5<10^5*2^21. Combining with the finite G077 theorem, every hypothetical nontrivial positive ordinary Collatz cycle of amplitude at most 97/10 must have minimum >2^78639, using Bařina's published convergence floor. The previous G076/G075 height corollary 2^101577 at smaller amplitude 221/25 remains separate and not superseded. Neither excludes large-amplitude cycles or divergent orbits; no verification frontier or universal amplitude record. No current matching catalogue slot; scope clearly labelled.

Exact scalar checks (JS BigInt, all true; the mathematical argument supplies the universal transfer):
```js
const J=32768n;
const checks={
 log3_lower:3n**12n>2n**19n,
 N_bound:144n+120n+190n<475n,
 N_le_2j:144n*J+475n<190n*J,
 count_rounding:5000n*J<2n**J,
 dyadic_log:18n<=2n**15n/1024n,
 entropy_margin:(1024n*2500n*95n)*J >
  2500n*95n*J+1626n*1024n*(144n*J+475n)+110n*1024n*95n,
 entropy_slope:2500n*95n*1024n>2500n*95n+1626n*1024n*144n,
 height_floor:12n*J-5n*78639n===21n,
 height_constant:97n**5n<10n**5n*2n**21n,
 cf_next:(2n**J)**2n>6n**5n
};
if(!Object.values(checks).every(Boolean))throw Error("scalar control");
console.log(checks);
```
This is a local source-level deduction. Full G077 proof and actual source-identical native validation remain the essential independent admission obligation; no new dispatch.
