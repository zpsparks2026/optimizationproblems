# Forward-only finite-prefix radius obstruction by radial transport

Zach Sparks (falsIF.ai); GPT-6.2 analytical derivation and same-agent exact checks, 20 December 2026 UTC. Scoped conventional analysis for review; not an independently verified result, a catalogue improvement, kernel/native execution or Governor release. Uses the differential matching equation in André Röhrig's [PR803](https://github.com/teorth/optimizationproblems/pull/803). Complementary to our [inverse Perron gate](https://github.com/zpsparks2026/optimizationproblems/tree/6a70321e6bc2158b776ef491a6395edb5009a65b/falsifai-research/c85a-exponent-two/prefix-perron/). No third-party source code redistributed; no novelty priority claimed.

## 1. Setting and exact polynomial tail

Let A be a nonzero normalized unital complex Banach algebra, n>=2, F(z)=sum_{k=0}^n F_k z^k, F_0=I, with central complex variable z. Set a=||ad_u||, b=||v||+||w||, and R>0. Define C=||F||_R=sum R^k||F_k||. The full polynomial defect is

 E_full=(u+zv+z^2 I)F-(z^3/n)F'-F(u+zw).

Let E be its degree <=n truncation; eta=||E||_R. Exactly E_full=E+z^(n+1) T, where

 T=(1/n)F_(n-1)+vF_n-F_n w.

The degree n+2 term cancels because 1-n/n=0. This identity holds with no commutativity or invertibility hypothesis on F(z). Since n>=2, the two relevant coefficients are nonconstant and R^(n-1)||F_(n-1)||+R^n||F_n||<=C-1, so

 ||T|| <= (C-1)R^(-n) max(R/n,b).

In particular an exact truncated identity need not be an exact full-polynomial identity; dropping T is invalid.

## 2. Backward radial evolution

For 0<s<R, write f(x)=F(x exp(i theta)). The full defect identity implies on [s,R]

 f'(x)=(n/x)f(x)+n x^(-3) exp(-2i theta) ad_u(f(x))
       +n x^(-2) exp(-i theta)(v f(x)-f(x) w)
       -n x^(-3) exp(-2i theta) E_full(x exp(i theta)).

This is a linear inhomogeneous ODE in A, with bounded continuous coefficients on [s,R]. It has the usual unique evolution (Picard series on a compact interval, also backwards). Remove the scalar n/x term by multiplying f by x^(-n); the norm of the remaining backwards evolution from x to s is bounded by Gronwall by exp(n L(s,x)), where

 L(s,x)=(a/2)(s^(-2)-x^(-2))+b(s^(-1)-x^(-1)).

Consequently the full backwards evolution has norm at most K(s,x)=(s/x)^n exp(n L(s,x)). Variation of constants and the triangle inequality give

 ||F(s exp(i theta))|| <= K(s,R) C
   + n integral_s^R K(s,x) x^(-3) (eta + x^(n+1)||T||) dx.

For every s>0 there is some theta with ||F(s exp(i theta))||>=1, since the circle average equals F_0=I, which has norm one, and the norm is continuous. No inverse of F has been used. Write

 c=1-a/s^2-b/s, gamma=log(R/s)-L(s,R).

If c>0, then log K(s,x) <= -n c log(x/s), by integrating 1/x-a/x^3-b/x^2>=c/x. Thus gamma>0, and

 n integral_s^R K(s,x)x^(-3)dx <= n/((nc+2)s^2).

For the top tail use exp(n L(s,x))<=exp(n L(s,R)), cancel x^n, and integrate x^(-2). With the exact T norm estimate, the resulting necessary inequality is

 **1 <= exp(-n gamma) [ C+(C-1)max(R,nb)(1/s-1/R) ]
            + n eta/((nc+2)s^2).** (G)

It is universal for this finite-prefix differential matching template, including nonzero truncated defects, not a universal norm-product lower bound for arbitrary commutators. In particular no inverse-radius bound or exponentially small defect is required.

## 3. Radius threshold and rational control

For fixed a,b,R with a/R^2+b/R<1, choose s strictly between the positive threshold (b+sqrt(b^2+4a))/2 and R (or any positive s<R if a=b=0). Then c,gamma>0 independently of n. If C is uniformly bounded and eta -> 0, (G) is impossible as n grows. For variable parameters, the same conclusion holds if a/R^2+b/R is uniformly <=1-delta for some delta>0, C bounded, and eta/R^2 -> 0: choose s/R uniformly sufficiently near one that c>=delta/2, and gamma>=c log(R/s)>0, with max(R,nb)(1/s-1/R)=O(n).

Concrete exact rational regime: a/R^2<=1/16 and b/R<=1/4; set s=R/2. Then c>=1/4 and L(s,R)<=11/32. From exp(x)<=1+x+x^2/(2(1-x/3)) for 0<=x<1 (use k!>=2*3^(k-2) for k>=2), exp(11/32)/2<=7673/10880<71/100. Equation (G) implies

 1 <= C [1+max(1,n/4)] (71/100)^n + 16 eta/R^2. (Q)

In particular if eta/R^2<=1/32 then C >= (100/71)^n / (2[1+max(1,n/4)]). An exact-prefix family with uniformly bounded F radius norm is therefore excluded in this regime, even if its inverse is uncontrolled or fails to exist at points of the circle. Unlike the previous inverse Perron gate, merely vanishing normalized truncated residual suffices at a radius satisfying the strict threshold. The result cannot exclude all small radii; the actual published path-balanced construction operates at a radius not covered by this hypothesis. No improvement to the catalogue exponent or exact O(log) endpoint follows.

## 4. Reproduction and review boundary

Run node check.js. Exact integer controls check the rational normalization, integral prefactor and tail cap; 2x2 noncommutative matrix coefficients over a prime field check the full residual and top-degree cancellation, including wrong derivative sign, omitted tail, and wrong top-tail sign negative controls. The numerical counts are same-agent supplementary controls, not evidence for the analytic Gronwall/variation-of-constants transfer; that transfer is proved above. No independent/kernel/native verification or Governor release claimed. The new result supplies a screening test for new radius regimes, not another NSF record. No A-eligible universal improvement this run; preserve the existing exponent-two proof and exact five-target primary certification.
