# Uniform bounded-bit rational exponential for the frozen QMC theorem

December 13, 2026 — Zach Sparks, falsIF.ai; GPT-6.2 author-side derivation and exact diagnostics. No new endpoint or claim of novelty. This is an optional conventional implementation simplification of sections 6 of the public proof at 22de7823788b3888acc16d55c0f2b505b29dbc1c and its bitmodel-compiler supplement, not a substitute for human verification or native execution.

## Uniform rational enclosure

For integer N>=2 and real t>=0, define q_N(t)=(max(0,1-t/N))^N. Then

0 <= exp(-t)-q_N(t) <= 1/N.

For t<=N/2, put u=t/N. The inequality
0 <= -log(1-u)-u = integral_0^u v/(1-v) dv <= u^2
follows from 0<=u<=1/2. Thus q_N=exp(-t-d) for 0<=d<=t^2/N, and
exp(-t)-q_N <= exp(-t)d <= 1/N.
The last step uses exp(t)>=t^2 for t>=0: the cubic lower Taylor polynomial minus t^2 is 1+t-t^2/2+t^3/6, with positive derivative (t-1)^2/2+1/2. For t>=N/2, q_N>=0 and q_N<=exp(-t) (Bernoulli base 1-u<=exp(-u) if u<=1, otherwise q_N=0). Also exp(t)>=1+t+t^2/2>=2t, so exp(-t)<=1/(2t)<=1/N. This includes t>=N and all boundaries; t=0 is exact.

## Bounded precision, no huge rational powers

For k>=1 choose N=2^k and Q=2^(2k+2). For rational t>=0, if t>=N output a=0; otherwise take integer a_0=floor(Q(1-t/N)) and a_{j+1}=floor(a_j^2/Q) for j=0,...,k-1. Return a=a_k/Q. All values lie in [0,1] after scaling. If b_j=(1-t/N)^(2^j), then 0<=b_0-a_0/Q<1/Q and

0 <= b_(j+1)-a_(j+1)/Q <= 2(b_j-a_j/Q)+1/Q.

Inductively b_j-a_j/Q <= (2^(j+1)-1)/Q. At j=k this is <1/(2N). Consequently

0 <= exp(-t)-a < 2/N

for all rational t>=0. Choosing k so 2^(1-k)<=eta gives a rational interval [a,min(1,a+2/N)] of width <=eta. Only k exact integer squarings and divisions, and a comparison and initial rational floor, are required; intermediates have O(k) bits after the initial operation. Complexity polynomial in input bit length and log(1/eta), uniformly even for t exponentially large in its bit encoding (early clip). The proof uses real analysis but the computation does not evaluate a transcendental function, high-degree Taylor series, or a rational numerator to exponential power. This is standard elementary approximation, no priority claim.

## Transfer to frozen candidate

In the existing finite Gaussian sampler use t=x^2/2 for each rational midpoint and eta=epsilon/(100 n B) (the original proof's absolute error). Every returned weight is rational in [0,1], below exp(-t), with the identical required absolute error. Thus the original normalization/TV/coupling/finite bit proof remains valid without change; table size and error budget are unchanged. Alternatively the same routine is compatible with finer tolerances in the monotone-quadrature supplement. For the circuit target a=exp(-lambda z), call this enclosure to any requested polynomial number of bits; use interval square root on 1-a^2 and outward rational bounds exactly as in the original proof. On [0,1], error in a^2 is at most twice the error in a, and square root has the usual half-Hölder modulus; requesting twice the desired bit precision plus a fixed constant suffices. The H/T reachability compiler therefore retains its original polynomial-time target oracle contract. Nothing changes the ideal scalar inequalities, 11 epsilon energy allowance or finite endpoint 62569/100000; the fallback 62319/100000 also remains unchanged.

## Diagnostics and limits

verify.cjs checks the exact power enclosure and rounding recurrence using independent rational alternating-series exponential brackets on a grid (N=2..64, t=0..16) and larger k up to 128, plus tail and exact-zero cases and three mutation controls. It does not establish the theorem by sampling; the analytic argument above is universal. Run node verify.cjs and compare RESULT.json. Executed in V8, not native falsIF.ai or independently reviewed. No full circuit execution, no actual native receipt, no new approximation ratio or upstream submission. The existing public manuscript and review request #191 remain the relevant submission route.
