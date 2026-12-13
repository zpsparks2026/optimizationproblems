# G104 addendum: second descent for the 1024/729 centered target
Zach Sparks — falsIF.ai. 2026-12-13. Scoped conditional research, not a new cycle-amplitude bound, not a Collatz proof, not a native execution receipt.

## Exact reduction

Use the centered class (1,-295,-295) in the preceding note, with A=1024, B=729, d=A-B=295=5*59, a=A+B=1753 (prime). The conic parametrization leads to coprime nonzero integers p,q and a positive integer w satisfying

w^2 = a(p^2+d q^2)^2+(2Bpq)^2
    = a(p^2-d q^2)^2+(2Apq)^2.

The equality follows by expanding and using A^2-B^2=ad. The two products of positive factors are

(w-2Bpq)(w+2Bpq)=a(p^2+d q^2)^2,
(w-2Apq)(w+2Apq)=a(p^2-d q^2)^2.

The factors are strictly positive since the sums/differences of squares on the right do not vanish (d is nonsquare). Put l=gcd(p,d)>0. For either factorization, a common odd prime divides the difference of the factors and p^2 +/- d q^2. Coprimality excludes it unless it divides d and p, or is a prime divisor of the coefficient B or A. For B the additional prime is 3, excluded because p^2+d q^2=p^2+q^2 mod 3 is a unit for a primitive pair. A has no odd prime divisor. For a prime r dividing gcd(p,d), v_r(p^2 +/- d q^2)=1; both factors are divisible by r, and the product has valuation exactly 2, so each valuation is 1. The prime a cannot divide pq, since that would give w^2 valuation 1 at a; it occurs in exactly one factor of each product with odd exponent. Choose the sign of p so a is allocated to w+2Bpq. Because A=-B mod a, it is then allocated to w-2Apq.

At 2, opposite parity gives odd factors. For odd p,q, p^2+d q^2=0 mod 8, so w has valuation 1 and both first-product factors are multiples of 4. Their difference has valuation 2 and their product has even valuation, so both valuations are even. In the second product p^2-d q^2=2 mod 8, and both factors have valuation 1. Consequently there are positive integer u,v,U,V with

w-2Bpq=l u^2, w+2Bpq=l a v^2,
w-2Apq=l' a U^2, w+2Apq=l' V^2,

where l'=l for opposite parity and l'=2l for odd p,q.

The exhaustive primitive residue charts (p,1) and (1,q) with q=0 mod r, modulo r^e, suffice by scaling a unit; w scales by its square. Test both first-factor conditions modulo 128 and then all four conditions modulo 125, including 5|p iff 5|l. The exact counts are

mod 128: l=1:0; l=5:352; l=59:352; l=295:0.
joint mod 125: (l,l')=(5,5):0; (5,10):50; (59,59):0; (59,118):50.

Thus l is 5 or 59 and l'=2l, so p,q are odd. Eliminate w and pq from the four factorizations to obtain

u^2-d v^2=4B U^2=(54U)^2,
a^2 v^2-d u^2=4B V^2=(54V)^2.

This gives a necessary rational point t=u/v>0 with t^2-d and a^2-d t^2 both positive rational squares. Parametrize the first by t=(r+d/r)/2, r=t+sqrt(t^2-d)=P/Q with P,Q positive coprime. Necessarily sqrt(d)<r<2a/sqrt(d)<205. The second square condition implies

4a^2 P^2 Q^2 - d(P^2+d Q^2)^2 is an integer square.

This is a reduction, not an exclusion of the class. In particular, a modular survivor is not a rational point.

## Reproduction and negative evidence

Run:
    python3 second_stage.py
    g++ -O3 -std=c++17 third_quartic.cpp -o third_quartic
    ./third_quartic 100000

The C++ search tests the stated necessary interval with P <= 100000 (and Q bounded by P/sqrt(d)); exact final integer-square verification, not floating-point acceptance. Output:
    N=100000 tests=266723908 allmod=11412 primitive=4737 nonnegative=4733 hits=0

The alternative isogenous curve E': Y^2=X(X+a^2)(X+d^2) arises by the usual rational 2-isogeny with kernel (0,0). The necessary t above gives a point with X=-d t^2 and squareclasses (-d,1,-d): X+d^2=-d(t^2-d), X+a^2=a^2-dt^2. The exact necessary squareclass filter on E' has counts 64 -> 24 -> 16 -> 8 -> 8 -> 8 modulo 2^11, 3^7, 5^3, 59^2, 1753; (-d,1,-d) survives. No stronger rank bound follows. Earlier exploratory factor allocation treating a composite coefficient like a prime and omitting the factor 2 in the second factorization was discarded; the final derivation is restricted to d=295 and prime a=1753.

SHA256 of local reproducible source/output:
- second_stage.py c2181bd6e61cc73452c85a06121a6035bf73c5839342bade35b4dbf184893f92
- second_stage.json 2acd3891d92786f931cda651492727cb6569efbeb73fa9dca401645cef55593a
- third_quartic.cpp 1db24afa8a9f8b74a9ffd625ce819146e2b7b088b60e90da76e64c749016be35
- third_quartic100000.txt dd9276a304ef11dbf875b79fdef1dfbd7c07fd0c4a7c880532a0804d63b63cae

Next: independently verify the rank calculation for the actual in-band curve, or construct a rational point in the specified class. Repeated scans of the same quartic are lower value than a complete descent. Rank <=1 does not mean rank=1. Neither residual Collatz period, divergent orbits, nor arbitrary-mask integrality is resolved. The main G104 nonzero-first-moment obstruction remains an independently reviewable ordinary argument; fresh native proof admission, execution and receipts are outstanding. No novelty or record claim.
