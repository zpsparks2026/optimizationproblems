# G103 — exact denominator recovery by three positive rank filters

Zach Sparks · falsIF.ai · GPT-6.2-assisted source-level mathematics and same-actor local exact arithmetic · December 13, 2026.

**Scoped research note under publication policy v1.3 C. Not a new cycle-amplitude record, a proof of the Collatz conjecture, native certification, independent review, or Governor release.** The theorem gives a necessary-and-sufficient global three-scalar test for integrality of a supplied binary rank lift. It neither solves the arbitrary-mask feasibility problem nor claims that an exceptional clock exists.

## 1. Model and denominator recovery

Let m,k be coprime positive integers, m>=2^20, 1584/1000<=k/m<=1585/1000, Lambda=k ln 2-m ln 3>0. Set h=2m-k, rho(i)=(i+h) mod m, d_i=(k+rho(i)-i)/m in {1,2}, R=2^k-3^m. Take f_i=1+e_i where e is binary supported on ranks 1..B, B<=floor(435618001m/10^9). The unique rational periodic lift is
    2^d_i y_rho(i)=3y_i+f_i.
All deductions are within this rank model. Transfer of every outstanding physical cycle to the model is not independently certified here.

Let T be the backward rank shift with (Tv)_0=2v_(m-1), (Tv)_i=v_(i-1) for i>0. Thus T^m=2I and T^k y=3y+f. Every polynomial in T commutes with the recurrence. For signed integer forcing q, the rational solution g has a common reduced denominator dividing R: iteration through m edges yields Rg_i as an integer, and the recurrence preserves each reduced denominator because R is coprime to 6. Put w=2^u 3^v mod R for um+vk=1, so w^m=2, w^k=3, with negative powers units. If F(X)=sum_i f_i X^i, the rank-zero return numerator is congruent to 3^(m-1)F(w) modulo R: the accumulated exponent S_t obeys mS_t-kt=rho^t(0), and w^(rho^t(0))=2^S_t/3^t. The rank-zero denominator is delta=R/gcd(R,F(w)). A filtered state Q(T)y therefore has denominator delta/gcd(delta,Q(w)): the forcing is Q(T)f and evaluation at w respects reduction modulo X^m-2. This also proves the formula for every rank.

Define the G102 polynomials
    P(X)=(X^27-1)^2, S(X)=X^3(X^16-1)(X^32-1),
    K(X)=512P(X)-729S(X)=(X-1)^4 H(X).
The quotient H is degree 50 with 51 positive integer coefficients and H(1)=2768256. Let r=6k-9m and Q_a(X)=P(X^a)-X^r S(X^a) for a=1,2,3. Since 512 w^r=729 (mod R), 512 Q_a(w)=K(w^a) (mod R).

**Theorem A (joint denominator recovery).** The least common multiple of the three reduced denominators of g_a=Q_a(T)y is exactly delta. In particular the original lift is integral iff all three filtered lifts are integral.

Proof: if a prime p|R divides all Q_a(w), then p is coprime to 6. For a=1,2,3, w^a-1 cannot be zero modulo p, since that would imply both 2^a-1=0 and 3^a-1=0 modulo p, whereas their gcd is 1. Therefore H(w), H(w^2), H(w^3) would all vanish modulo p. The exact fixed-degree Sylvester determinants satisfy
    gcd(|Res(H(X),H(X^2))|,|Res(H(X),H(X^3))|)=2^422 3^274 89^2.
These integer identities can be verified from scratch with audit.py, which reconstructs H and uses fraction-free Bareiss elimination, with all divisions checked exact. A common root forces a zero determinant modulo p, so p=89. But evaluating H at all 89 elements of F89 gives exactly the root 1, impossible because w^m=2. Thus gcd(R,Q_1(w),Q_2(w),Q_3(w))=1. For each prime power in delta, at least one Q_a(w) is a unit at that prime, so the corresponding filtered denominator retains the full power. This proves the lcm identity, including composite R and arbitrary prime powers. No factorization of R is needed.

A two-dilation shortcut was not established. The first resultant has additional odd factors and an unresolved composite cofactor; checking only small factors is insufficient. The triple gcd removes the need to factor either determinant, beyond the displayed elementary gcd.

## 2. All-mask positivity and a global mass bound

Write lambda=2^(1/m) and W(v)=sum_i lambda^i v_i. Then W(Tv)=lambda W(v), and
    W(y)=W(f)/(3(exp(Lambda/m)-1)) < 4m^2/(3 Lambda).
For each of the three dilations, all taps have degree <=r+162<m-B. Consequently shifted f has values in {1,2}; a wrapped value is twice an unmarked 1. The forcing P(T^a)f is supported in [0,B+54a], and T^r S(T^a)f in [r,r+B+51a]. These intervals are disjoint because r>=.504m>B+162 and r+B+153<m. Each filter has positive and negative coefficient mass 2, and the constant parts cancel off its indicated support. Therefore |q_{a,i}|<=2 at all ranks for every mask, where q_a=Q_a(T)f.

For any nonzero integral filtered state with |q_i|<=2, a positive state stays positive and a negative state stays negative under the recurrence. The rank clock is a single cycle, so one nonzero state fixes the strict sign of all states. In particular if W(g)>0 then g_i>=1 for all i. The eigenvalue Q_a(lambda) is nonzero by Eisenstein since Q_a is a nonzero polynomial of degree<m.

For clarity the necessary rate bound of G102 can be recovered here. The operator (T-I)^2 has forcing bounded by 2 and positive eigenvalue, hence an integral original lift implies 3 Lambda/m <= (lambda-1)^2 W(f)/W(1)<=2/m^2, using lambda-1<=1/m. Thus Lambda<1. Also for a<=3,
    0 < K(lambda^a)/512 < 1300 a^4/m^4,
    (729/512)S(lambda^a)<360 a^2/m^2.
Indeed lambda^a-1<(7/10)a/m by convexity and 1007^100>2*1000^100; lambda^(50a)<=1/(1-35a/m) by binomial/geometric comparison. The exact H(1)/512=21627/4 gives the first bound; the second uses (lambda^a-1)^2 times 729 lambda^(49a). Moreover lambda^r=(729/512)exp(6Lambda/m), and exp(6Lambda/m)-1<7Lambda/m for Lambda<1. Hence |Q_1(lambda)|<1300/m^4+2520 Lambda/m^3. From the binary support, W(f)/W(1)<=1+lambda^(B+1)-lambda<34/25; e.g. lambda^(B+1)<=exp(.7(B+1)/m)<exp(.306)<34/25 by the exponential series. Sign rigidity implies
    3 Lambda/m <= |Q_1(lambda)| W(f)/W(1).
If Lambda>=590/m^3 then dividing yields 1 < (34/25)*1300/(3*590)+(34/25)*2520/(3m^2)<1, impossible. So an integral original lift requires Lambda<590/m^3.

Now restrict to that remaining rate, whether or not the rational lift is integral. For a<=3, lambda^a-1>=2a/(3m) using ln 2>2/3 and exp(x)>=1+x. Since H has positive coefficients,
    K(lambda^a)/512 >=1068 a^4/m^4.
The subtracted drift is <2520 a^2 Lambda/m^3 <2520*590 a^2/m^6, strictly smaller than that lower bound. Consequently
    0<Q_a(lambda)<1300 a^4/m^4
and W(g_a)<1800 a^4/(Lambda m^2).
If g_a is integral then sign rigidity makes it strictly positive and its unweighted mass sum_i g_{a,i} is at most W(g_a). This upper mass bound needs no external logarithmic theorem if Lambda itself is available; an exact supplied lower enclosure L0<=Lambda may be used instead.

## 3. A one-modulus global scalar test

The following general lemma works for the primitive clock d_i in {1,2}, signed integer forcing q with |q_i|<=F0 and R nonzero coprime to 6. Let C>=0 be an integer cap, N=3^L>4C+F0. Construct residues t_i in [0,N-1] by iterating
    t_rho(i) = 2^(-d_i)(3t_i+q_i) mod N.
Here the inverse is in Z/NZ. Starting at any rank with seed zero, L warm-up edges erase the initial seed, since the multiplier contains 3^L. A further full m-edge traverse gives the residue of the unique rational lift at every rank (its denominator is prime to 3), with the correct closing residue. Then
    sum_i t_i <= C
is equivalent to the rational lift being an integer vector of nonnegative entries and total mass <=C.

Necessity: nonnegative entries with total <=C<N are their own least residues. Sufficiency: if the sum passes, each t_i<=C and each edge error E_i=2^d_i t_rho(i)-3t_i-q_i is divisible by N. Its magnitude is at most max(4t_rho(i),3t_i)+F0<=4C+F0<N. Thus every E_i=0; uniqueness of the rational periodic lift gives the result. This is a single global mass condition, not isolated local feasibility or a sampled window check.

**Theorem B (three ternary mass certificates).** For the stated rank model, first reject Lambda>=590/m^3 by section 2. Otherwise choose any rigorously established 0<L0<=Lambda and set C_a=ceil(1800 a^4/(L0 m^2)), N_a=3^(L_a)>4C_a+2. Compute the least ternary residues of q_a=Q_a(T)f for a=1,2,3 using L_a warm-up edges and one full primitive cycle. Then y is integral iff all three scalar sums obey sum_i t_{a,i}<=C_a. Necessity follows from section 2; sufficiency from the lemma and Theorem A. No forward dyadic CRT check is required and no R-sized integer is needed by this verifier. The three rolling accumulators use O(max L_a + log m) bits excluding the input and exact scalar cap generation; O(m+max L_a) modular updates per filter. Only constant shifts/taps are needed to evaluate each q_a from a supplied mask. A running sum can reject immediately on exceeding its cap. This is not an algorithm for finding or excluding all masks at astronomical m.

## 4. Reproduction and negative evidence

Run python3 audit.py with the standard library only and compare with audit.json. The exact Sylvester determinants were first obtained via SymPy and then reproduced by a separate fraction-free integer implementation, including 1,113,775 and 2,646,700 checked exact divisions. The script checks all 89 root residues; 23,206 exact modular-residue comparisons, 21,342 affine filtered recurrence edges, 1,026 global scalar-test decisions, 930 filter denominator transfers, 310 triple denominator comparisons, and 189 all-mask geometry extrema. It retains 84 positive over-cap and 12 negative-state rejection controls, and 926 nonintegral filter rejections. The first toy test run stopped because (12,19) and (53,84) have the wrong sign of R for the intended positive-clock suite; they were replaced by (12,23) and (53,85), without changing the theorem or determinant computation. The toy clocks can have overlapping supports; the uniform disjoint geometry is established by the proof, with separate finite extrema controls. These are same-actor local controls, not independent external verification. No giant-clock computation is implied.

## 5. Prior art and precise limits

This combines [G095 denominator evaluation](../falsifai-collatz-g095), [G098 sign rigidity](../falsifai-collatz-g098), [G100 all-state compatibility](../falsifai-collatz-g100) and [G102 disjoint fourth-order filter](../falsifai-collatz-g102). The twisted shift, signed filtering and eigenfunctional also have antecedents in Cassian Mahler, rStation paper 309 (7 Dec 2026), and Woods-directed [aiXiv:2612.00005v1](https://aixiv.online/abs/2612.00005); the general rational-cycle denominator mechanism is classical (Lagarias, Acta Arith. 56 (1990), DOI 10.4064/aa-56-1-33-53). No first-discovery or exhaustive literature claim; no third-party code/data redistributed.

The exact triple denominator identity and nonnegative mass criterion are scoped global constraints. They neither bound the minimum possible residue mass over all binary masks nor remove an exceptional period; the two reported exceptional periods and divergence remain unresolved. The published catalogue has no matching current amplitude slot, and no new comparable amplitude endpoint is claimed. Native admission and substantive evaluation of the full theorem, not just a determinant identity, remain outstanding. No Governor release, qualifying record or catalogue submission is claimed.
