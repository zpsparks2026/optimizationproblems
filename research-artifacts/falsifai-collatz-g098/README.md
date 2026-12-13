# G098 — exact rank convexity and linear signed-boundary density

Zach Sparks · falsIF.ai · GPT-6.2-assisted conventional mathematical deduction and local exact controls · December 13, 2026.

**Scoped research note under publication policy v1.3 C. No new all-period amplitude endpoint, catalogue record, Collatz solution, native admission, Governor release, or independent review.** The main new proof replaces the approximate gap-multiplicity estimate in G084 by exact strict order for integral binary lifts. All hypotheses are explicit.

## 1. Rank clock and sign lemma

Let m>=2 and k be positive coprime integers with 3m/2<k<2m and R=2^k-3^m>1. Let Lambda=k ln 2-m ln 3>0, rho(i)=(i-k) mod m, d_i=(k+rho(i)-i)/m in {1,2}. R is odd and coprime to 3. Put w=2^u 3^v mod R for um+vk=1, so w^m=2, w^k=3. For an integer forcing vector f indexed by ranks 0..m-1, the affine recurrence 2^d_i y_rho(i)=3y_i+f_i has a unique rational periodic solution. Its rank-zero numerator over R is U=sum_(t=0)^(m-1) 3^(m-1-t)2^S_t f_(rho^t(0)), S_t=(kt+rho^t(0))/m. Thus U=3^(m-1)F(w) mod R for F(X)=sum_i f_i X^i. Each rotated numerator has the same denominator R before reduction. If F(w)=0 mod R, the solution is integral: the first state is integral, each next state has a denominator dividing both a power of two and R. Conversely an integral solution requires that congruence.

**Sign lemma.** If f is nonzero and every |f_i|<=2, an integral periodic solution has one strict sign at all ranks. Indeed a positive integer y_i gives 3y_i+f_i>=1, hence the successor is positive. A negative integer y_i gives a negative successor. A nonzero state therefore fixes the sign along the whole primitive cycle. If every state is zero then f is zero. This also gives a non-norm exclusion test for any bounded-coefficient polynomial multiple of a putative integer-cancelling polynomial: mixed signs (or any zero) in its nonzero-forcing rational return states imply nonintegrality. Bound 2 is essential for the stated general lemma: the exact toy counterexample at m=5,k=8 with forcing (1,3,-3,2,-2) has integral rank states (1,-1,1,0,0).

## 2. Exact convexity of the integral binary lift

Define T by (Ty)_0=2y_(m-1), (Ty)_i=y_(i-1) otherwise, and D=T-I. T commutes with the cyclic affine equation when applied to both state and forcing: write tau(i)=(i-1) mod m, c_i=1 for i=0 and 0 otherwise. Then tau commutes with rho and d_tau(i)=d_i+c_rho(i)-c_i. Consequently 2^d_i (Ty)_rho(i)=2^c_i(3y_tau(i)+f_tau(i))=3(Ty)_i+(Tf)_i. Subtract the original equation; D also commutes.

Assume the lift is integral and f_i=1+e_i, where every e_i is binary and e_0=e_(m-1)=0. This is the rank lift of G082/G095; actual Collatz-cycle interpretation also requires the physical valuation and rank reduction in those sources. Since f is positive, the unique periodic solution y is positive (return numerators have positive terms).

Put z=D y, p=D f. Then p_0=1, p_i=e_(i-1)-e_i otherwise. Thus p is nonzero, |p_i|<=1, and z is integral. By the sign lemma z has one strict sign. Its sum is y_(m-1)>0, so every z_i>0. Next q=D p is nonzero, since q_0=2p_(m-1)-1=+/-1; all |q_i|<=2. The integral solution D z has sum z_(m-1)>0 and therefore every (D z)_i>0. In particular
    y_0>y_1>...>y_(m-1)>0,    y_0<2 y_(m-1),
    z_0>z_1>...>z_(m-1)>0,    z_0<2 z_(m-1).
These are exact inequalities, not geometric-approximation or asymptotic statements. Since z is integral, z_0>=z_(m-1)+m-1 and 2z_(m-1)>=z_0+1. Hence z_(m-1)>=m and y_(m-1)=sum_i z_i>=m(3m-1)/2. Moreover z_i is odd exactly when p_i is nonzero by its recurrence. All z_i are distinct and have ratio <2, so distinct odd gaps cannot share the same core after removing powers of 3. In particular the number of distinct odd cores is exactly s=|supp(p)|=1+2r, where r is the number of nonempty contiguous one-runs in e.

An independent height bound needs no G078 geometric-error estimate. Set v_i=2^(i/m)y_i and A=exp(-Lambda/m)<1. Its recurrence is v_rho(i)=A(v_i+2^(i/m) f_i/3). The maximum v obeys max(v)<4A/[3(1-A)]<=4m/(3Lambda). Thus y_(m-1)<(2m/(3Lambda))*2^(1/m). Since max z<2 min z<=2 y_(m-1)/m, we obtain
    max z < (4/(3Lambda))*2^(1/m) < 2/Lambda
for m>=2 (sqrt(2)<3/2). Consequently Lambda<2/m. This improves the multiplicity bound to exactly one without requiring G078 or a small-Lambda assumption. Higher differences are NOT automatically sign-definite; the forcing bound can exceed 2.

## 3. Linear density with the exact injectivity, not independence

Assume in addition J=log2 m>=32768 and the explicit separation Lambda>(2m)^(-14). Use L=ceil(log_3(2/Lambda))>=1. Two terminal ranks with identical preceding L clock and signed forcing symbols for z have terminal difference divisible by 3^L by iterating their common affine recurrence and cancelling the coprime power of two. Their absolute difference is <2/Lambda<=3^L, so the terminal values coincide. Section 2 gives distinctness, hence identical ranks. The number C of possible clock words is at most L+1: the wrap indicator d has cuts at 0 and rho^(-1)(0); after translating these by L consecutive temporal shifts the cut set is contained in L+1 points of one rank circle orbit. Half-open intervals handle the cuts exactly, including if L>=m.

Use the deterministic AM-GM weighted signature method of G084, now with multiplicity exactly one. For q in (0,2/3), give a possible word with n nonzero signed symbols weight (1/C)(1-q)^(L-n)(q/2)^n. All possible weights sum to one; actual signatures are distinct, so their sum is at most one. Each of the L positions visits each rank once across the m signatures. Therefore with p=s/m,
    J <= log2 C + L[-(1-p)log2(1-q)-p log2(q/2)].
If p<=q, the bracket is at most h2(q)+q, since its slope in p is log2(2(1-q)/q)>0.

Take q=1/78. Using 78^3<2^19, ln2>69/100, and -(1-q)ln(1-q)<=q gives h2(q)+q<606/(69*78)<1/8. Write a=-log2(Lambda)/J. Then a<14(1+1/J), L<(12/19)aJ+2<(168/19)(J+1)+2, using 3^12>2^19. Hence C<18J at the given floor. The coefficient of J on the upper side is <101808/102258, and constant overhead <2. For t=floor(log2 J)>=15, log2(18J)<t+6, while (450/102258)2^t>t+8 by direct base check and doubling induction. Contradiction. Thus **s>m/78, and the number of distinct odd 3-free cores is >2^32761** at the stated floor. No existence claim, and no claim that this density contradicts the available rank eligibility.

Two explicit variants:
- If the stronger separation Lambda>(2m)^(-133/10) is qualified, as quoted for the relevant cycle scope by G084 from Simons–de Weger Lemma 12, choose q=1/73. Then h2(q)+q<2984/(345*73)<1/8 by 73^5<2^31, L<(42/5)(J+1)+2, and the coefficient is 125328/125925 with margin 597/125925. Same proof gives s>m/73.
- If Lambda>=m^(-2) (a<=2), choose q=1/7. Use h2(q)+q<376/483<1 and L<(24/19)J+2; coefficient 9024/9177, margin 153/9177. Same proof gives s>m/7. This replaces G084's m/14 under its near-critical branch, with explicitly stated integrality/lift/clock and rate assumptions.
For each margin the base test margin*2^15>23 proves all t>=15 by doubling. The original G084 uses approximate gap multiplicities and its stronger cycle-scope assumptions; the present result uses exact ordering and an independent height bound.

## 4. Complementary temporal-support denominator theorem

For any nonzero F of degree <m with coefficients in {-1,0,1}, let s be its number of nonzero coefficients and G the largest cyclic distance between successive occupied ranks **in temporal order** rho (a single support point has G=m). Rotate the start to the occupied rank i0 immediately after that gap. All support is in times 0..L=m-G; rank i_t=rho^t(i0) and S_t=(kt+i_t-i0)/m are integers, with S_0=0 and S_(t+1)-S_t=d_(i_t)>=1.

The integer
    N=sum_(t=0)^L f_(i_t) 2^S_t 3^(L-t)
is odd and nonzero, because its first summand is odd and all later summands even. It satisfies N=3^L w^(-i0)F(w) mod R; all scalar factors are units. Since S_t<kt/m+1 and 3<2^(k/m), |N|<2s*2^(kL/m). Also if Lambda>(2m)^(-14), R=2^k(1-exp(-Lambda))>2^k/[2(2m)^14] by exp(x)>=1+x, monotonicity, and (2m)^(-14)<1. Hence
    R/gcd(R,F(w)) > 2^(kG/m)/(4s(2m)^14).
This directly handles arbitrary algebraic factor complexity, but only support with a long temporal gap. For an integral-cancelling polynomial the denominator is 1, so G<10(j+3), j=floor(log2 m), since s<=m and k/m>log2 3>19/12 give 2+(j+1)+14(j+2)=15j+31 < (19/12)10(j+3). The theorem extends the direct temporal numerator/suffix argument of G082 to arbitrary signed supports and explicit denominator lower bounds; it is not an exclusion of dense support. The odd-first-term premise matters; 3X^(2m-k)-4 is a zero-congruence negative control outside the unit-coefficient class.

## 5. Reproduction, provenance, limitations

Run node audit_gap.cjs, node audit_sign.cjs, node audit_convex.cjs; outputs in audit.json. These are same-actor local exact controls, not independent external verification or native falsIF.ai. Toy clocks are not the astronomical exceptional clocks. The one integral binary lift in the convexity controls (m=5,k=8; e=(0,0,1,1,0)) is deliberately **nonphysical**: one inferred odd valuation is zero, so it is not a counterexample to Collatz. The sign audit has 540 nonzero integral forcing examples and a separately found sharp bound-3 counterexample. The general claims follow from the derivations, not extrapolation from toy counts.

Prior art and dependencies: [G082 exact suffix decoder](https://github.com/zpsparks2026/falsifai-app/tree/1acd33f301796bd816f2642e5b91374f6012a62c/research/collatz/G082) (private provenance), [G084 weighted signature and distinct cores](https://github.com/zpsparks2026/falsifai-app/tree/b013eeeb82006359dd2dcd140f34bce7539434de/research/collatz/G084) (private provenance), [G095 physical rank-to-denominator transfer](https://github.com/zpsparks2026/optimizationproblems/tree/1bf565188b7347365c73d980dfeb1f62fb366e10/research-artifacts/falsifai-collatz-g095), [G097 factor peeling](https://github.com/zpsparks2026/optimizationproblems/tree/ddb5369b5f43f2e4b4b974cbc1be209fc2c509a7/research-artifacts/falsifai-collatz-g097), Lagarias, Acta Arith. 56 (1990), DOI 10.4064/aa-56-1-33-53; Woods-directed aiXiv:2612.00005v1 (reported order and span theorem; submitted Dec 1, 2026, not independently qualified); Simons–de Weger, Acta Arith. 117 (2005), Lemma 12, DOI 10.4064/aa117-1-3 (for the optional stronger separation variant only). Standard cyclic recurrence, parity and weighted signature arguments are not claimed novel. No third-party data redistributed.

No current catalogue slot for Collatz cycle amplitude was identified and no same-scope new amplitude number is claimed. G060 independent frozen 167/50 and G064/G065 external-dependent candidates remain separate. Neither exceptional integer period nor divergence excluded. Do not transfer the sign result to 3x-1 or 5x+1 without checking the forcing and clock hypotheses. Next: exploit the new exact rank convexity and the positive, distinct signed-gap signal to derive actual integer-specific constraints beyond density, or independently admit the frozen primary amplitude proof for full-project validation. A general third-order sign argument fails outside the bounded forcing range. No new native admission or receipt, no Governor decision, no catalogue submission, no qualifying NSF record.
