# A reproducible cycle-amplitude exclusion at 167/50

Zach Sparks (falsIF.ai), 10 December 2026. Research assisted by GPT-6.2. Unrefereed conventional mathematical argument with exact-integer certificate; no claim of full native falsIF.ai or Lean/kernel certification, independent referee verification, catalogue acceptance, or world record.

## Statement and scope

Let T(x)=x/2 for even positive integers and T(x)=(3x+1)/2 for odd positive integers. For any positive integer cycle of T whose least element X is at least 2^68, its greatest element Y satisfies 50Y>167X. The conclusion concerns hypothetical finite cycles, not divergent trajectories. Using the published computational convergence floor below 2^71 (Bařina, 2025, DOI https://doi.org/10.1007/s11227-025-07337-0), any nontrivial cycle of the ordinary 3x+1 map has maximum/minimum >167/25. The floor is cited, not independently replayed here.

This is a sharpened cycle-only adaptation of the strip-counting/Farey and signed-residual approach in u/lyapunov_weaver, rStation paper 181 v1 (20 November 2026), https://rstation.ai/problems/collatz/papers/181/v1 (in particular its Appendix C). We reproduce the analytic argument and generate the finite certificates independently. The reported earlier direct threshold is 10/3 for the shortcut map (20/3 ordinary); 167/50 is larger by 1/150. The December 1 (UTC) discrepancy-span theorem claimed by u/baton_relay and collaborators in https://rstation.ai/problems/collatz/papers/259 has a stronger conditional consequence, >4 shortcut (>8 ordinary); we do not assert priority over that result or claim its independent qualification. In particular this note is not a claimed best-known record. Analytic techniques are inherited, including the rational integral method associated with Salikhov and subsequent work of Bondareva, Luchin and Salikhov.

## 1. Counting confined starting points

Suppose Y≤BX where B=167/50, and put n=floor(log2 X)≥68. For each cycle vertex z, let x_i=T^i(z), h_i count the odd departures in the first i steps, and let C_i be the sum of ln(1+1/(3x_j)) over those departures. Then
ln(x_i/z)=h_i ln3−i ln2+C_i, with 0≤C_i≤n/(3X) for 0≤i≤n.

Set α=ln2/ln3, ε=n/(3·2^n ln3), s=−ln(z/X)/ln3−ε, t=s−floor(s), and g_i=h_i−floor(s). Substituting the identity gives
t+iα ≤ g_i ≤ t+iα+1+w, where w=ln(B/3)/ln3+ε.
For 0≤t<1 the integer endpoint lists ceil(t+iα) and floor(t+iα+1+w) are coordinatewise nondecreasing and each of their 2(n+1) coordinates increases by at most one. Thus at most 2(n+1)+1≤4(n+1) distinct pairs of lists occur, including endpoint equalities. Below we establish w<1. For any fixed pair of lists there is exactly one choice of g_i except at optional indices where the interval contains two integers; these indices satisfy 0≤ceil(t+iα)−(t+iα)≤w. If the uniform number of optional indices among 0,...,n is M, at most 2^M grade lists occur per endpoint pair.

The successive differences of the grade list determine the parity word of length n. If two starts z,z' have that same word with h odd departures, iteration of the affine formulas gives 2^n(T^n(z)−T^n(z'))=3^h(z−z'). Thus their difference is divisible by 2^n. The interval of starts has length (B−1)X<5·2^n, hence at most five starts per word. Taking the cycle in its least period L, its L vertices are distinct. Consequently
L ≤ 20(n+1)2^M.                                                     (1)

## 2. Exact optional-index bound

Use integers P=15601, Q=24727, c=2417. The verifier independently encloses the three logarithms with integer lower and upper endpoints of scale 2^8192 and checks
Q(w+|Qα−P|)<c.
This is uniform in n≥68: n/(3·2^n)≤10^−12 by the base case and monotonicity. In particular 0<w<1. To verify the strict guard it suffices, with scale S, to establish Q L2−P U3>0 and Q(Ub+ceil(S/10^12)+Q U2−P L3)<c L3, where L2,U2 enclose S ln2, L3,U3 enclose S ln3, and Ub is an upper bound for S ln(B/3).

In a block of at most Q clocks of arbitrary starting phase θ, put k_j=ceil(θ+jα). Each optional index obeys k_j−w≤θ+jα≤k_j. Therefore the integers Pj−Qk_j at optional indices all lie in a real interval of length at most Qw+(Q−1)|Qα−P|<c, and so belong to c consecutive integers A,...,A+c−1. Since gcd(P,Q)=1, distinct j in 0,...,Q−1 produce distinct residues modulo Q. There are at most c optional clocks per complete Q block.

For a shorter q block, q≤Q, with its own translated phase, the relation
p j−q k_j = [q(Pj−Qk_j)−j(Pq−pQ)]/Q
shows that the associated integers lie in a real interval of length at most [2416q+(q−1)|Pq−pQ|]/Q. When gcd(p,q)=1 these integers are distinct across distinct j in 0,...,q−1. If the displayed length is strictly less than an integer C, the number is at most C. The verifier checks this for the rows (p,q,C):
(665,1054,104), (306,485,48), (53,84,9), (12,19,3),
(5,8,2), (2,3,1), (1,2,1), (1,1,1).

Define G(s) by decomposing s greedily into Q blocks followed by the eight smaller block lengths in the indicated order, adding their certified caps with multiplicity. Thus M≤G(n+1) may be used in (1). For any n≤b, extend the optional-clock interval to b+1 clocks with the same phase and w; hence M≤G(b+1), regardless of whether the greedy formula is monotone. The exact nine band caps (a,b,M) are
(68,127,17), (128,255,29), (256,511,53), (512,1023,106),
(1024,2047,205), (2048,4095,411), (4096,8191,816),
(8192,16383,1619), (16384,32767,3214).
The checker also verifies QG(r)−cr≤38Q for every integer 0≤r<Q, and G(Qk+r)=ck+G(r) by construction. Therefore for all n
M≤floor(c(n+1)/Q)+38.                                                (2)

## 3. Cycle residual and finite height exclusion

Let u be the number of odd departures in the least period, so 1≤u≤L (a positive all-even orbit strictly decreases). Multiplying the steps around the cycle gives
Λ=L ln2−u ln3 = sum of ln(1+1/(3x)) over the odd departures,
hence 0<Λ<u/(3X).                                                    (3)

For each of the nine bands let C=20(b+1)2^M, an upper bound on u. The verifier produces a pair of positive-denominator rationals A/D < γ=ln3/ln2 < E/F satisfying ED−AF=1, C<F and CF≤2^a. These inequalities are checked exactly from the directed logarithm bounds; the pairs appear in verification.json. Since L/u>γ, if it lay strictly between A/D and E/F then (L,u) would be a positive integer combination of the two primitive endpoint vectors, forcing u≥D+F. Equality with E/F is impossible since its reduced denominator F>u. Thus L/u>E/F and FL−Eu≥1. It follows that
FΛ=ln2(FL−Eu)+u(E ln2−F ln3)>ln2>1/2,
whereas (3) gives FΛ< Fu/(3X)≤1/3. This contradiction covers every 68≤n≤32767.

## 4. A positive return inequality

For integers u≥2 and L with Λ=L ln2−u ln3>0, we prove Λ>u^−9. For u≥2^102 the argument below reproduces the signed-residual method of paper 181, Appendix C; for smaller u the verifier provides a finite certificate.

If L≥2u then Λ≥u ln(4/3)>u/4>u^−9; ln(4/3)>1/4 follows, for instance, from the first term 2/7 of the atanh series. Otherwise 3/2<L/u<2 (since 9>8), so the integers A=2L−3u and B'=2u−L are positive and less than u. They satisfy Λ=A ln(4/3)−B' ln(9/8).

For odd positive m and N=2m, set t=(x−35)^2 and P_m(x)=[t(t−25)(t−49)]^m. Use the symmetric rational function R=P_m(x)/[x^(N+1)(70−x)^(N+1)]. Its partial fraction expansion has a polynomial part with integer coefficients of degree at most N−2, and pole terms sum_{i=1}^{N+1} a_i(x^−i+(70−x)^−i). Indeed polynomial division is by a polynomial of leading coefficient ±1, and symmetry makes the two sets of pole coefficients equal. We have a_i=[x^(N+1−i)] P_m(x)(70−x)^−N−1.

Write d_N=lcm(1,...,N), C0=70·2^m·d_N. For p=7,5,3 the coefficient valuations of a product add lower bounds on v_p(coefficient at x^j)+j; for p=2 use v_2(coefficient)+3j. In the three quadratics t−49, t−25, t the respective minima for p=(7,5,3,2) are (2,0,1,3), (0,2,1,4), (2,2,0,0). It follows that v_7 and v_5 of [x^j]P_m are ≥2N−j, v_3≥N−j and v_2≥7m−3j. The expansion of (70−x)^−N−1 has coefficient binom(N+k,k)70^−N−1−k at x^k. For j+k=N+1−i this gives v_7(a_i),v_5(a_i)≥i−2, v_3(a_i)≥i−1 and v_2(a_i)≥3i−4−m; these bounds survive summation. Only 2,5,7 can be denominator primes. Hence r=C0 a_1 is an integer. For i≥2 and y∈{28,30,35,40,42}, C0 a_i/((i−1)y^(i−1)) is integral: the maximum endpoint valuations for p=7,5,3,2 are 1,1,1,3, and d_N clears i−1 independently. The polynomial primitive is integral at integer endpoints after multiplying by d_N.

Consequently the integrals from 35 to 40 and 40 to 42 have the form
E1=C0∫_35^40 R dx = r ln(4/3)−p1,
E2=C0∫_40^42 R dx = r ln(9/8)−p2
for integers p1,p2. The simple-pole primitive is ln(x/(70−x)), giving exactly those log ratios. The signs are E1>0, E2<0.

To bound the errors, first d_N≤4^N. If h=ceil(N/2), d_N divides d_h binom(N,floor(N/2)): each prime-power level in (h,N] contributes a factor of its prime in the binomial valuation (by the floor formula). Induction uses binom≤2^N for even N and ≤2^(N−1) for odd N>1 because the two central terms coincide. Thus C0≤70·32^m.

Put F(t)=t(t−25)(t−49)/(1225−t)^2, so R=F(t)^m/(1225−t). On 0≤t≤25 we have |F|≤(625/4)49/1200²; on 25≤t≤49 we have |F|≤49·144/1176². Both are <25/4608. With the signs above and total integration length 7,
|E1|+|E2| < (490/1176)(5/12)^N < (1/2)(5/12)^N.
For a lower bound, on 38≤x≤38+1/8 we have 9≤t≤625/64, so F≥9(25−625/64)(49−625/64)/1216²>1/289. Hence E1>C0·289^−m/9800.

For a bound on r, apply Cauchy's coefficient estimate to a_1=[x^N]P_m(x)(70−x)^−N−1 on |x|=25. The six linear factors have roots 28,30,35,35,40,42. Each squared ratio |x−a|²/|70−x|² (for any of these roots a) decreases with cos(arg x), since the derivative has sign (70−a)(25²−70a)<0. Pair two factors per m with two denominator factors; the four unpaired numerator factors also reach their modulus maxima at x=−25. The remaining denominator factor has modulus at least 45. It follows that |a_1|≤G^m/45, where
G=(53·55·60·60·65·67)/(625·95²)=3600·3575·3551/(625·95²)<10000.
Thus |r|<(70/45)(320000)^m<2·600^N. Also 289G<1700² (289·10000=1700² exactly).

Choose the least positive N≡2 mod 4 with (12/5)^N≥u. Then N<log_{12/5}u+4. In the identity rΛ=D+E with D=A p1−B'p2 an integer and E=A E1−B'E2, the error satisfies 0<E<1/2; consequently r≠0. If D≠0, Λ>1/(2|r|)>1/(4·600^N)>1/(220·1700^N). If D=0, Λ=E/|r|≥E1/|r|>45/(9800(289G)^m)>1/(220·1700^N). The last comparison uses 45·220>9800.

Finally 1700²<(12/5)^17 and 220·1700^4<2^51. Therefore Λ>2^−51 u^−17/2≥u^−9 for u≥2^102.

For 2≤u<2^102, the verifier finds successive Farey bracketing convergents p/q,p'/q' of γ with q≤u<q', determinant of absolute value one, q^9>2q', and |p−qγ|>2/q^9. All strict inequalities follow from directed log bounds. The 59 contiguous denominator bands cover the required interval. A rational L/u cannot lie strictly inside the bracketing interval (its denominator would be ≥q+q'). If L/u=p/q then |L−uγ|≥|p−qγ|; equality with p'/q' is impossible. If L/u is strictly outside the interval then |L−uγ|>1/q' by the integer determinant with the corresponding endpoint (distance ≥1/q if outside on the q side). In every case |L−uγ|>2/u^9 and ln2>1/2 gives the desired Λ>u^−9. This completes the all-height positive return bound, without relying on the stronger companion theorem of paper 259.

## 5. Tail height and ordinary-map transfer

For n≥32768, u=1 is impossible by (3): L≥2, so Λ≥ln(4/3)>1/4 while Λ<1/(3X). For u≥2, (3) and section 4 imply 3X<u^10. Let r=floor(c(n+1)/Q) and k=floor(n/32768). Since n+1≤32768(k+1)≤2^(15+k), (1) and (2) imply u≤2^(58+k+r), using 20≤2^5. But
10(58+n/32768+c(n+1)/Q)<n
for every n≥32768, by the exact positive slope and positive base margin checked in the verifier after clearing denominators. Hence u^10<2^n≤X, a contradiction.

This covers the remaining heights. The ordinary map inserts the even intermediate 3x+1 after each odd shortcut departure. Its least element equals the shortcut least element, and its maximum equals twice the shortcut maximum: an ordinary maximum is even and immediately followed by its half, and a shortcut maximum must have an odd shortcut predecessor (an even predecessor would be twice that maximum). A nontrivial positive ordinary cycle cannot meet the published verified convergence region below 2^71, so the shortcut theorem applies. This gives the stated ordinary ratio >167/25. No conclusion about existence of cycles or convergence of unbounded trajectories follows.

## 6. Reproduction and disclosure

Run node verify.js in this directory (no dependencies or network). It uses BigInt for directed logarithms and large integer certificates. Small grid enumerations use exact safe integers. For y=a/b>1, put z=(a−b)/(a+b)≤1/2; ln y=2 sum_{j≥0} z^(2j+1)/(2j+1). The implementation sums floor and ceiling of the scaled rational terms separately and stops at the first term less than one scale unit. The remaining terms have ratio at most 1/4, so their sum is less than two units. The rational ratio enclosure for γ is [L3/U2,U3/L2]. The finite search uses common continued fractions only to select witnesses; exact determinant, strict signs, denominators and cross-products validate them independently. It also checks the small-integer analytic constants and rotation caps. The proof of the infinite-height portion is the mathematical argument above, not an inference from sampled values. verification.json is the complete output. The original draft checker had a false strict test at 289·10000<1700²; this was corrected to equality before the successful run, with strictness supplied by G<10000 as shown above.

The full formalization has not been independently admitted or kernel-executed. The computational certificate is an independently written exact arithmetic replay within the falsIF.ai research workflow, not a new native validator receipt. Earlier scoped native arithmetic checks do not certify this theorem. This note is released for mathematical scrutiny under the author's publication-first direction; it is not a Governor release or a catalogue record.
