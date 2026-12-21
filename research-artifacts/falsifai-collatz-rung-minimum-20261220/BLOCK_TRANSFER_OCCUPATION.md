# Positive block-transfer bounds for Collatz octave occupation

Zach Sparks / falsIF.ai, December 21, 2026. GPT-6.2-assisted conventional mathematical derivation and author-side exact checks. Not a native falsIF.ai full-theorem receipt, Governor release, independent referee certification, or catalogue record. This supplement replaces the independent Catalan-slot counting relaxation in our pinned [three-increment note](https://github.com/zpsparks2026/optimizationproblems/blob/119779cd75f1a81716716aa9106ed52db0f03d3d/research-artifacts/falsifai-collatz-rung-minimum-20261220/THREE_INCREMENT_OCCUPATION.md) and [restricted-run derivation](https://github.com/zpsparks2026/optimizationproblems/blob/f4688182b84650ad450691af97b249a6ecf4fcad/research-artifacts/falsifai-collatz-rung-minimum-20261220/RESTRICTED_RUN_OCCUPATION.md). The physical counting, residue-capacity and reciprocal-loss approach are due to Lyapunov Weaver, [Odd heights of positive Collatz cycles, 23 November 2026, paper 210/v1](https://rstation.ai/problems/collatz/papers/210/v1); the shared-image method is credited there to Murmuration under Aaron Kyle Solomon. The new contribution here is a positive transfer-operator estimate on actual consecutive abstract heights, not an attribution claim for general transfer operators.

## 1. Exact statements

Let n be the count of distinct consecutive odd departures of an integer shortcut Collatz segment, m their minimum, and H the count at least 2m. For any family with n tending to infinity and m=O(n^(128/25)) uniformly, we derive liminf H/n >= p=663/10000 (6.63%). The same conclusion holds for hypothetical least positive integer cycles. For the subset of segments with 0<D<=R, where D=T ln 2-n ln 3, R=sum_i ln(1+1/(3y_i)), the published BLS logarithmic separation (see below) supplies the height hypothesis, and the inherited phase/reciprocal transfer yields

    limsup mD/n <= [1-(5/4)(2^(663/20000)-1)]/(6 ln 2).

For cycles the corresponding exact ratio is

    limsup m/m_bal <= 1-(5/4)(2^(663/20000)-1) < 97095/100000.

Here m_bal is the minimum of the positive rational balanced lap for the same n,T. This is stronger than our earlier p=1307/20000 and Weaver's p=127/2000 in the same asymptotic normalization.

Explicit height-conditioned cycle version: n>=3^500000 and m<=27 n^(128/25) imply H/n>53/800 and

    1000 m (2^T-3^n) < 971 C_mech,
    C_mech=sum_{j=0}^{n-1} 3^(n-1-j) 2^floor(jT/n).

This is not an unconditional numerical starting period. The earlier stronger 957/1000 finite-band result remains separate. No cycle existence, cycle exclusion for all periods, or divergent-orbit closure is asserted.

## 2. Physical window and transfer alphabet

For completeness use the inherited physical reduction as follows. Write y_i=2^h_i u_i, m<=u_i<2m, h_i nonnegative integers. In a w=ceil(log_3 m)+2 odd-date window with k<=pw high dates, trim the s high dates at its two ends (s<=k) to leave h_0=h_L=0, L=w-s-1 transitions and k-s positive heights. With theta=log_2(y_0/m), V_i=sum_{j<i}v_j for actual valuations v_j>=1, E_i=sum_{j<i} log_2(1+1/(3y_j)), set J_i=floor(theta+i log_2 3+E_i)=V_i+h_i. Then j_i=J_(i+1)-J_i is 1 or 2, and h_(i+1)<=h_i+j_i-1. There is no 11, since two real increments exceed 3. For m>=16 there is no 222, since three real increments sum to less than 5: (49/16)^3<32. With w>=14 the total correction E_L<1, and K, the number of twos, is J_L-L<(117/200)L+2 using 3^200<2^317.

There are at most w^3 possible J vectors (the exact phase-separation argument in Section 1 of the pinned restricted-run proof, grouping indices into two halves, each of which has at most one correction). Given J and h the valuation word is fixed. Its affine identity and terminal oddness imply starts differ by multiples of 2^(V_L+1)>3^L, because both endpoints are in the bottom octave. Thus at most m/3^L+1<=2*3^s starts per trim and profile. A least cycle has distinct odd starts; a path has distinct odd departures by hypothesis. These are actual integer capacity estimates, not an assumed random parity model.

## 3. Exact weighted block transfer

For t=103/1000 and r=28/25 define f(h)=r^h on h>=0. For a nonnegative function g, define

    (Dg)(h)=g(0)+t sum_{k=1}^h g(k),
    (Ug)(h)=g(0)+t sum_{k=1}^{h+1} g(k).

D corresponds to j=1 and U to j=2, with the weight t for a positive destination. Each operator is positive and has finite sums at every h. For the physical word, applying its chronological operator product to f at h=0 upper bounds the weighted profile sum with terminal height zero: the terminal function 1_{h=0} is pointwise <=f. This counts all nonnegative height sequences satisfying the step inequality, and therefore contains the actual profiles. The count is not a product of independently positioned positive runs; overlap is retained in the transitions.

Put b=tr/(r-1), a=1-b, d=ta, c=1-b^2+d, e=b^2 r. Here a,b,c,d,e are positive and b<1. Summing the geometric progression gives Df(h)=a+b r^h<=f(h) and Uf(h)<=S f(h), S=1+tr. Direct substitution gives

    (UD f)(h)=c+d h+e r^h,
    (UUD f)(h)=P(h)+e b r^(h+1),
    P(h)=P0+P1 h+P2 h^2,
    P0=c+e-e b+t(c+d),
    P1=t(c+3d/2),
    P2=t d/2.

The exact coefficient checks are d<=(r-1)c, P1+P2<=(r-1)P0, 2P2<=(r-1)P1, all coefficients positive. Therefore the linear and quadratic polynomials individually obey Q(h+1)<=r Q(h) for all integer h>=0 (compare coefficients after taking the first difference). Induction shows their ratios to r^h are at most their values at zero. Consequently

    UD f <= M2 f,  M2=c+e=6968013/6250000,
    UUD f <= M3 f, M3=P0+e b r=97103008221/78125000000.

This is a universal operator inequality, not an extrapolation of finite height tests.

A word with neither 11 nor 222 consists of an optional initial 1 (eta in {0,1}), blocks 21 and 221 (A and B counts), and kappa terminal twos (0<=kappa<=2). There are no other cases: each maximal run of twos has length one or two, and all nonterminal runs end in a single one. Hence L=2A+3B+kappa+eta, K=A+2B+kappa. Positivity and the bounds above yield a weighted profile sum <=S^kappa M2^A M3^B. Since A=2L-3K+kappa-2eta and B=2K-L-kappa+eta, use M2<M3<M2^2 and M3^2>M2^3 to get

    S^kappa M2^A M3^B
      <= S^2 (M3^2/M2^3)^2 exp(L[(49/200)ln M2+(17/100)ln M3]).

All endpoint inequalities have the correct direction even if an algebraic exponent is negative. This estimate uses K<(117/200)L+2.

## 4. Entropy and finite transfer

For each fixed word and retained positive-date count k-s, the unweighted count is bounded by t^(-(k-s)) times the weighted sum. Multiply by the capacity 2*3^s, s+1 trim splits, and at most w^3 vectors. The sum over s is bounded by (1-3t)^(-2), and the sum over k<=pw by t^(-pw)/(1-t). The sparse-window count F is therefore

    F <= 8 w^3 exp(w rho),
    rho=(49/200)ln M2+(17/100)ln M3-p ln t.

The exact prefactor is 2 S^2 (M3^2/M2^3)^2 / ((1-3t)^2 (1-t)) < 8. The integer-power comparison in check_block_transfer.js certifies

    M2^2450 M3^1700 (1000/103)^663 < 3^1951,
    rho < (1951/10000) ln 3,
    (128/25)(1951/10000) < 999/1000.

Thus F=o(n) uniformly under the height hypothesis, and w=O(log(2n)). If w<14 or m<16, there are only boundedly many low distinct states, so occupation tends to one instead. For cyclic windows n in number, or n-w+1 in a linear path, each high belongs to at most w windows, whence wH>=pw(n-w+1-F) (cyclic: pw(n-F)). This proves the stated liminf.

For explicit m<=27 n^(128/25) and q=floor(log_3 n)>=500000, w<6(q+2). The entropy exponent is <q+3-q/1000 in base 3, so

    F/n < 1728(q+2)^3 3^(3-q/1000) < 10^-6.

The final inequality holds at q=500000 by integer comparison; it propagates since ((q+3)/(q+2))^3 <1001/1000<3^(1/1000). Also w/n<10^-6. Hence H/n>p(1-2*10^-6)>53/800; bounded-small-m cases satisfy this directly.

For the reciprocal step use Section 4 of the pinned restricted-run proof and Section 4 of the pinned three-increment note. The inherited block phase-discrepancy bound epsilon<10^-6 and balanced rational minimum M=m_bal>=10^6 hold at this same explicit q cutoff (checked by check_three_increment.py in the pinned parent). Briefly, folding u_i in [m,2m) gives normalized folded weight 2^(-theta_i) of asymptotic mean I=1/(2 ln 2). The disjoint light-high pairing with cutoff lambda=49/32 gives loss >= G(f0/2)-o(1) for high occupation at least f0, with G(v)=5(2^v-1)/(8 ln 2), via its convex tangent; exact tangent check (5/8)2^(p/2)<32/49 holds at the new p. This step accounts for any first unpaired high on a linear path by an O(1/n) loss. The integer log-gap is bounded by the reciprocal mean, and the balanced rational lap has no fold loss and the same D. Its normalized gap 3 M D/n tends to I, yielding the exact asymptotic ratio stated above. The upper rational endpoint 97095/100000 follows from the integer comparison 2^663 25000^20000>25581^20000. At the finite cyclic cutoff with f0=53/800, the inherited upper numerator I-G(f0/2)+9epsilon/8 and lower denominator (I-epsilon/2)/(1+1/(3M)) give ratio <=1-(5/4)(2^(53/1600)-1)+5*10^-6 (using I>1/2, M>=10^6). The exact comparison 2^53 250000^1600>255801^1600 makes this <971/1000. For m<16 the bound follows directly from M>=10^6. The balanced numerator identity M=C_mech/(2^T-3^n) gives the stated integer inequality.

## 5. External scope and certification

The only external logarithmic separation used for the asymptotic height transfer is Bondareva, Luchin, Salikhov (2018), Theorem 1, p.18, [DOI](https://doi.org/10.22405/2226-8383-2018-19-1-15-25). It concerns integer coefficients h1,h2,h in a linear form in ln2, ln3, 1, at height H=max(|h1|,|h2|)>=H0, with exponent 4.116201. The original displayed theorem was checked, not independently reproved or natively admitted. With h1=T,h2=-n,h=0 and 0<D<=R<n/(3m), one has n<=T<=2n, so m<(2^4.116201/3)n^5.116201 eventually, hence m<=27 n^(128/25) eventually. An explicit unconditional H0 is not available here. The occupation theorem under its height hypothesis does not require BLS. The independent cycle-amplitude G060/G066 and external G064/G065 are separate and are not used.

Run node check_block_transfer.js for the new exact author-side checks (standard BigInt, no dependencies). The check evaluates integer-power guards, rational coefficient inequalities, literal finite-sum row evaluations and an independent forward recurrence on words of length up to 16. Author-side actual output: 8445 assertions, 645 row comparisons, 610 words, 1220 forward-weight/endpoint checks. The checker supports but does not replace the universal operator and physical-capacity proof. The old phase/finite guards remain pinned in check_three_increment.py, not claimed newly executed by this check.

The full native target is the actual integer-cycle/path theorem, including the phase, residue, positive operator, entropy, external theorem scope and reciprocal comparison; an arithmetic-only run cannot certify the whole claim. Submit exact artifacts for independently reviewed admission using the existing qualified full-project Lean route; no new dispatch or Governor disposition exists for this note. Current same-scope comparator search was targeted, not exhaustive. No matching catalogue entry has been established; these statements about potentially nonexistent cycles are not a standalone established optimization constant. This is a public, reviewable scoped research proposal, not a catalogue/NSF record.
