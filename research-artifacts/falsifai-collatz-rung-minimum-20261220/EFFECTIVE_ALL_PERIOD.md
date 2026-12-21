# All-period mechanical-minimum gap from effective height and finite-band transfer

Zach Sparks / falsIF.ai, December 21, 2026. GPT-6.2-assisted conventional mathematical proof proposal and author-side exact checks, not native execution, Governor release or independent certification. This combines the previously posted finite 957/1000 theorem and positive block-transfer lemma with the older effective logarithmic separation, not the newer BLS asymptotic theorem with an unspecified threshold.

## Statement and dependencies

For any hypothetical least nontrivial positive integer Collatz cycle, let n be its odd period, T its shortcut period (total division count), m its minimum, H the number of odd states at least 2m, and C=sum_{j=0}^{n-1} 3^(n-1-j)2^floor(jT/n). Put D0=2^T-3^n>0 and M=C/D0, the balanced rational minimum. The proposed all-period conclusion is

    H/n > 327/20000
    1000 m D0 < 993 C.

In particular m/M<0.993, for every period, not only eventually or for a specified finite range. This is an externally dependent conventional result: it uses Bařina's published verification below 2^71 (2025, https://doi.org/10.1007/s11227-025-07337-0), the effective Rhin estimate as used by Simons–de Weger (2005, Lemma 12, p.61, https://doi.org/10.4064/aa117-1-3), and our pinned finite certificate and transfer below. No newly executed convergence search, no BLS/Chudnovsky assumption, no independent external proof replay. G060/G066 amplitude and G064/G065 external companion remain separate. Inherited methods: Lyapunov Weaver (https://rstation.ai/problems/collatz/papers/210/v1, Nov 23 2026); shared-image capacity credited there to Murmuration (Aaron Kyle Solomon); balanced extremum to Halbeisen–Hungerbühler.

## 1. Exact finite bridge and lower-period exclusion

With alpha=ln3/ln2 and D=T ln2-n ln3, the cycle identity gives 0<D=sum ln(1+1/(3y_i))<n/(3m). From Bařina, m>=F=2^71. Thus 0<T/n-alpha<1/(3F ln2)<2^-72.

The rational endpoints L=103768467013/65470613321 and U=10439860591/6586818670 enclose alpha. They have determinant one and denominator sum 72057431991>2^36. Any rational strictly between them has reduced denominator at least their denominator sum: write it as a positive integer combination of their numerator-denominator vectors using determinant one. No fraction with denominator <=2^36 lies in this open interval. Further U-alpha>2^-72, certified by the 80-term directed atanh series in the checker. Thus T/n>alpha cannot have n<=2^36, including unreduced fractions.

For 2^36<n<=2^8192, the pinned [finite occupation proof](https://github.com/zpsparks2026/optimizationproblems/blob/15d4787cf546d0e103a2cd040ac0eb4018dff286/research-artifacts/falsifai-collatz-rung-minimum-20261220/FINITE_OCCUPATION_COMPARATOR.md) gives H/n>1/10 and m/M<957/1000. Its finite separation certificate is pinned [here](https://github.com/zpsparks2026/optimizationproblems/blob/5836208d69cbe5e4386a5c4b49e9d32a43925bde/research-artifacts/falsifai-collatz-rung-minimum-20261220/FINITE_CF_BRIDGE.md) with two directed integer enclosures and full CF coverage. These stronger inequalities imply our all-period target in that range. Only n>2^8192 remains.

## 2. Effective height cap with no unknown starting threshold

Simons–de Weger use Rhin's Proposition p.160 on T ln2-n ln3 to give D>exp(-13.3(0.46057+ln n)). Their clock K=n, K+L=T; their proof requires the ratio bound T/n<exp(0.46057), which follows here directly from T/n<alpha+1/(3F ln2). The checker bounds the latter by a lower Taylor sum for the exponential; hence this same Rhin application covers the actual cycle without a local-minima-count assumption. Combining with D<n/(3m) gives m<exp(13.3*0.46057)n^(143/10)/3<256 n^(143/10). The last guard uses 13.3*0.46057<9 ln2 and 512/3<256. This imports the effective published theorem, not a new proof of it.

## 3. Positive transfer estimate under the weaker height cap

Use the full physical reduction of our pinned [block-transfer proof](https://github.com/zpsparks2026/optimizationproblems/blob/e0357bb69eb20e21707f5fa47e700c9e9874daf3/research-artifacts/falsifai-collatz-rung-minimum-20261220/BLOCK_TRANSFER_OCCUPATION.md), including the floor-vector lemma from the [restricted-run proof](https://github.com/zpsparks2026/optimizationproblems/blob/f4688182b84650ad450691af97b249a6ecf4fcad/research-artifacts/falsifai-collatz-rung-minimum-20261220/RESTRICTED_RUN_OCCUPATION.md). The universal symbolic proof is parametric in t,r whenever the positivity, induction and block order guards hold. Set t=1/50, r=26/25, p=41/2500 and p0=327/20000.

Explicitly, w=ceil(log_3 m)+2>=14 since m>=F. For a sparse window with k<=pw highs, trim s high dates at its ends and retain L=w-s-1 transitions with level-zero endpoints. Each actual integer word is encoded by the folded floor vector J (at most w^3 choices by the pinned phase separation) and nonnegative heights h with h_next<=h+j-1, j in {1,2}. No 11 and no 222 are possible. The total number K of twos satisfies K<(117/200)L+2. For any fixed trim and profile, terminal oddness fixes the start residue modulo 2^(V_L+1)>3^L, giving at most 2*3^s distinct integer starts. Distinct cyclic dates have distinct starts. These physical facts are independent of the height exponent and the transfer parameters.

The positive operators on heights are (Dg)(h)=g(0)+t sum_{k=1}^h g(k), (Ug)(h)=g(0)+t sum_{k=1}^{h+1}g(k), f(h)=r^h. Write b=tr/(r-1), a=1-b, d=ta, c=1-b^2+d, e=b^2 r, P0=c+e-eb+t(c+d), P1=t(c+3d/2), P2=td/2. Exact summation gives Df=a+b f, UDf=c+dh+ef, UUDf=P0+P1 h+P2 h^2+eb r^(h+1). All coefficients positive, b<1, d<=(r-1)c, P1+P2<=(r-1)P0, 2P2<=(r-1)P1, hence each polynomial obeys Q(h+1)<=r Q(h). Induction gives Df<=f, Uf<=Sf, UDf<=M2 f, UUDf<=M3 f with S=1+tr, M2=c+e=15944/15625, M3=P0+ebr=10168372/9765625. These are symbolic inequalities for every h>=0, not sampled height estimates.

The no-11/no-222 word factors as optional initial 1, A copies of 21 and B copies of 221 in some order, then kappa<=2 terminal twos. Positivity gives upper weight S^kappa M2^A M3^B. Using L=2A+3B+kappa+eta, K=A+2B+kappa, eta in {0,1}, and M2<M3<M2^2, M3^2>M2^3, the bound is S^2(M3^2/M2^3)^2 exp(L[(49/200)ln M2+(17/100)ln M3]). Chronological operator composition counts every admissible height path, since the terminal zero indicator is <=f. Multiply by t^(-(k-s)) to remove weights on the retained highs, by 2*3^s for the integer starts and by s+1 for trim splits. Sum k<=pw and s<=k, extending the geometric sums with 3t<1. The result is a sparse-window count F_sparse<=8 w^3 exp(w rho), with rho=(49/200)ln M2+(17/100)ln M3-p ln t. Exact prefactor is 2S^2(M3^2/M2^3)^2/((1-3t)^2(1-t))<8. The exact comparison

    M2^1225 M3^850 50^82 < 3^346

gives rho<(173/2500)ln3. This uses the weaker effective height bound and does not rely on the previous asymptotic exponent.

## 4. All remaining periods, explicit cutoff

Let q=floor(log_3 n); n>2^8192 implies q>=5000. As 256<3^6, w<(143/10)(q+1)+9<15(q+2)<=n. The final inequality holds at q=5000 and propagates. Since (143/10)(173/2500)<99/100 and ((143/10)+9)(173/2500)<2,

    F_sparse/n < 27000(q+2)^3 3^(2-q/100) < 10^-6.

The last inequality is checked at q=5000 by 27000*5002^3*10^6<3^48, and propagates because ((q+3)/(q+2))^3<1001/1000<3^(1/100). Every one of the n cyclic windows that is not sparse has more than pw high dates. Each high belongs to exactly w cyclic windows, so wH>=pw(n-F_sparse). Consequently H/n>p(1-10^-6)>p0. This is an explicit tail with no unknown threshold.

## 5. Transfer to the mechanical numerator

As in the pinned finite occupation proof, the rational balanced cycle has minimum M=C/D0>=m and all its states in [M,2M). Both laps share D. For either lap, folded phases advance by alpha+delta_i modulo 1, with 0<delta_i<1/(3F ln2). The exact coprime grid P/Q=16785921/10590737 has |alpha-P/Q|<1/Q^2. Average all cyclic Q-windows; each date is counted Q times. Each window is within Q(|alpha-P/Q|+1/(3F ln2)) of an equispaced grid, giving interval discrepancy <=1/Q+2Q(|alpha-P/Q|+1/(3F ln2))<3/Q+Q/F<10^-6, since ln2>2/3. This holds for both laps even if the balanced lap repeats. Integration gives folded reciprocal mean within epsilon/2 of I=1/(2 ln2), epsilon=10^-6.

Use the simple pairing from the pinned finite occupation proof: every high with folded u<8m/5 loses more than 5/16 of normalized reciprocal weight. A high with u>=8m/5 has incoming j=1 (the j=2 image is <(6m+1)/4<8m/5), and its predecessor is high with u_prev<4m/3. The predecessor's weight is >=3/2 times that of the light high. These pairs are disjoint, losing at least 5/8 per pair. Hence total loss >=(5/16)H, without the convex tangent or the BLS limit argument. From ln(1+x)<x and ln(1+x)>=x/(1+x),

    3mD/n < I+epsilon/2 - (5/16)p0,
    3MD/n >= (I-epsilon/2)/(1+1/(3F)).

The loss exceeds epsilon. Divide, use ln2>693/1000 and I-epsilon/2>0 to get

    m/M < (1+1/(3F)) [1-(1386/1000)((5/16)p0-epsilon)] < 993/1000.

The final inequality is checked in exact rational arithmetic. Together with Sections 1–4 this supplies the proposed all-period result. There is no upper odd-period cutoff and no unquantified starting period. The much stronger 957/1000 finite bound and 2.9055% asymptotic result remain separate. This does not prove absence of cycles or convergence.

## 6. Status, reproduction and comparison

Run node check_effective_all_period.js; this new author-side checker supplies exact rational guards and 33 literal operator rows, not a native verdict. Actual output in EFFECTIVE_ALL_PERIOD_AUDIT.json. The prior finite certificate and proof are linked at immutable commits and must be replayed for full verification. The main nonlocal imported results (Bařina and Rhin) are published sources, not independently reproduced here. The 0.993 factor is strictly below Weaver 210/v1's all-period 0.995661; 1.635% occupation likewise improves his explicit 1% bound. Current comparison is targeted, not an exhaustive worldwide priority search. The asymptotic factor is not the comparator for this theorem. No corresponding Collatz optimization constant is established in Tao's catalogue, and a bound over a potentially empty set of nontrivial cycles does not define a conventional existing catalogue constant. Thus public proof proposal for review, no catalogue submission or grant record increment, no formal or independent certification, and no automated release. Full native admission and exact physical/theorem dependency binding are still required; the prior operator draft is at https://github.com/zpsparks2026/falsifai-app/blob/e2badf1deb96480f60023957e4017c16474c48a1/research/collatz/block-transfer-20261221/HANDOFF.md (private authorized operator handoff, not a native receipt). No changes to any active research allocation.
