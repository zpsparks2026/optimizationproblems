# G086A — short-return stride gaps: strict integer rank order, ratio below two, and linear core/aperiodicity bound
Zach Sparks, falsIF.ai; GPT-6.2 candidate generation. December 12, 2026 UTC. Conventional conditional deduction, not native execution, a new amplitude endpoint, or a record.

## 1. Hypotheses and exact transfer
Use G077/G078's actual least-period positive 3x+1 low-amplitude scope: shortcut maximum/minimum A<=97/20, X>=2^68, coprime odd clock (m,k), m>=2^32768, s=2m-k in (0,m/2), rho(i)=(i+s) mod m, d_i=(k+rho(i)-i)/m in {1,2}. The physical lift is y_i=2^e_i x_i, f_i=1+e_i, e_i in {0,1}, e_0=0, e_i=0 at i>=347m/500, and 2^d_i y_rho(i)=3y_i+f_i with physical v_i=d_i+e_rho(i)-e_i>=1. G077 height addendum gives 0<Lambda=k ln2-m ln3<m^(-7/5). Let X0=y0 and z_i=2^(i/m)y_i. G077/G078 prove |z_rho(i)-z_i|<1, |z_i-X0|<=m/2, and
 m/(2 A Lambda)<X0<(97/90)m/Lambda.
The last lower bound follows from X0>=X and product Lambda>m/(2Y); upper from X0<=O, Y=(3O+1)/2 and Lambda<m/(3X) as in G077. These are explicit inherited proof candidates, not kernel-admitted. For the rational extension below, assume the same rank, lift, amplitude and log hypotheses directly (not G077's integer finite-period conclusion); the z bounds follow by unrolling z_next=a0(z+u), a0=exp(-Lambda/m), 1/3<=u<4/3, and the shorter cyclic arc. Require y_i positive rational with common reduced odd denominator delta coprime to 3. The same root height bounds follow from the physical rational product under these stated hypotheses. For the integer corollary delta=1.

## 2. Short return and new geometric error
Let R=floor(m^(3/8)). The R+1 distinct points 0,s,2s,...,Rs on the rank circle have a positive cyclic gap ell<=m/(R+1)<m^(5/8). Its endpoint difference gives ell = t*s mod m for a nonzero signed integer t with |t|=r<=R. The cyclic wrap gap is included; gcd(m,s)=1 and R<m ensure distinct points. In particular ell>=1. The results below hold for EVERY ell,t satisfying these bounds, not just a selected one.

For terminal rank j put i=(j-ell) mod m, sigma_i=1_[i+ell>=m], and
 g_j=2^sigma_i y_i-y_j, E_j=2^sigma_i f_i-f_j.
The rank formula gives d_i+sigma_i=d_j+sigma_rho(i), hence exact recurrence
 2^d_j g_rho(j)=3g_j+E_j.
Since ell<m^(5/8)<(153/500)m, any wrap source i>=m-ell is unmarked, so E_j in {-1,0,1}, sum E_j=ell (permutation plus sum of wrap-source f_i=ell). In the odd-denominator ring, delta*g_j odd iff E_j nonzero, by the recurrence modulo 2 and delta odd.

Set B=X0(2^(ell/m)-1), Q=ell/2+r. The ideal signal as a function of terminal rank j is B*2^(-j/m), INCLUDING the wrap ranks. Indeed
 g_j=2^(-j/m)[2^(ell/m) z_i-z_j].
Since i and j are separated by r actual rho edges along one direction, |z_i-z_j|<r; also |z_i-X0|<=m/2 and 2^(ell/m)-1<=ell/m by convexity. Thus
 |g_j - B*2^(-j/m)|<=Q,
not O(m) independently of the chosen shift. This is the crucial short-return improvement over G078's adjacent-rank gap estimate. Using ln2>1/2, B>=X0*ell/(2m); ideal adjacent differences exceed B/(4m), by 1-2^(-1/m)>=1/(2m) and 2^(-(m-2)/m)>1/2. Now
 B/(4m)>ell*m^(2/5)/(16A)>3 ell*m^(3/8)>=ell+2r=2Q.
The middle strict inequality follows from m^(1/40)>48A at m>=2^32768; 3 ell*m^(3/8)>=ell+2r because ell>=1 and m^(3/8)>=1. Therefore
 g_0>g_1>...>g_(m-1)>0.
Positivity follows from ideal min>B/2>Q. Also twice ideal min minus ideal max is B(2^(1/m)-1)>=B/(2m)>4Q. Thus twice true min minus true max exceeds Q>0, so
  max_j g_j / min_j g_j < 2
EXACTLY, not merely below 2+epsilon. This establishes m distinct integer gaps for delta=1 (and m distinct rational gaps for delta>1). The old G084 result concerns the adjacent stride ell=1 without a short-time guarantee; do NOT claim this is an improved count for that same adjacent signal.

With a=-log_m Lambda>7/5, the height obeys
 H_g=max g_j <=B+Q < (97/90)ell/Lambda+ell/2+r < 2 m^(a+5/8).
The last inequality holds since ell<m^(5/8), r<=m^(3/8), and 1.5<(2-97/90)m^a. No extrapolation from toy periods.

## 3. Integer spacing and quantitative denominator / near-periodicity obstruction
For rational extension explicitly assume Lambda>(2m)^(-133/10); for actual integer cycles this is the published Simons–de Weger Lemma 12/Rhin bound as used in G084 (not the unqualified stronger companion theorem). Then a<(133/10)(1+1/J), J=log2 m. The scaled gap v_j=delta*g_j is an integer, strictly decreasing, same ratio<2; forcing is delta*E_j. Put H=delta H_g and L=ceil(log_3 H) (positive). The L preceding d clocks have at most C<=L+1 different words: the two cyclic cuts of d are 0 and -s, translated over consecutive rho times, giving at most L+1 cuts; this holds also when cuts repeat. If two terminal positions have identical L past clocks and signs E, subtract iterated recurrences: their integer terminal v difference is divisible by 3^L (2 is a unit mod 3^L). Magnitude <H<=3^L, so v equal, impossible by strict rank order. Thus the m full signatures are distinct.

Let n be number of nonzero E and p=n/m. Give each of the C*3^L possible signatures with b nonzero signs weight (1/C)(1-q)^(L-b)(q/2)^b, for rational 0<q<2/3. Weights sum to 1; actual signatures distinct, so AM-GM gives geometric mean <=1/m. Each of the m positions is seen once in each time slot; total nonzero count is Ln. Consequently
 J <= log2 C + L[-(1-p)log2(1-q)-p log2(q/2)].
If p<=q the bracket is <=h2(q)+q. This is deterministic weighted counting, not independence, average over cycles, or statistical evidence. Exact comparison for q=1/d: m^m*(d-1)^(L(m-n)) <= C^m*d^(Lm)*2^(Ln).

**Uniform small-denominator theorem.** Suppose delta<=m^(1/4). Then H<2m^(a+7/8) and
 L< (12/19)[(567/40)J+143/10]+1 < 9J
using 3^12>2^19 and J>=32768. For q=1/80, log2 80<19/3 (80^3<2^19) and -(1-q)ln(1-q)<=q, ln2>2/3 give h2(q)+q<53/480. If p<=q, then
 J < log2(10J)+(477/480)J.
But log2(10J)<J/160 for J>=32768: if 2^h<=J<2^(h+1), h>=15, then log2(10J)<h+5<2^h/160, preserved by doubling. Hence RHS<J (477/480+1/160=1), contradiction. Thus n>m/80. The ordinary cyclic Hamming distance between e and its ell-rank shift differs from n by at most ell (only wrap sources differ), and ell/m<m^(-3/8)<1/6480. Thus Hamming distance >m/81. In particular every such rational cycle with ANY qualifying short-return stride of Hamming distance <=m/81 must have delta>m^(1/4). This is a global reduced-denominator obstruction for an explicitly restricted near-periodic family, not a proof of existence of an exceptional clock or an obstruction for all masks.

**Near-critical branch.** If a<=2 and delta<=m^(1/16), then L< (129/76)J+2. For q=1/10, log2 10<10/3 and the same elementary log bound yield h2(q)+q<7/12. If p<=1/10, then J<log2(3J)+(903/912)J+7/6<J, since log2(3J)<J/160 and (9/912-1/160)*32768>7/6. Thus n>m/10 and Hamming distance >m/11 (ell/m<1/110). Any such near-periodic rational lift has delta>m^(1/16).

For integer cycles delta=1, all odd g_j have distinct coprime-to-six cores: if two odd g have the same core, ratio is a nontrivial integral power of 3, impossible because ratio<2, or they are equal, impossible by strict order. So EVERY qualifying short-return stride has >m/80 distinct odd cores (>2^32761 since 80<128), and >m/10 in the a<=2 branch. There exists at least one such stride by section 2. This is a conditional threshold in the new long-stride signal, not G084's adjacent core bound. It is stronger structurally than merely constructing a positive narrow mixed-sign cycle: the signal is strictly sorted by rank and its entire clock is physical. It gives a quantitative aperiodicity requirement on binary rank marks along a near-return, and integer-specific exclusion of low-Hamming families even when they contain linearly many adjacent mark boundaries.

## 4. Scope, prior art, negative controls
The difference identity is related to G078 and G080 (rank-shift norm filter) and to standard rank stencils of Woods et al. aiXiv:2612.00005v1 §2.4 (credited). The new feature is the exact O(ell+r) error from a small ACTUAL temporal displacement, enabling exact ratio<2 and full integer distinctness, rather than a better approximation for arbitrary stencils. The weighted signature argument is inherited from G084/Mahler terminal spacing. Lagarias 1990 rational return identity and Simons–de Weger 2005 Lemma12 (DOI 10.4064/aa117-1-3) acknowledged. No novelty or leading record assertion. G077/G078 dependencies pending complete independent native and external verification. No exact exceptional clock demonstrated; the theorem is conditional if no such clock exists. There are small positive integer strictly ordered mixed-sign gap cycles with ratio<2 and positive signed sum (e.g. m=5,k=8, g=[9,8,7,6,5], E=[1,0,-1,0,1]); they do not satisfy all physical lift and large-period hypotheses. In particular its ell=1 inverse lift has f=[1,1,2,2,1] but v=0 at wrap source 3. Do not infer closure from the new exact ordering alone. The next obligation is simultaneous full-shift integer lattice binding and physical valuation, or an independent upper bound on near-return Hamming distance. For 3x-1 the lift forcing signs and positive logarithmic product differ, and for 5x+1 the clock and prime in spacing change; neither result transfers without new proof. This is about each individual hypothetical low-amplitude cycle, not density of starting values or divergent orbits. No publication record or native receipt.
