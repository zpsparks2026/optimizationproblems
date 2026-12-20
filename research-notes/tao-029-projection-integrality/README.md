# Projection integrality excludes near-planar residuals in dimension five

Zach Sparks — falsIF.ai, 20 December 2026. Research assisted by GPT-6.2. This is a conventional, scoped exact proof, not an unrestricted kissing-number bound or a claim of independent review, priority, full kernel/native certification or Governor release. It builds on our [earlier harmonic argument](https://github.com/zpsparks2026/optimizationproblems/tree/c0f66c170adac26aff2079c42ff6eda2ea6394df/research-notes/tao-029-planar-gap), and the earlier GPT/Claude planar residual analysis (including internal L30–L32). The prior L32 candidate had spectral tail cutoff 1/(2*10^16); the proof below replaces that much smaller cutoff without assuming a strict C5 graph or using positive residual weights.

**Theorem 1.** If x_1,...,x_18 are unit vectors in R^5 and |x_i·x_j|<=1/2 for distinct i,j, then for every two-dimensional linear subspace P, at least one x_i satisfies ||P x_i||^2>667/2000.

**Theorem 2.** If additionally r_1,...,r_5 are unit vectors, |x_i·r_j|<=1/2 and r_j·r_k<=1/2 for distinct j,k, then for the residual Gram matrix G (eigenvalues descending), lambda_3+lambda_4+lambda_5>1/10^8. In particular no five coplanar residuals are possible. These hypotheses apply to a 41-point kissing configuration with 18 exact antipodal pairs and five other points. They do not hold for all hypothetical 41- or 43-point configurations.

## 1. Harmonic-energy upper bound

Set A(v)=vv^T-I/5 and H(v)=v^tensor4-(1/9)sym6(delta tensor v tensor v)+(1/63)sym3(delta tensor delta), where sym6 sums the six pair positions and sym3 the three pair partitions. The pairwise trace of the unscaled terms is respectively vv^T, 9vv^T+delta, and 7delta, so H is traceless. Contract H(v) with H(w) using tracelessness: the result is t^4-(2/3)t^2+1/21, t=v·w. The identity
t^4-t^2/4-1/28=(5/12)<A(v),A(w)>+<H(v),H(w)>
follows since <A(v),A(w)>=t^2-1/5.

Write M=sum_i x_i x_i^T, K=sum_i H(x_i). In the ordered-pair sum the 18 diagonal terms of t^4-t^2/4 equal 3/4; off-diagonal terms are nonpositive under the signed constraints. Consequently
(5/12)||M-(18/5)I||_F^2+||K||^2 <= 18*(3/4)-18^2/28 = 27/14 = R.   (1)

## 2. Projection cap with discrete moment correction

Suppose q_i=||P x_i||^2<=T=667/2000 for all i. Let z=sum q_i, z0=36/5, u=6/7, a=25/72, b=56/5, c=3T/8-1/3. Block trace Cauchy-Schwarz, using ranks 2 and 3 and total trace 18, gives (5/12)||M-(18/5)I||^2>=a(z-z0)^2.

Average H(v) over the unit circle in P to obtain J. Circle averages of squared and fourth inner products are q/2 and 3q^2/8. Thus <J,H(x_i)>=3q_i^2/8-q_i/3+1/21 and ||J||^2=3/8-1/3+1/21=5/56. Define s=sum_i q_i(T-q_i). It follows that <J,K>=u+c z-3s/8.

For a fixed sum z in [kT,(k+1)T], k=0,...,17, the minimum possible s is r(T-r), r=z-kT. Proof: if two q_i lie strictly between 0 and T, shift mass between them at constant sum until one reaches an endpoint; concavity of q(T-q) allows an endpoint choice not increasing s. Repeating leaves at most one fractional coordinate; the claimed value follows, including both endpoints. Hence
<J,K> <= h(z)=u+c z-(3/8)(z-kT)((k+1)T-z).
For z<=9/2 the first term alone is at least a(z0-9/2)^2>R. For z>=9/2, c<0 and u+c*(9/2)<0; h(z)<0. By Cauchy-Schwarz, ||K||^2>=b*h(z)^2. It is therefore enough to prove
a(z-z0)^2+b*h(z)^2-R>0
on the five nonempty intervals [max(9/2,kT),(k+1)T].

The included exact rational certificate check.py splits each interval into 100 equal closed intervals. On z=l+(h-l)t, 0<=t<=1, it constructs power coefficients g_j of the degree-four polynomial, then its degree-four Bernstein coefficients beta_i=sum_{j<=i}g_j*C(i,j)/C(4,j). The Bernstein basis is nonnegative and sums to one, hence positivity of all coefficients proves positivity throughout the real interval. All 2500 coefficients are positive, minimum 11348882669/7500000000000. Independent.py instead uses the concavity of r(T-r), monotonicity of the trace term, and direct rational interval lower bounds, adaptively covering all five intervals (87 nodes, 46 leaves, minimum lower margin 4062994973887/23040000000000000, max depth 9). Every leaf is certified, not a sampled grid. This contradicts (1), proving Theorem 1. For comparison T=167/500 at z=16T yields negative scalar margin -147466831/29296875000; this is a limitation of the scalar certificate, not a physical configuration.

## 3. Angular and spectral transfer

Suppose the residual spectral tail is <=epsilon=1/10^8. Choose P to be a top two-dimensional eigenspace of sum_j r_j r_j^T (complete the eigenspace if rank is smaller). Nonzero eigenvalues equal those of G, so sum_j ||(I-P)r_j||^2<=epsilon. Normalize P r_j to unit u_j. Each ||r_j-u_j||^2=2(1-||P r_j||)<=2epsilon/(2-epsilon), using sqrt(1-epsilon)>=1-epsilon. This is <(101/10^6)^2.

For distinct j,k, Cauchy-Schwarz on the perpendicular parts gives u_j·u_k<=(1/2+epsilon)/(1-epsilon). Put delta=1/10^7 radians. Since cos(pi/3-delta)>=1/2+(4/5)(delta-delta^3/6)-delta^2/4>(1/2+epsilon)/(1-epsilon) (exact rational check), the signed angular separations are at least pi/3-delta. Sort the five signed planar angles and take their cyclic gaps. All gaps are at least pi/3-delta, summing to 2pi. Increase each gap below pi/3 to pi/3 and remove the same total amount from gaps above pi/3; the latter have adequate excess since 2pi>5pi/3. The total moved is <=5delta, and every prefix changes by at most 5delta. Keeping the initial angle fixed gives repaired planar vectors v_j with signed gaps >=pi/3, each distance ||u_j-v_j||<=5delta by the chord bound. Thus ||r_j-v_j||<E=102/10^6.

For five signed planar angles with gaps 60 degrees+a_i, a_i>=0 and sum a_i=60 degrees, rotate to make the first angle zero. Their projective angles modulo 180 degrees in sorted order are
0, a_0+a_1+a_2, 60+a_0, 60+a_0+a_1+a_2+a_3, 120+a_0+a_1.
The weak ordering follows from nonnegative a_i and their sum. The five cyclic gaps are 60 minus sums of two of the a_i, so all are <=60 degrees, including coincident lines. Each projective direction therefore lies within 30 degrees of some v_j. For any x_i with nonzero projection, this implies max_j |x_i·v_j| >= sqrt(q_i)*sqrt(3)/2. On the other hand |x_i·v_j|<=1/2+E by the signed constraints and the distance bound. Thus q_i<=(4/3)(1/2+E)^2=62525502601/187500000000<667/2000, and the same holds trivially if q_i=0. Theorem 1 contradicts this. This proves Theorem 2 including the boundary.

## Scope and reproducibility

Run python3 check.py and python3 independent.py (standard library only). The first validates the polynomial and all transfer constants; the second independently validates the full scalar interval positivity. No external data or optimizer is required. These are separate arithmetic implementations in the same research workflow, not external independent validation. No raw third-party materials are redistributed. Related work includes [Nyam-Osor's reported structural results](https://aixiv.online/abs/2611.01607), which concern antipodal counts; the present result is a projection/spectral restriction at fixed paired structure. [Tomar](https://www.mefyi.com/papers/kissing-numbers-five-seven/) reports the unrestricted upper bound 43; [Tao's catalogue](https://teorth.github.io/optimizationproblems/constants/29a.html) lists 40–44 on 20 December 2026. No unrestricted improvement or catalogue submission is made. Independent native review is requested; no execution receipt or release is implied.
