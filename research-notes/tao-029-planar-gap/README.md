# Planar residual exclusion by projective angular gaps

Zach Sparks — falsIF.ai, 20 December 2026. Research assisted by GPT-6.2; earlier harmonic-energy arguments and Claude review are acknowledged, in particular the [10 December scoped exclusion note](https://github.com/zpsparks2026/optimizationproblems/tree/research-notes/tao-029-scoped-exclusion-20261210/research-notes/tao-029-scoped-exclusion). Conventional exact computational proof for the scope below. Not an unrestricted kissing-number improvement, priority claim, independently refereed result, or full Lean/native certification. No Governor release is claimed.

**Theorem.** There do not exist unit vectors x_1,...,x_18 and r_1,...,r_5 in R^5 with |x_i·x_k| <= 1/2 for i != k and |x_i·r_j| <= 1/2 for all i,j, if the five r_j lie in a common two-dimensional subspace P and their unoriented directions have maximum cyclic gap at most 48 degrees on the projective circle of circumference 180 degrees. Coincident unoriented directions are allowed; no residual-residual dot hypothesis is needed. In particular this excludes the indicated rank-two residual family of 41-point kissing configurations with 18 exact antipodal pairs. It is not a bound on arbitrary 41- or 43-point configurations.

## 1. Exact harmonic energy

Let A(v)=vv^T-I/5. For unit v define the symmetric traceless tensor H(v)=v^⊗4-(1/9)sym6(delta⊗v⊗v)+(1/63)sym3(delta⊗delta), with the six pair positions and three pair partitions respectively. Contracting a pair of indices gives vv^T, 9vv^T+delta and 7delta for the three unscaled terms, so H is traceless. Its inner product against H(w) equals its contraction against w^⊗4, namely t^4-(2/3)t²+1/21 where t=v·w. Thus
f(t)-1/28=(5/12)<A(v),A(w)>+<H(v),H(w)>, f(t)=t^4-t²/4.
Use weight 1 on each x_i and 2/5 on each r_j. Set M=sum x_i x_i^T+(2/5)sum r_j r_j^T and K=sum H(x_i)+(2/5)sum H(r_j). Total weight is 20; sum squared weights is 94/5. The ordered-pair identity, including diagonals, has diagonal contribution (3/4)(94/5) and subtracts 400/28. The x-x and x-r off-diagonal terms are nonpositive, so
(5/12)||M-4I||_F²+||K||² <= -13/70+(8/25)sum_{j<k} f(r_j·r_k).   (1)

For planar angles theta_j modulo pi, f(cos theta)=(2+3 cos(2 theta)+cos(4 theta))/8. Writing S_l=sum_j exp(i l theta_j), the residual sum in (1) is 5/4+(3/16)|S_2|²+(1/16)|S_4|². Hence the RHS is 3/14+D, where D=(3/50)|S_2|²+(1/50)|S_4|². This identity uses the actual weighted signs, not an assumption that particular residual edges have absolute dot <=1/2.

## 2. Uniform projection cap and energy lower bound

Write q_i=||P x_i||², z=sum q_i. The gap hypothesis places some residual line within 24 degrees of the direction of P x_i. Thus |x_i·r_j| >= sqrt(q_i) cos(24 degrees); the case q_i=0 is immediate. The exact checks below show cos(48 degrees)>2/3, so cos²(24 degrees)>5/6. The signed constraints give q_i<3/10=:T when q_i>0, and q_i<=T in all cases.

Since tr M=20 and the residuals lie in P, tr(PM)=z+2. In an orthonormal basis adapted to P and its orthogonal complement, Cauchy-Schwarz on the two diagonal blocks (and nonnegative off-diagonal squares) gives ||M-4I||² >= (1/2+1/3)(6-z)². Let J be the average H(u) over a unit circle in P. The elementary circle averages E[(u·v)²]=p/2 and E[(u·v)^4]=3p²/8, p=||P v||², imply <J,H(v)>=3p²/8-p/3+1/21 and ||J||²=5/56. Equivalently average the five equally spaced unit vectors, since trigonometric polynomials of degree <=4 have the same average there. As p_i²<=T p_i and p(r_j)=1,
<J,K> <= 29/28 + (3T/8-1/3)z.
Cauchy-Schwarz, retaining only a negative upper bound where applicable, shows
(5/12)||M-4I||²+||K||² >= a(6-z)² + b min(u+c z,0)²,
where a=25/72, b=56/5, u=29/28, c=3T/8-1/3. Here 0<=z<=18T=27/5. On z<=-u/c the first term decreases, and on z>=-u/c the quadratic is minimized at z*=(6a-bcu)/(a+bc²)=55740/10721. Exact checks place -u/c<z*<27/5<6. Thus the universal lower bound is L=54675/150094, with L-3/14=1608/10721.

## 3. Complete angular domain certificate

List the five gaps g_i around the unoriented circle in cyclic order. They lie in [0,48] degrees and sum to 180. Every unordered pair has circular difference, up to sign modulo 180, either g_i or g_i+g_(i+1); these ten pairs are enumerated once by those two lists even if directions coincide. The harmonic deficit is therefore
D=2/5 + sum over those ten angles of (2 cos²(2 theta)+3 cos(2 theta)-1)/25.

The accompanying check.py certifies D<=149/1000 over the entire continuous closed domain, not merely sampled gaps:
- Enclose pi using Machin's identity and alternating rational arctangent series. For cos(2 theta) fold theta to [0,90] degrees and use monotonicity and alternating Taylor tail bounds at rational argument endpoints. Terms of the tail decrease since the argument is <pi<4. Round outwards to an integer denominator 10^9.
- Begin with [0,48]^5. Tighten each coordinate and each adjacent-pair interval using the exact sum 180. This cannot delete any feasible point. The quadratic 2c²+3c-1 is convex, hence its maximum on an enclosing interval is bounded by the maximum of its endpoint values. For intervals crossing 90 degrees include cos(180 degrees)=-1 in the lower endpoint.
- Accept a closed box only if its rational upper bound for D is <=149/1000; otherwise split a widest gap at a grid midpoint into two closed boxes with common boundary. An unresolved unit-grid box is an error, not an accepted leaf. The successful run visits 18,811 nodes with 9,406 closed leaves, zero empty leaves and maximum leaf upper 1862483046480367929/12500000000000000000. The integer grid (1/16 degree) specifies interval endpoints, not a restriction on actual angles.
- independent.py uses direct f(cos theta), different trigonometric intervals, grid 1/20 degree, and four free gaps with the fifth inferred from the exact sum. It independently covers the same domain (18,745 nodes, 9,373 closed leaves). Its 50-degree negative control gives a strict lower bound above 149/1000 and is not claimed as a geometric counterexample.

Thus (1) implies L<=3/14+149/1000, contrary to the exact positive gap L-3/14-149/1000=10571/10721000. This completes the theorem. The conventional proof consists of the analytic identities, the universally covering interval algorithm and the successful exact replay. Finite diagnostic tests alone would not suffice.

## 4. Relation to frozen L27 and limitations

The frozen .043 vector radius is unchanged; this is a different residual-space condition (planar, projective gaps), not a larger vector-ball assertion. For example, residual angles 0,60,132,204,276 degrees satisfy the kissing pair separations and have sorted projective gaps 24,36,36,36,48. Their 84-degree pair has dot in (0,.11); ideal regular-pentagon off-diagonal dots are (sqrt(5)-1)/4>.309 or -(sqrt(5)+1)/4<-.809. The dot discrepancy exceeds .086 for either ideal value, so no relabelling and common rotation can put these residuals within .043 of the ideal pentagon. This demonstrates coverage outside the frozen ball, not a claim of improvement over all earlier criteria or all rank-two results. The theorem does not exclude residuals of rank >2 or all planar gap configurations.

Run python3 check.py and python3 independent.py (standard library only); expected results are in results.json. No third-party raw data are used or redistributed. Prior harmonic arguments are cited above. The relevant unrestricted comparator remains Tomar's reported exact upper bound 43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/), and Tao's catalogue (https://teorth.github.io/optimizationproblems/constants/29a.html) still lists 40–44 on 20 December 2026. No qualifying unrestricted improvement, catalogue entry, independent external verification, full kernel proof, native execution receipt or Governor disposition is asserted. Owner-authorized scoped human publication under v1.3; independent native review pending.
