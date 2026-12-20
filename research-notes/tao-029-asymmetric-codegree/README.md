# Sharp asymmetric two-anchor negative-cap codegrees in R^5

Zach Sparks — falsIF.ai — December 19, 2026 (Central time; December 20 UTC).
Mathematical derivation and diagnostics with GPT-6.2. Conventional scoped theorem; independent native admission, execution and external review pending. No claim of novelty, unrestricted kissing-number improvement, catalogue submission or Governor release.

This strengthens our [December 19 symmetric theorem](https://github.com/zpsparks2026/optimizationproblems/tree/fb348938740989c540087d3f98287c0cb9c9dc33/research-notes/tao-029-two-anchor-codegree): unequal thresholds are permitted and the common minimum threshold is lowered from 3/5 to 9/16. The proof uses classical Delsarte positive kernels and Rankin simplex/orthoplex arguments, with a self-contained cubic certificate below.

## Exact theorem

Let C be a finite set of unit vectors in R^5 with distinct-point inner products <=1/2. Fix ordered distinct anchors u,v with t=u·v and thresholds h,k in [9/16,1]. Count z other than the anchors with -u·z>=h and -v·z>=k. For t=-1 the count is zero. For -1<t<=1/2 put G=[[1,t],[t,1]], d=(h,k), and q=d^T G^-1 d=(h^2+k^2-2thk)/(1-t^2). The sharp maximum over such codes with those fixed anchors is

* 6 if q<=1/2;
* otherwise max({0} union {m in {1,2,3,4}: q<=(m+1)/(2m)}).

If either or both height constraints are strict, replace the q comparisons by strict comparisons. No extra hypothesis on t is imposed. For example t=1/2, h=3/5, k=4/5 gives q=52/75 and cap 2, whereas replacing both thresholds by 3/5 gives cap 6.

### Upper bound

Set L=9/16. For height vectors a=(-u·z,-v·z), b for another neighbor, let A=a^T G^-1 a, B=b^T G^-1 b, P=a^T G^-1 b. Coordinates lie in [L,1], and G^-1 a and G^-1 b have positive coordinates since a_i-t a_j>=L-1/2>0 for t>=0 (immediate if t<0). Thus P is coordinatewise increasing and P>=q>=Q=2L^2/(1+t)>=27/64. Projections onto the anchor plane have squared norms A,B and mutual product P, and residuals have squared norms 1-A,1-B and mutual product <=1/2-P.

If P<=1/2, monotonicity also gives P>=L(a_1+a_2)/(1+t), and the analogous bound for b. It follows that t>=17/64, a_1+a_2 and b_1+b_2 <=(1+t)/(2L)<=4/3, each coordinate <=37/48, and |a_1-a_2|,|b_1-b_2|<=5/24. Using
A=(a_1+a_2)^2/[2(1+t)]+(a_1-a_2)^2/[2(1-t)]
we obtain A,B<=16/27+25/576=1099/1728<1. The same inequalities hold along any coordinatewise decreasing path to (L,L),(L,L) since P stays <=1/2. If there are at least two neighbors, none can have zero residual: such a pair would have inner product P<=1/2 and hence both A,B<1, a contradiction.

For normalized residual directions in R^3, if P>1/2 their inner product is negative. Otherwise it is at most F=(1/2-P)/sqrt((1-A)(1-B)). The derivative in a_i has sign equal to that of -(G^-1 b)_i(1-A)+(1/2-P)(G^-1 a)_i. Multiply by 1-t^2>0. In the P<=1/2 region its numerator is bounded above by
-(17/96)(1-1099/1728)+(5/64)(37/48)=-703/165888<0,
because b_i-t b_j>=17/96 and a_i-t a_j<=37/48. The same holds in b_i. Along the decreasing path F therefore cannot decrease. At the lower corner its value is (1/2-Q)/(1-Q)<=5/37. Hence ALL normalized residual pairwise products are <=s=5/37.

### Self-contained cubic cardinality certificate

For x in [-1,s], f(x)=(x+5/6)^2(x-s)<=0. In the Legendre basis P0=1, P1=x, P2=(3x^2-1)/2, P3=(5x^3-3x)/2 its coefficients are
(5/12, 7121/6660, 340/333, 2/5), all positive. For unit vectors r_i in R^3, each sum over i,j of P_l(r_i·r_j) is nonnegative. For l=1 use the squared sum; l=2 use the squared Frobenius norm of sum_i(r_i r_i^T-I/3) times 3/2. For l=3 let T(r)_{abc}=r_a r_b r_c-(r_a delta_bc+r_b delta_ac+r_c delta_ab)/5. Direct contraction gives <T(r),T(w)>=(r·w)^3-3(r·w)/5, so P3 is 5/2 times this tensor Gram kernel. l=0 is constant. Consequently for m residual directions, (5/12)m^2 <= sum f(r_i·r_j)<=m f(1), yielding m<=3872/555<7. Thus m<=6.

If q>1/2 then all residual pairwise products are strictly negative. More than four vectors in R^3 have a nontrivial affine dependence; the positive and negative sides would give the same vector as positive combinations of disjoint supports, whose inner product is negative, contrary to its squared norm. Hence at most four. For any positive count m, take the mean of the neighbors. Its height vector is coordinatewise >=d and hence its projection squared norm is >=q by the same coordinatewise monotonicity of a^T G^-1 a. The squared norm of that mean is <=(m+1)/(2m) by summing the pairwise bounds. This proves q<=(m+1)/(2m), including m=1. Opposite anchors cannot have a common negative-height neighbor.

### Attainment and endpoints

Take the anchor-plane vector p with heights d, explicitly p=-(G^-1 d)_1 u-(G^-1 d)_2 v, so ||p||^2=q. For q<=1/2 attach the six signed orthogonal unit directions in the 3D complement: z=p+sqrt(1-q)r. Their mutual inner products are <=q. For admissible m>=2 and q>1/2 use a regular simplex of m residual directions, with mutual product -1/(m-1). The resulting mutual products are q-(1-q)/(m-1)<=1/2. For m=1 take any residual direction (or p alone at q=1). If no neighbor is admissible, the anchor pair alone attains zero. For strict inequalities any nonempty finite set has a strictly larger minimum height in each strict coordinate, with the others unchanged; q increases strictly since G^-1 d has positive coordinates. Conversely any strict q comparison permits a sufficiently small height increase in exactly those strict coordinates, by continuity. A strict height equal to 1 is impossible and the formula also gives zero there. This proves sharpness including mixed strict/weak endpoints.

## Exact mixed-threshold four-point transfer

Define for each unordered anchor pair with a fixed orientation (or sum over both orientations) A_x and B_x as binary indicators that x meets two chosen height pairs. Let c_A,c_B,c_I count A, B and their intersection, and D_x=A_x+B_x-A_x B_x denote their union with count c_D. Let M_A,M_B be the sharp caps above, and M_0 the cap at coordinatewise minimum heights (weak if necessary). Since D is contained in this relaxed cap, c_D<=M_0. For all anchors,
c_A(c_D-1)<=(M_0-1)c_A
and c_A c_B-c_I<=M_B c_A-c_I. The analogous inequalities with A,B exchanged also hold. These are exact ordered distinct-incidence counts, not assumptions of independence.

For each unordered quartet containing anchor pair p, with complementary x,y, use the row
w_p[(M_0-1)(A_x+A_y)-(N-3)(A_x D_y+A_y D_x)]>=0 **after summing** over all quartets/anchor pairs, with nonnegative anchor-dependent weight w_p. Each single incidence occurs N-3 times and each ordered distinct pair once, so the total equals (N-3) sum_p w_p c_A(M_0-c_D)>=0. A second row replaces the first term by M_B(A_x+A_y)-(I_x+I_y) and the ordered pair term by A_x B_y+A_y B_x; the total equals (N-3) sum_p w_p c_A(M_B-c_B)>=0. Neither row is asserted pointwise on individual quartets. N>=4. For symmetric codegree the preceding published row is recovered. In physical measure implementations sum both anchor orientations unless using a fixed labelled convention.

For fixed rational h,k, each branch comparison q<=c is exactly
c t^2-2hk t+h^2+k^2-c<=0 on -1<t<=1/2, with strict sign for strict heights. These quadratic cuts supply exact semialgebraic partitions; do not assign sampled-bin coefficients across boundaries. No completed global separating dual is claimed.

## Reproduction and scope

Run node check.mjs; compare observed.json. The exact arithmetic checks are diagnostics; the preceding universal proof supplies the argument. No third-party dataset redistributed. The external benchmark remains [Tomar's reported 43](https://www.mefyi.com/papers/kissing-numbers-five-seven/) versus [Tao's listed 44](https://teorth.github.io/optimizationproblems/constants/29a.html). This theorem does not establish 42 or qualify for an unrestricted catalogue record.
