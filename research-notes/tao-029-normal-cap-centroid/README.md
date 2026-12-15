# Robust four-anchor exclusion by normal-cap centroid and sparse support
Zach Sparks, falsIF.ai. Derivation and exact regression by GPT-6.2, 2026-12-15. Scoped supplementary theorem, not an unrestricted record, novelty claim, or native-certified result.

Let C be a finite set of unit vectors in R^5 with distinct-point dot products at most 1/2. Let e be a unit direction. All heights below are measured along e or -e, separately in each hemisphere.

## 1. Exact centroid inequality for a cap containing a distinguished point
Suppose x has height a in [t,1], with t>0, and there are n>=1 other points y_i of heights h_i>=t in the same cap. Put H=sum h_i, r^2=1-a^2, and let p,q_i be their orthogonal projections. Then
    x dot sum y_i <= n/2,
    ||sum y_i||^2 <= n(n+1)/2,
    ||sum q_i||^2 <= n(n+1)/2-H^2.
Whenever aH>n/2, Cauchy-Schwarz applied to p and sum q_i gives the exact necessary inequality
    (aH-n/2)^2 <= (1-a^2)(n(n+1)/2-H^2).
Equivalently, writing b=H/n,
    2n D(a,b) <= 1-a^2,
    D(a,b)=a^2/2-a*b+b^2-1/4.
If a*t>1/2 and D(a,t)>0, this implies
    n <= (1-a^2)/(2 D(a,t)).
Indeed aH-n/2 is positive and nondecreasing and the right-hand side of the first inequality is nonincreasing with H; alternatively D(a,b)-D(a,t)=(b-t)(b+t-a)>=0 because t>1/2 (forced by a*t>1/2). For other points strictly above t, D(a,b)>D(a,t) and the final n bound is strict when n>=1. This proof is dimension-independent and needs no finite sampling.

For t=1/sqrt(2), D(a,t)=(a*t-1/2)^2. Thus if all heights are strict, a distinguished point of height at least 2sqrt(2)/3 can coexist with at most one other strict high in its hemisphere, and a distinguished point at least (sqrt(6)+sqrt(2))/4 can coexist with none. These follow by substituting a*t=2/3 and a*t=(sqrt(3)+1)/4 respectively (the ratios are 2 and 1); the ratio decreases for larger a because its numerator decreases and its positive denominator increases. For general t and a*t>1/2, the condition
    a^2-a*t+t^2-3/4>0
implies n<1, hence no other point at height >=t. It is exactly the strict inequality a*t-sqrt((1-a^2)(1-t^2))>1/2. A distinguished point with a=t or a*t<=1/2 is not covered by this ratio argument.

## 2. Robust near-pole exclusion for nonorthogonal four-antipodal anchor pairs
Suppose C contains eight points ±u_i (i=1..4), whose Gram matrix G satisfies G>=lambda I for 4/5<lambda<=1. Let e be a unit normal to their span and put T=3/2-1/lambda>1/4, t=sqrt(T). For residuals x, define c=U^T x, h=e dot x, where U has columns u_i. Then each |c_i|<=1/2 and ||c||^2>=lambda(1-h^2). In any closed shared sign orthant of c and h for two residuals x,y of squared heights A,B<T, flip each shared sign for the scalar estimate
    (c_i-d_i)^2 <= 1/2-c_i^2-d_i^2.
This holds for c_i,d_i in [0,1/2] since c_i^2+d_i^2-c_i*d_i<=1/4, the maximum of a convex quadratic on the square attained at a vertex. In the original coordinates the squared projected distance equals (c-d)^T G^{-1}(c-d), bounded above by ||c-d||^2/lambda. Adding the same-sign normal squared distance gives
    ||x-y||^2 <= 2/lambda-2+2(A+B-sqrt(A*B))
              <= 2/lambda-2+2 max(A,B) < 1.
Thus at most 32 residuals have |h|<t (assign zeros to compatible bins). Distinct residuals require squared distance >=1. If n_+, n_- are the numbers with h>=t and h<=-t respectively, then
    |C| <= 40+n_+ + n_-.
Apply Section 1 separately in each cap to any distinguished point there. A sufficient exclusion condition is a distinguished point in each cap of heights a_+,a_- satisfying
    a_sigma > (t+sqrt(3(1-t^2)))/2.
For t>1/2, t<=1/sqrt(2), this upper root is below 1, at least t, and its product with t exceeds 1/2: at the upper root it equals (t^2+sqrt(3t^2(1-t^2)))/2 >1/2 since t^2>1/4. Therefore the previous condition n<1 applies and each cap contains exactly one point. Consequently |C|<=42. These distinguished points need not be an exact antipodal pair.

Three conservative rational subcases, each valid for the listed lambda and height or larger:
    lambda >= 19/20, a_+,a_- >= 49/50;
    lambda >= 9/10, a_+,a_- >= 199/200;
    lambda >= 5/6, a_+,a_- >= 999/1000.
They are checked using rational lower thresholds t0=2/3,3/5,6/11 respectively: t0^2<T, a0*t0>1/2, and a0^2-a0*t0+t0^2-3/4>0. Increasing a,t in [0,1] increases a*t-sqrt((1-a^2)(1-t^2)), so the checks transfer to the actual t and a. No assumption that every 43-code has these anchors or near-poles.

## 3. Orthogonal anchors: exact sparse support improves the near-pole test
For four orthogonal antipodal pairs, the earlier fractional orthant theorem (pinned companion STRICT_HEIGHT.md) gives |C|<=40+S, S counting STRICT |h|>1/sqrt(2). Thus unlike Section 2, the boundary points need not be counted as high. For an actual strict high x of height a and absolute projection coordinates r_i, let R=||r||, m=max r_i. For any other strict high y of height b>t=1/sqrt(2) in the same hemisphere, its absolute projection q satisfies q_i<=1/2, ||q||<t. Let
    M(r)=max {r dot q : 0<=q_i<=1/2, ||q||^2<=1/2}.
The exact value is
    M(r)=R/sqrt(2),                         if 2m^2<=R^2;
         (m+sqrt(R^2-m^2))/2,               if 2m^2>R^2.
The first formula follows by Cauchy-Schwarz with q=r/(sqrt(2)R), admissible by the stated maximum-coordinate test (R=0 handled separately). For the second fix q_j=z in [0,1/2] at a maximizing coordinate of r. The bound m*z+sqrt(R^2-m^2)*sqrt(1/2-z^2) increases up to z=1/2 when m>sqrt(R^2-m^2): its derivative is nonnegative there since z/sqrt(1/2-z^2)<=1. At z=1/2, the other q_i proportional to the remaining r_i attain the bound with norm 1/2 and all coordinates <=1/2; if the remaining norm is zero take all other q_i=0. This proves the support formula, including zeros.

If a/sqrt(2)-M(r)>=1/2, any other strict high in that hemisphere is impossible, because x dot y >= a*b-r dot q > a/sqrt(2)-M(r). This yields |C|<=42 when each hemisphere contains one such distinguished strict high. In particular if r is supported on one coordinate with magnitude <=1/3, then a=sqrt(1-R^2)>=2sqrt(2)/3 and M=R/2<=1/6, so the condition holds. This allows polar deviations up to arcsin(1/3) (~19.47 degrees) for such sparse projections versus 15 degrees under the direction-only test. This is a scoped improvement of that test, not a comparison with every prior geometric result.

Boundary control: x=(-1/3,0,0,0,2sqrt(2)/3) and y_1=(1/2,1/2,0,0,1/sqrt(2)), y_2=(1/2,-1/2,0,0,1/sqrt(2)) are unit, compatible with all eight orthogonal anchors and have all three mutual dots exactly 1/2. This attains the n=2 inclusive centroid bound and shows why the strict boundary convention matters. They are only a local cap configuration, not a 43-point witness.

## Evidence and limits
Run node verify.js. The exact integer regression checks the centroid algebra and monotonic transfer on rational inputs, all three near-pole certificates, the capped support upper bound on a finite grid, and exact local boundary/negative controls. These checks supplement the continuous proofs, not replace them. results.json is actual internal V8 execution, not an independent external replay.

Inherited strict occupancy: https://github.com/zpsparks2026/optimizationproblems/blob/b0e9913ac6ef83fe1526682e4059ad7e6d3341d0/research-notes/tao-029-orthant-height-rigidity/STRICT_HEIGHT.md . Previous nonorthogonal codimension count: https://github.com/zpsparks2026/optimizationproblems/blob/229982d5adfd1058c73dd4f9652014cf7f13dbe6/research-notes/tao-029-codimension-cap/README.md . Spherical-cap methodology: Barg and Musin, Codes in spherical caps, 2007, doi:10.3934/amc.2007.1.131; Rankin's classical simplex/orthoplex bounds. The elementary centroid inequality is not asserted novel. Unrestricted comparator: Tomar, October 27 2026, reports tau5<=43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/); Nyam-Osor November 20 2026 reports exclusion of six exact antipodal pairs (https://aixiv.online/abs/2611.02115). No third-party data copied, no unrestricted 42, native admission/execution, Governor release, full kernel certification or independent verification claimed.
