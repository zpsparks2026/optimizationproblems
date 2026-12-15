# Approximate-antipodal four-frame plus two normal caps
Zach Sparks, falsIF.ai. GPT-6.2 derivation and exact rational regression, 2026-12-15. Scoped conventional theorem with no exact-antipodality hypothesis. Not an unrestricted record.

Let C be a finite kissing configuration on S^4. Suppose eight distinct anchor points are organized into four ordered pairs (p_i,q_i), not necessarily antipodal. Define m_i=(p_i+q_i)/2, d_i=(p_i-q_i)/2, s_i=||m_i||, u_i=d_i/||d_i||. Since anchors are distinct, ||d_i||>0, and ||d_i||^2=1-s_i^2. Assume the u_i span four dimensions, their Gram matrix G>=lambda I (lambda>0), and e is a unit normal. Put
    Q=sum_i (1/2+s_i)^2/(1-s_i^2),
    T=3/2-Q/lambda.
Assume Q/lambda<5/4 (so 1/4<T<=1/2), and that there are two further points in opposite normal hemispheres, of absolute heights a_+,a_- satisfying
    a_+,a_- > (sqrt(T)+sqrt(3(1-T)))/2.
Then |C|<=42. All ten distinguished points may be nonantipodal. More generally the separate centroid cap counts in README.md apply with t=sqrt(T), and if their total upper bound is at most two, the same conclusion holds.

Proof: for each residual x, p_i dot x<=1/2 and q_i dot x<=1/2 imply |d_i dot x|<=1/2-m_i dot x<=1/2+s_i. Thus normalized anchor coordinate c_i=u_i dot x lies in [-M_i,M_i], M_i=(1/2+s_i)/sqrt(1-s_i^2). Given two residuals with shared anchor and normal coordinate signs and squared normal heights A,B<T, their same-sign cap coordinate differences satisfy
    (c_i-c'_i)^2 <= 2 M_i^2-c_i^2-c'_i^2.
The scalar inequality follows on the square [0,M_i]^2 from the maximum of the convex function c_i^2+c'_i^2-c_i*c'_i at its vertices. The normalized Gram inverse bound gives projected squared distance <=(2Q-||c||^2-||c'||^2)/lambda. Each cap-coordinate norm squared is at least lambda times the original squared projected norm. Including the normal coordinate yields
    ||x-y||^2 <= 2Q/lambda-2+2(A+B-sqrt(A*B))
              <= 2Q/lambda-2+2 max(A,B) < 1.
Therefore at most 32 residual points are below the strict normal threshold t=sqrt(T), by assignment to 32 sign bins, even with zeros. The trace of G is four so lambda<=1, and Q>=1, proving T<=1/2. For t>1/2, each of the two distinguished opposite-side high points excludes every other point in its corresponding inclusive high cap by the exact two-point normal cap criterion of README.md (equivalently a*t-sqrt((1-a^2)(1-t^2))>1/2). Consequently at most two high residuals exist. Add eight anchors, 32 low residuals and two high residuals to get 42. The argument is continuous and requires no assumed universal approximate-anchor existence.

A frame normalization variant: replace u_i by any positive multiples w_i*u_i. Use corresponding caps w_i*M_i, Q_w=sum w_i^2*M_i^2 and the smallest eigenvalue lambda_w of their Gram. The proof applies verbatim with Q_w/lambda_w; rescaling all w_i by the same factor has no effect. If u_i is divided by M_i, all caps are one and T=3/2-4/lambda_w. This may help with unequal pair offsets, without a claim of optimal scaling.

## Three exact rational parameter subcases
For all four s_i at most s0, and G>=lambda0 I, the following conservative height thresholds are sufficient on both hemispheres. The rational t0 in the table is strictly below sqrt(T).
    s0=1/40, lambda0=19/20, t0=29/50, a0=249/250.
    s0=1/20, lambda0=99/100, t0=13/25, a0=9999/10000.
    s0=1/50, lambda0=19/20, t0=3/5, a0=497/500.
In each row check T0=3/2-4(1/2+s0)^2/((1-s0^2)*lambda0)>t0^2>1/4, a0*t0>1/2 and a0^2-a0*t0+t0^2-3/4>0. The cap function M_i increases with s_i, and the strict two-point exclusion expression increases in both a and t, so these exact rational checks transfer to all stated real parameters.

## Explicit no-exact-antipode anchor control
Take s=200/10001, c=9999/10001, r=25/313 and a=312/313. The eight p_i,q_i=±c e_i+s e_5 and two x_±=r e_1±a e_5 are all distinct unit vectors and form a valid ten-point local kissing configuration; all 45 pair comparisons pass exact rational arithmetic. No two of these ten are antipodes. The normalized u_i=e_i have G=I, s<1/40, and a>249/250. Thus the first rational subcase applies to every five-dimensional kissing configuration containing them, not just exact-antipodal codes. This is a local anchor control, not a new lower-bound construction or a proof that a general code contains these anchors.

## Evidence and prior work
Run node verify_approx.js for exact rational margins, independent cross-multiplied unit/pair checks, and no-antipode control; results_approx.json records actual internal V8 execution. The continuum proof is above; finite tests are supplemental. This is an extension of the nonorthogonal exact-pair cap count in README.md at 48d5d6ae6a999066ad45f8a5117fa32d7fa54def. Related earlier five-frame orthant and propagated cap arguments (different hypotheses): https://github.com/zpsparks2026/optimizationproblems/blob/ea85086a4e9f8bcb3d94f152bce7e0720ba4316c/research-notes/tao-029-scoped-exclusion/FIVE_FRAME_PROPAGATION.md ; no assertion this new scope is disjoint from all earlier criteria or novel in the literature. Spherical cap methods: Barg and Musin (2007), Rankin. Tomar October 27 2026 reports unrestricted tau5<=43; Nyam-Osor November 20 2026 excludes six exact pairs. No unrestricted improvement or catalogue submission, native receipt, Governor disposition, full kernel proof or independent verification. No third-party data copied.
