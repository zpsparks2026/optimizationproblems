# Sharp five-eigenvalue moment hull and branch-safe spectral cuts
Zach Sparks — falsIF.ai. 2026-12-11. GPT independent analytical audit of the old S39/L48 centered spectral relaxation; not a new kissing-number bound, not native/kernel certification, not a priority or novelty claim. No competing wedge search undertaken.

## Theorem
For any five real numbers z_i with sum zero, write q_j=sum_i z_i^j. If q2>0 set s=q3/q2^(3/2), k=q4/q2^2. The convex hull of the possible (s,k) is exactly the trapezoid with vertices
(±3/sqrt(20),13/20), (±1/sqrt(30),7/30).
Consequently
7 q2^2 <= 30 q4, 20 q4 <= 13 q2^2, 20 q3^2 <= 9 q2^3,
and q4 >= (17/20) sqrt(q2) |q3| + (39/500) q2^2.
All extend to q2=0. The separate quartic constants are sharp for trace-zero five-eigenvalue spectra (not necessarily spectra of kissing configurations).

## Conventional proof
By scaling, take q2=1. The centered unit sphere in the zero-sum hyperplane is compact and smooth. At a stationary point of k+alpha s, the coordinates solve the cubic
4x^3+3alpha x^2-2lambda x-nu=0.
The two constraints have independent gradients since a nonzero centered vector cannot be constant. If there are three distinct occupied roots a<b<c, the derivative of this cubic is positive at a,c and negative at b. A tangent vector supported on two equal coordinates with entries +1,-1 respects both constraints to first order. The constrained second variation is twice that derivative; therefore at a maximum the two outer roots cannot be repeated, and at a minimum the middle root cannot be repeated.

For the separate maximum of k take alpha=0. The only three-root maximum pattern is (1,3,1); the cubic root sum and coordinate sum force b=0, a=-c, and k=1/2. For the separate maximum or minimum of s, the analogous Lagrange polynomial is quadratic, so only two distinct values occur. For any two-root pattern with multiplicities p,5-p, rescale the centered integer vector with p entries 5-p and 5-p entries -p. Direct sums give (s^2,k)=(9/20,13/20) for p=1,4, and (1/30,7/30) for p=2,3. This establishes the stated upper and skewness limits.

For the lower hull it suffices by sign symmetry to minimize k+alpha s for alpha>=0, choosing s<=0. The only three-root minimum patterns are (3,1,1), (2,1,2), and (1,1,3). Since a+b+c=-3alpha/4:
* (3,1,1) would force a=3alpha/8>=0, impossible with zero sum and three distinct roots.
* (2,1,2) forces b=-3alpha/2<=0. From a+c=-b/2 and a^2+c^2=(1-b^2)/2, a<=b<=c implies b^2<=2/15. Expansion gives s=15b^3/8-3b/4, which is strictly positive for b<0 in this range; this contradicts the chosen sign when alpha>0. For alpha=0, b=0 and k=1/4>7/30, so it is not a minimum.
* (1,1,3) forces c=3alpha/8>0. Then a+b=-3c, ab=(12c^2-1)/2, and a<b<c implies 1/20<c^2<2/15. Expansion gives s(c)=30c^3-9c/2 and k(c)=1/2+6c^2-60c^4. On this interval s'(c)>0 and dk/ds=-8c/3 is strictly decreasing. Hence k is strictly concave as a function of s along this feasible curve; k+alpha s cannot take a global minimum in its interior. Its endpoints are the two-level patterns (1,4) and (2,3).
Thus every lower supporting linear functional attains its minimum at one of the four listed spectra. Together with the upper horizontal support and the skew bounds, this proves the exact convex hull. All four vertices are attained. The rational affine cut k>=(17/20)|s|+39/500 follows by checking the two positive-skew vertices: both differences are positive, as the exact squared comparison in the replay shows. This is not a grid proof; the grid is an adversarial control only.

## Transfer to the frame and the four-point relaxation
For C of N unit vectors in R^5, let F=sum xx^T and H=F-(N/5)I. Use all five real eigenvalues of H, including those from zero eigenvalues of F. Write p_j=tr(F^j), m=N/5. Then q2=p2-N^2/5, q3=p3-3m p2+2Nm^2, q4=p4-4m p3+6m^2 p2-3Nm^3, and q2^2=p2^2-2N^2 p2/5+N^4/25. Each p_j is an ordered closed walk of length j on the Gram matrix of the code. p2^2 is a product of two length-two closed walks and uses at most four distinct vertices. In particular these four expressions are affine in the empirical four-subset distribution: sum each term inside every four-subset containing its r distinct vertices with weight 1/binom(N-r,4-r). This counts each ordered global term exactly once. Exact lifting on D5 root subsets is replayed below.

In a branch L<=q2<=U, for any rational r>=0 with r^2<=L, the theorem yields valid affine inequalities in the lifted moments e2=E q2, e3=E q3, e4=E q4, e22=E q2^2:
* 7 e22 <= 30 e4 <= (39/2) e22, equivalently e4 in [7e22/30,13e22/20].
* e4 >= ±(17r/20)e3 + (39/500)e22 (both signs).
* e4 <= (13U/20)e2.
* if a>=0 and a^2>=9U/20, then ±e3<=a e2.
* e22 <= (L+U)e2-LU follows by averaging (q2-L)(U-q2)>=0; do not replace e22 by e2^2.
These are valid for mixtures of actual codes supported in the branch, as well as individual codes. The original S39 lower/upper constants 1/5 and 4/5 were valid but weaker. For a hypothetical 43-point kissing configuration, conditional on the inherited proved variance cap U=9649499849332599/800000000000000, the new fourth-moment slope is 125443498041323787/16000000000000000 and a=233/100 is admissible. On branch q2>=4 take r=2, giving e4 >= ±(17/10)e3+(39/500)e22.

The synthetic normalized moment triple q2=1, q3=9/20, q4=41/100 with q2^2=1 satisfies the old S39 basic moment/localizer PSD matrices (U=1) and even the sharp separate ranges, but violates the new joint line by 101/2000. This demonstrates strict strengthening of those spectral constraints, not a witness of the complete BV/pair relaxation. The prior L48 pseudomarginal still passes the two sharpened quartic inequalities; no claim that they refute it. They do not exclude N=43; continuum dual positivity and complete branch coverage remain open.

## Reproduction, provenance and scope
Run node rank_moment_replay.js. Exact integer spectra, extremal examples, three stronger false-constant controls, synthetic moment control, exact four-subset transfer, and the prior L48 quartic replay (inherited S39/L48 author-derived moments, owner-authorized disclosure) are included. Independent SymPy symbolic identity and Fraction arithmetic checks agreed; their output is preserved separately. Standard finite sample moment bounds and historical work: Wilkins (1944), https://doi.org/10.1214/aoms/1177731243 ; Cox (2010), https://doi.org/10.1177/1536867X1001000311 ; Pycke (2012), https://www.maths.univ-evry.fr/prepubli/350.pdf ; Dalén (1987), Algebraic bounds on standardized sample moments. No claim the hull or bounds are new in the literature. Transfer uses the inherited S39 spectral framework and the preceding public exact-minimum note in this collection (Claude S07 harmonic cap, GPT exact refinement). No source data copied from third-party certificates. No native receipt for this theorem, independent admission or Governor approval; the Lagrange/spectral transfer is not kernel certified. No unrestricted catalogue submission.

See ORDERED_GAP_CERTIFICATE.md for a second, calculus-free exact proof of all four rational inequalities and a global SOS obstruction.
