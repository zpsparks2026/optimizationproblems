# Exact mixed-quadratic pricing and rational continuum certificates

Zach Sparks — falsIF.ai — December 16, 2026. Derivation and local exact computation by GPT-6.2; independent native falsIF.ai admission/execution pending. No kernel certification, Governor release, unrestricted kissing-number improvement, or novelty priority asserted.

## Fixed-fiber theorem

For two disjoint near-antipodal pairs, let d,h in [0,13/100] be deficits, a=d/2, b=1-a, c=h/2, e=1-c. The half-sum/difference Gram is

    G = [[a,0,A,B],[0,b,C,D],[A,C,c,0],[B,D,0,e]].

The original unit-vector Gram is PSD iff G is PSD, by invertible congruence, and rank <=4 so realizable in R^5. The four cross inner products are A+tB+sC+stD (s,t=+-1). With W=1/2-A, angular constraints are exactly |B+C|<=W-D and |B-C|<=W+D. Fix rational d,h,A,D; P=ac-A^2>=0 and |D|<=W characterize nonempty fibers via B=C=0. Q=be-D^2>0 because b,e>=187/200 and |D|<=113/200.

We decide whether the mixed price qB B^2+qC C^2 is <=L throughout the fiber, with rational weights of either sign. L<0 is refuted by the origin. If P=0 and a,c>0 the null vector of [[a,A],[A,c]] has both entries nonzero, forcing B=C=0 by PSD. If a=0<c then A=B=0 and the exact price is max(0,qC) min(cQ/e,(W-|D|)^2); if c=0<a it is max(0,qB) min(aQ/b,(W-|D|)^2). Both zero gives zero price.

For P>0 use B=u sqrt(r), C=v sqrt(r), r>=0, and two charts (u,v)=(1,t) or (t,1), -1<=t<=1. A simultaneous sign reversal preserves the price, Gram feasibility and angles. The charts cover every nonzero point. Schur complement of the [[a,A],[A,c]] block yields exactly

    F=Pb-a v^2 r, H=Pe-c u^2 r, J=PD+Auvr;
    F>=0, H>=0, FH-J^2>=0.

Angle constraints are r(u+v)^2<=(W-D)^2 and r(u-v)^2<=(W+D)^2. Set q=qB u^2+qC v^2. For L>=0 a strict improvement exists on a ray iff q>0 and, after clearing q at r=L/q,

    f=Pb q-a v^2 L >0
    g=Pe q-c u^2 L >0
    fg-(PD q+AuvL)^2 >0
    (W-D)^2 q-L(u+v)^2 >0   if W-D>0
    (W+D)^2 q-L(u-v)^2 >0   if W+D>0.

Replace each zero-slack strict condition by its zero-slope equality. Necessity: at r=L/q, the Schur complement is a convex combination of the positive-definite r=0 Schur complement and the PSD one at a strictly larger feasible r, with positive weight on the first. Positive angular slack yields strictness at smaller r, even for zero slope. Sufficiency: continuity gives a small increase of r; zero-slack equalities hold along the ray. Thus the test is exact, including negative coefficients and angular faces. Each polynomial in t has degree <=4. Isolate the rational-polynomial roots of the squarefree product, inspect one rational sample in each sign-invariant open interval and the endpoints; roots cannot pass strict tests. Zero slack fixes t=+-1. A rational witness t,r represents a real algebraic Gram, replayable exactly by principal minors without rounding square roots. Bisection gives arbitrarily narrow exact rational enclosures. This prices the mixed terms of the cap plus degree-1/2 harmonic polynomial at fixed d,h,A,D; fixed additive terms do not affect the test. It does not decide the remaining outer variables.

## General rational continuum certificate

For rational polynomial objective f and inequalities g_i>=0 on a rational closed box, a leaf is accepted only if a monomial interval enclosure gives sup(f)<=L or sup(g_i)<0 for some i. Every split is a rational midpoint cut and both closed children must be proved. Induction on the finite tree proves the universal bound, including all six Gram coordinates and all PSD minors when supplied. Piecewise selectors must be exhaustively exported with their correct polynomial definitions on closed covering cells. If the target is strictly above f throughout the compact feasible subset, balanced bisection terminates with unbounded resources: otherwise arbitrarily small unaccepted boxes have a convergent subsequence with limit g_i>=0 and f>=L, a contradiction by convergence of interval enclosures. Equality cases need not terminate; a node-budget limit or error is not proof. A feasible rational midpoint exceeding L refutes the bound. The verifier replays both children and all leaf inequalities from exact inputs.

## Reproduction and scope

Python 3.13.5, SymPy 1.14.0. Run python test_oracle.py and python test_boxes.py. The original local execution reports 11 exact prices, 11 strictly reduced target rejections, 4 singular cases, 635 physical-grid implications, 284 independently replayed radial witnesses (15 principal minors each), 144 symmetry tests, 72 rigorous intervals, 4 invalid inputs and 7 root-isolation controls. The box verifier accepted three mixed-fiber trees (355, 183, 483 nodes), a singular Gram case (55 nodes) and a six-variable test, and rejected missing branches, reduced targets, missing trees, and exhausted node budgets. All inputs synthetic; no historical raw matrices redistributed. These tests are not external verification or native execution. The general certificate is a portable verifier for full-cone polynomial export, not an actual all-block certificate. Latest augmented coefficients and historical GPT allocation are still unresolved.

Prior scoped method: https://github.com/zpsparks2026/optimizationproblems/tree/bfdab25f71b07ca4f9499c7c8cd26e8ad4e5239a/research-notes/tao-029-exact-mixed-fiber. General SDP background: Bachoc–Vallentin (2008), de Laat–Leijenhorst–de Muinck Keizer (second-level Lasserre spherical codes). Tomar's preprint first posted October 27, 2026 (https://doi.org/10.5281/zenodo.23638108) reports tau5<=43. Tao's catalogue https://teorth.github.io/optimizationproblems/constants/29a.html still lists 40–44 on December 16, 2026. No catalogue entry requested for this scoped method.
