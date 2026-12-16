# Exact mixed-coordinate elimination and saturated-face pricing for two near-antipodal pairs

Zach Sparks — falsIF.ai; GPT-6.2 research assistance. December 16, 2026. Scoped mathematical theorem, not an unrestricted kissing-number improvement. Native independent admission, execution and Lean certification pending. No novelty claim.

## Geometry and statement

Continue the exact physical quartet and typed harmonic reduction from the [preceding note](https://github.com/zpsparks2026/optimizationproblems/tree/6630578c58666995257ea647869a472a524e01da/research-notes/tao-029-double-pair-fiber-pricing). Four unit vectors have distinct dots at most 1/2, and the two designated disjoint pair dots are d-1 and h-1, with d,h in [0,13/100]. Put a=d/2, b=1-a, c=h/2, e=1-c. In half-sum/difference coordinates the Gram is

    M = [[a,0,A,B],[0,b,C,D],[A,C,c,0],[B,D,0,e]].

Physical feasibility is equivalent to M PSD and all four z_st=A+tB+sC+stD <= 1/2, s,t=+/-1. This is an invertible linear Gram change and a PSD 4-by-4 unit-diagonal original Gram is realizable in R^5. Set W=1/2-A, which is positive since |A|<=sqrt(ac)<=.065.

**Theorem 1 (exact mixed-coordinate elimination).** Fix A,B,D. Set H=ae-B^2. If H<0 there is no feasible C. If H>0 put U=cH-eA^2, V=bH-aD^2. Unless both U,V are nonnegative there is no feasible C. Otherwise the exact physical interval for C is the intersection of

    [(-ABD-sqrt(UV))/H, (-ABD+sqrt(UV))/H]
    [max(-W+D-B, B-W-D), min(W-D-B, B+W+D)].

If H=0, feasibility requires A=0, BD=0 and be-D^2>=0. The exact PSD interval is [-sqrt(c(be-D^2)/e), +sqrt(c(be-D^2)/e)], intersected with the same second interval. Empty intersections are infeasible. These formulas cover zero deficits and singular boundaries.

Proof: reorder the Gram so the first block is [[a,B],[B,e]], with cross columns [0,D] and [A,0]. If H>0 this block is positive definite (e>0); the Schur complement has diagonal entries V/H,U/H and off-diagonal C+ABD/H. Its PSD criterion is precisely the stated conditions. If H=0, first remove the positive scalar e by Schur complement: the remaining 3-by-3 Gram has zero first diagonal, off-diagonals -BD/e and A. PSD forces these to vanish; the remaining block is [[b-D^2/e,C],[C,c]], giving the stated singular formula. The four z inequalities are exactly |B+C|<=W-D and |B-C|<=W+D. This proves necessity and sufficiency, including attainment of every point in the interval.

For the combined quadratic q=k0+lA+pA^2+qB B^2+qC C^2+qD D^2 of the previous note, this yields exact conditional maximization for *all* coefficient signs, without dropping mixed coordinates: over the nonempty interval [L,R], choose C of largest absolute value if qC>=0, and the point closest to zero otherwise. For any polynomial in C, evaluate endpoints and the real derivative roots inside the interval (if constant, any point). Thus general typed polynomial pricing reduces from four to three fiber variables with an exact inner price; if coefficients/parameters are algebraic the inner price is algebraic. Swapping the two points in each pair leaves the cap and cross-polynomial objective invariant, and maps (B,C,D) to (tB,sC,stD); hence B,D may be chosen nonnegative without loss. No claim that the remaining three-variable optimization has already been solved.

## Theorem 2: sharp active-face price, arbitrary signs

For fixed A in [-sqrt(ac),sqrt(ac)], let D=W=1/2-A. The angular constraints force C=-B. Write s=B^2, P=ac-A^2, Q=be-D^2, T=ae+bc-2AD. Then Q>0 since D<=.565 and b,e>=.935. The exact allowable interval is 0<=s<=s_max, where

    s_max=0                              if P=0,
    s_max=(T-sqrt(T^2-4PQ))/2             if P>0.

Proof: reorder M into the sum-sum and difference-difference blocks X=[[a,A],[A,c]] and Y=[[b,D],[D,e]], with cross block B J, J=[[0,1],[-1,0]]. Y is positive definite. If X is singular, every null vector of X must be annihilated by B J^T for M PSD, forcing B=0 since J is invertible. Otherwise X is positive definite. The Schur criterion is Y-(s/P)X PSD using J^T X^(-1) J = X/P. Its feasible s are exactly the interval from zero up to the smaller generalized eigenvalue of the pair (P Y,X). The determinant equation of the original Gram is s^2-Ts+PQ=0. The two eigenvalues are real and positive because X,Y are positive definite, and the smaller root is the stated endpoint. It remains to check the other angular inequalities: with D=W and C=-B these reduce to |B|<=D. PSD already enforces |B|<=sqrt(ae)<=sqrt(.065)<.435<=D. Hence the Schur endpoint is physically attainable, including a rank drop at the endpoint. The corresponding negative-D face follows by permutation.

Consequently the sharp combined quadratic price on this active face is

    k0+lA+pA^2+qD W^2+max(0,qB+qC) s_max.

This is an exact one-variable price on the angularly saturated face for arbitrary mixed coefficients. It does not assert that this face contains every global maximizer. For general polynomial cross harmonics on this face, the four dots become A+D,A+D,A-D+2B,A-D-2B; their polynomial sum is an even polynomial in B, hence polynomial in s, maximized exactly over [0,s_max] by endpoints and derivative roots. This extends to any degree of the explicitly defined harmonic lift.

Example: d=h=1/10, A=0, D=1/2. Then a=c=1/20,b=e=19/20 and s_max=a(b-D)=9/400. For qB=qC=1 the exact mixed contribution is 9/200, attained by B=3/20,C=-3/20. The older independent contraction envelope at this fixed A,D is 2ae(1-D^2/(be))=261/3800. Thus the active-face correction removes exactly 10/29 (about 34.48%) of the old mixed-coordinate overestimate in this example. This is a local price comparison, not a reduction of the complete dual objective.

## Validation and scope

The accompanying standalone BigInt checker independently compares the Schur formulas with all principal minors of integer-scaled Grams, verifies the determinant identity and exact endpoint, and rejects a perturbation beyond the endpoint. The Python implementation used a separate recursive determinant and independently generated fixtures. Finite regression is not the universal proof; that is supplied above. All fixtures generated synthetically; no third-party source arrays redistributed. Prior note supplies the precise cap/typed polynomial definitions. The catalogue still lists 40–44 as of December 16; Tomar's October 27 preprint reports 43, with exact certificates (https://www.mefyi.com/papers/kissing-numbers-five-seven/). No same-scope unrestricted improvement, catalogue entry, or Governor release claimed. Full cone reconstruction, all remaining blocks and combined continuous pricing, actual worker allocation, and native validation remain outstanding.
