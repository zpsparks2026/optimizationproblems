# Joint asymmetric cap occupancy and exact two-colour reduction in R^5

Zach Sparks / falsIF.ai — 2026-12-11 Central. GPT-6.2 derivation and local exact arithmetic. Supplementary geometric theorem, not an unrestricted kissing-number bound, novelty claim, independently refereed result or native/kernel release.

## Statement
Let C be any finite code of unit vectors in R^5 with distinct inner products <=1/2. Fix distinct anchors u,v, t=u·v, and 2/5 <= l <= h <= 1/2. Count the other points x for which min(u·x,v·x)>=l and max(u·x,v·x)>=h. Denote the count by k. If t=-1 then k=0. Otherwise put

X=(l+h)^2/(2(1+t)), Y=(h-l)^2/(2(1-t)), q=X+Y,
q_sym=2l^2/(1+t).

If q>1 then k=0; if q=1 then k<=1. If q<1 put
s_in=(1/2-X-Y)/(1-X-Y), s_cross=(1/2-X+Y)/(1-X-Y).

The exact local maximum is the maximum size of a two-colour code on S^2 whose same-colour pair dots are <=s_in and opposite-colour pair dots are <=s_cross. This is an exact reduction, not a claim that the following easily evaluated upper bound is always attained:
    
    k <= M=min(A3((1/2-q_sym)/(1-q_sym)), 2 A3(s_in), A3(s_cross))
    
where A3(s) is the maximum number of unit vectors in R^3 with distinct dots <=s. The symmetric term is interpreted as 0 for q_sym>1 and 1 for q_sym=1. In this domain all required s are <2/5. Additionally any candidate integer k must satisfy
    
    2(k^2 X + (k mod 2)Y) <= k(k+1).

Use the largest integer in [0,M] satisfying this last necessary inequality. In particular for (t,l,h)=(-9/25,2/5,1/2), the separate orientation caps and the symmetric cap give 6, while the joint cap is 3. This value is sharp at these parameters because one orientation alone admits three points (q between 5/8 and 2/3).

## Proof
For -1<t<=1/2 let M_t=(1-t^2)^(-1) [[1,-t],[-t,1]]. Write the two anchor heights of a point as v=(a,b). In orthonormal anchor-span coordinates its projection is p(v)=((a+b)/sqrt(2(1+t)),(a-b)/sqrt(2(1-t))). Thus p(v)·p(w)=v^T M_t w. Every height lies in [2/5,1/2]. Both entries of M_t v are positive: if t>=0 the numerators are >=2/5-t/2>=3/20; if t<0 they are positive directly. Consequently squared projection norm is strictly increasing in either height. Assign each union point one of the two orientations (arbitrarily if both apply). Its minimal projection is the corner (l,h) or (h,l), with common squared norm q. This proves the impossibility for q>1.

If t>=-2/5 all projected squared norms are at most the value at (1/2,1/2), namely 1/(2(1+t))<=5/6. If t<-2/5, any two admissible projected points satisfy
p(v)·p(w) >= (8/25)/(1+t)-(1/200)/(1-t) > 8/15-1/280 > 1/2.
Therefore in this latter case a point with zero residual cannot coexist with another union point. In particular if q=1 then there is at most one point, and if k>=2 all residuals are nonzero in either branch.

For two points with nonzero residuals, the normalized residual inner product is at most
g(v,w)=(1/2-v^T M_t w)/sqrt((1-v^T M_t v)(1-w^T M_t w)).
We show this upper bound decreases strictly as any height increases while the projection norm remains <1. Write Q=v^T M_t v, D=1-Q, E=1/2-v^T M_t w. Since w_i>= (4/5)v_i for each component and M_t v is positive, E<=1/2-(4/5)Q, hence E-D/2<=-(3/10)Q<0. Also (M_t w)_i >=(M_t v)_i/2: for t<0 use the same componentwise comparison and nonnegative entries of M_t; for t>=0 use 2/5-t/2 >= (1/2)(1/2-2t/5), equivalent to 3/20>=3t/10. The derivative of g with respect to v_i has the sign of
-(M_t w)_i D+E(M_t v)_i <=(M_t v)_i(E-D/2)<0.
The same holds on swapping v,w. Moving each height down to its orientation corner keeps all intermediate squared norms <1 by monotonicity. At two equal corners the projection dot is X+Y; at opposite corners it is X-Y. Thus the residuals are a two-colour code with the asserted constraints. The residuals are distinct: s_cross<1 because 2Y<1/2 (indeed Y<=1/100 for t<=1/2). Conversely any such two-colour residual code embeds by taking x=p_corner+sqrt(1-q) z, in the common three-dimensional orthogonal complement, with anchors u,v. Unit norms, anchor heights and pair dots all hold by construction. The cases k=0,1 are immediate by the same corner construction. This proves exact equivalence.

The common symmetric cap is inherited from the exact asymmetric theorem linked below; both orientation subsets obey the same single-colour cap. Ignoring colours gives A3(s_cross). To check the domain, use the derivative comparison to lower both corners to (l,l); this gives s_cross <= (1/2-q_sym)/(1-q_sym) <=43/118<2/5, because q_sym>=16/75 (when q<1). The standard exact three-dimensional optima give the following values on this domain:
    
    s < -1: 1
    -1 <= s < -1/2: 2
    -1/2 <= s < -1/3: 3
    -1/3 <= s < 0: 4
    0 <= s < s7: 6
    s7 <= s < s8: 7
    s8 <= s < 1/3: 8
    1/3 <= s < 2/5: 9
    
s7 is the root of 3s^3-9s^2-3s+1=0 in (1/5,1/4); s8=(2sqrt(2)-1)/7. Exact sign comparisons suffice. No third-party coordinates are copied.

Finally if the two orientations have counts m,n, with m+n=k, the vector sum of the anchor heights is at least its coordinatewise corner value. Its projected squared norm is at least k^2 X+(m-n)^2Y, again by monotonicity of the quadratic on positive heights with ratio in [4/5,5/4]. This ratio condition holds for actual sums and corners. The full vector sum has squared norm <=k(k+1)/2, so replacing (m-n)^2 by its parity minimum proves the last inequality. This is also valid at q=1.

## Exact four-point transfer
For N>=4 and an anchor pair define I(x) to indicate union membership. For each unordered completion {z,w} set F=2M-(N-2)(I(z)+I(w)), G=(M-1)(I(z)+I(w))-2(N-3)I(z)I(w), with any proven integer bound M>=k (including the parity-screened bound). Summing over unordered completions gives (N-2)(N-3)(M-k) and (N-3)k(M-k), respectively, both nonnegative. Summing further over unordered anchors with any nonnegative weight of t preserves the inequalities. These are necessary continuous-domain constraints; individual completion terms need not be nonnegative.

## Replay and limitations
Run node independent.js (no inputs required for parameter and D5 tests). For historical pseudo-marginals, append the two JSON filenames fetched at public commit b61cf30f01c40bfea9e7b12152e204e400f0d23b, path research-notes/tao-029-scoped-exclusion/frozen_inputs/. Exact Git blob IDs 29157efce8a3e6a09c9b1ed1e669bbe784e1ab59 and a2aea7ede9825f2e1c5ccc1edd50b311f3550279. Files not recopied. The independently authored JS implementation agrees with earlier frozen union counts over 9,966 rational triples: 2,599 improve on the symmetric cap, and 2,391 improve on both previous caps jointly. The all-t residual formula and parity screen produce no additional changes on that coarse grid; no improvement claimed from that refinement. The D5 test covers 42,900 anchor/threshold cases, 30,158,700 completion evaluations and 85,800 exact transfer equalities. Historical L48 and L49 weights (72 and 117 atoms) reproduce the previous negative-bin counts. Both witnesses had already failed earlier necessary constraints; this is not new evidence of continuous global infeasibility. The code deliberately retains the minimum with the previous negative-t centroid cap, a redundant necessary condition. All exact replay outputs are local arithmetic, not independent external review or native execution.

Inherited attribution: prior positive and asymmetric cap projection results, [asymmetric cap theorem](https://github.com/zpsparks2026/optimizationproblems/blob/17ff5d0d797f9cd65432c804208ce138ef64b1fc/research-notes/tao-029-sharp-pair-cap/README.md), including Rankin (1955), Schütte–van der Waerden (1951), Danzer (1986) and Henry Cohn's spherical-code archive (https://dspace.mit.edu/handle/1721.1/153543). Classical Bachoc–Vallentin three-point positivity remains required in the global relaxation. No novelty claim. Tao catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44; Tomar's preprint first posted 2026-10-27 reports <=43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/), not independently replayed here. No unrestricted improvement or catalogue submission. Actual native admission and operator execution remain pending; no new native receipt or Governor disposition.
