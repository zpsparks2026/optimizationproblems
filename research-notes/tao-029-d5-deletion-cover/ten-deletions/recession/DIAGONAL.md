# Diagonal recession exclusion: elementary projection and cubic LP bound
December 15, 2026 UTC. Zach Sparks / falsIF.ai; GPT-6.2-assisted derivation. Complete conventional scoped mathematical proof; external independent review, native admission/execution and full Lean kernel certification pending. No unrestricted record or novelty assertion.

**Theorem.** If a five-dimensional kissing code C contains exactly 30 of the norm-squared-two D5 roots and the omitted roots are all ten positive pair roots e_i+e_j (after coordinate sign changes), then |C|<=40. Combined with README.md this excludes cardinality 43 for EVERY ten-deletion mask whose retained-root polyhedron is unbounded.

Let X=C minus R, so every x in X has squared norm 2 and satisfies all 30 retained root inequalities. These imply |x_i-x_j|<=1 and x_i+x_j>=-1 for i != j.

1. The sum of the coordinates must be positive. Suppose it is <=0 and put m=min x_i<=0. Every coordinate is in [m,m+1]. If m>=-1/2, x_i^2<=(2m+1)x_i-m(m+1); summing gives squared norm <=-5m(m+1)<=5/4. If m<-1/2, the negative-pair inequality with a minimum coordinate implies every other coordinate is >=-1-m, and the range inequality gives <=m+1. This forces m>=-1 and gives squared norm <=m^2+4(m+1)^2<=5/4 by convexity on [-1,-1/2]. Both contradict norm squared 2.
2. Write u=(1,1,1,1,1)/sqrt(5), x=a u+z, z perpendicular to u. The variance ||z||^2 is at most 6/5: subtract the minimum coordinate to obtain t in [0,1]^5 without changing variance. The convex quadratic sum t_i^2-(sum t_i)^2/5 takes its maximum at a cube vertex, where with k ones it is k(5-k)/5<=6/5. Therefore a>=sqrt(4/5). If some z=0, its a=sqrt(2) makes its inner product with any other X point at least sqrt(8/5)>1, so |X|<=1 in that case.
3. Otherwise normalize the nonzero projected vectors to unit length in u-perpendicular, which has dimension four. For distinct x,y in X with axial coordinates a,b their projected inner product is at most
   g(a,b)=(1-ab)/sqrt((2-a^2)(2-b^2)).
   For sqrt(4/5)<=a,b<sqrt(2), the partial derivative in a has sign a-2b<0 (the positive denominator is (2-a^2)^(3/2)*sqrt(2-b^2)); similarly in b. Consequently g(a,b)<=g(sqrt(4/5),sqrt(4/5))=1/6. The normalized vectors are distinct since their pairwise dots are <=1/6.
4. A unit spherical code in R^4 with pairwise dots <=1/6 has at most ten points. Here is a self-contained cubic Delsarte certificate. Let P0=1, P1=t, P2=(4t^2-1)/3, P3=2t^3-t. Each is a positive semidefinite kernel on the unit sphere in R^4: P0 and P1 are immediate; P2 is 4/3 times the inner product of trace-free matrices xx^T-I/4; P3 is twice the inner product of trace-free symmetric cubic tensors T(x)=x⊗x⊗x-(x_i delta_jk+x_j delta_ik+x_k delta_ij)/6, with indices i,j,k. Expanding the tensor contraction gives <T(x),T(y)>=t^3-t/2 for unit x,y: each of the two cross terms contributes 3t/6, and the correction-correction contraction is (3*4+6)t/36=t/2. Thus all four kernel sums over ordered code pairs are nonnegative. The polynomial
   f(t)=(t-1/6)(t+7/10)^2
       = (17/75)P0+(227/300)P1+(37/40)P2+(1/2)P3
   has positive coefficients and is nonpositive for -1<=t<=1/6. For N projected points, (17/75)N^2<=sum_{i,j}f(t_ij)<=N f(1), so N<=f(1)/(17/75)=85/8<11. This uses only the explicit feature maps above, not an SDP solver or unverified kernel files.

Therefore |X|<=10 and |C|<=40. All 32 signed diagonal masks are one orbit. Together with the 4,960 axis masks in README.md, this closes all 4,992 unbounded ten-deletion masks. Bounded ten-deletion masks outside earlier D67 extensions remain open. No assumption that all 43-point codes share 30 roots is made.

## Exact arithmetic cross-check
Python Fraction recomputation gives c0=17/75,c1=227/300,c2=37/40,c3=1/2, ratio=85/8, and cube variance maximum=6/5 over 32 binary vertices. A separate exact SymPy chamber enumeration with coordinate sum <=0 found 12 vertices and maximum norm squared 5/4, consistent with the simpler analytical proof. The analytical argument is universal; sampled polynomial values were only an auxiliary arithmetic check. The verifier below needs only Python standard library.

Attribution: standard spherical-code LP argument and trace-free tensor construction; no novelty assertion. Same-program recession classification and axis proof in README.md. Tomar preprint reports unrestricted 43, so no catalogue submission or unrestricted improvement is claimed.
