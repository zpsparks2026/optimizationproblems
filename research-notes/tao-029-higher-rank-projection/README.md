# Higher-rank projection and multiplicity constraints for eighteen lines in dimension five

Zach Sparks — falsIF.ai, 20 December 2026. Research assisted by GPT-6.2. This conventional scoped proof extends the harmonic and projection-integrality methods in our [preceding note](https://github.com/zpsparks2026/optimizationproblems/tree/ad2991800b19badeacb50076ac7ae55223073a51/research-notes/tao-029-projection-integrality). Prior GPT/Claude harmonic and projection work is acknowledged. The rank-two row below repeats that note for a uniform statement; it is not a new result. No priority, unrestricted bound, independent external verification, full kernel certification or Governor release is asserted.

**Theorem.** Let x_1,...,x_18 be unit vectors in real five-space with |x_i dot x_j| <= 1/2 for all distinct i,j. For every orthogonal projection P of rank k, put q_i=||P x_i||^2. Then max_i q_i > T_k for k=1,2,3,4, respectively T_k=47/500, 667/2000, 139/250, 19/25. In addition, for every rank-three P, at least two distinct i satisfy q_i > 64/125. All comparisons are strict, including the second-order-statistic boundary. The proof uses exact rational interval coverage, not numerical sampling.

## 1. Harmonic budget and heterogeneous projection caps

For unit v, write A(v)=vv^T-I/5 and let H(v)=v^tensor4-(1/9)sym6(delta tensor v tensor v)+(1/63)sym3(delta tensor delta), where sym6 sums the six pair positions and sym3 the three pair partitions. The single pairwise trace of the three unscaled terms is respectively vv^T, 9vv^T+delta, 7delta, hence H is traceless. Contraction against w^tensor4 gives <H(v),H(w)>=t^4-(2/3)t^2+1/21 for t=v dot w. Also <A(v),A(w)>=t^2-1/5. Put f(t)=t^4-t^2/4, g=-f, M=sum_i x_i x_i^T, K=sum_i H(x_i), and L=sum_{i<j}g(x_i dot x_j)>=0. The identity f(t)-1/28=(5/12)<A(v),A(w)>+<H(v),H(w)> gives the exact budget

R=27/14=(5/12)||M-(18/5)I||_F^2+||K||^2+2L.

Let z=sum_i q_i, z0=18k/5, M0=(z/k)P+((18-z)/(5-k))(I-P), D=M-M0. Both block traces of D vanish. Orthogonal decomposition gives (5/12)||M-(18/5)I||^2=a(z-z0)^2+(5/12)||D||^2, a=25/(12k(5-k)).

Let J be the average of H(v) for a uniform unit vector in the k-plane. The second and fourth moments of a coordinate of the uniform sphere are 1/k and 3/(k(k+2)). These follow from rotational invariance: the second moments sum to one, and for k>=2 invariance under a 45-degree rotation gives E[v_1^4]=3E[v_1^2 v_2^2], so squaring sum v_i^2=1 gives the formula; k=1 is immediate. Consequently, with c=3/(k(k+2)), d=2/(3k), n=c-d+1/21>0,

J(q)=c q^2-d q+1/21=<J,H(x)> for q=||P x||^2; ||J||^2=n; h=<J,K>=6/7+c sum_i q_i^2-d z.

Here the notation J(q) denotes the scalar polynomial, not a different tensor. Write K=(h/n)J+K_perp with K_perp orthogonal to J. Then

R=a(z-z0)^2+h^2/n+(5/12)||D||^2+||K_perp||^2+2L. (1)

Suppose the decreasingly ordered q_i obey decreasing positive caps b_1,...,b_18 <=1. For z between s=sum_{i<j}b_i and s+b_j, let S=sum_{i<j}b_i^2. The vector (b_1,...,b_{j-1},z-s,0,...,0) majorizes the ordered q: each prefix is bounded by the corresponding cap sum and by z. For completeness, if v is this greedy vector and w the sorted q, each partial sum of v_i-w_i is nonnegative, the total is zero, and v_i+w_i is decreasing; summation by parts proves sum v_i^2>=sum w_i^2. Therefore

h <= H(z)=6/7+c(S+(z-s)^2)-d z. (2)

On every closed interval [l,u] contained in [s,s+b_j], H is convex and h<=U=max(H(l),H(u)). Put delta=max(l-z0,z0-u,0). By (1), the energy is at least a delta^2+min(U,0)^2/n. If this exceeds R the entire interval is impossible. For uniform caps b_i=T_k, the exact adaptive checker certifies all intervals. A separate fixed-partition verifier proves the same by rational degree-four Bernstein lower bounds (when H<=0) and the trace polynomial alone otherwise. This proves the four rank statements.

## 2. Two large projections: retaining a shared error budget

Assume k=3 and the second-largest q is at most T=64/125. The uniform scalar argument alone with caps (1,T,...,T) is insufficient. Split on whether the largest q is at most Q=47/50. In that case the caps (Q,T,...,T) are excluded by the scalar checker. Otherwise choose x=x_i with q>Q, and use caps (1,T,...,T). For each interval not already excluded by the scalar test, use U<0 and the remaining budget B=R-a delta^2-U^2/n>=0. Equation (1) implies

(5/12)||D||^2+||K_perp||^2+2L<=B. (3)

Since q>=Q, J(q)>=j0=J(Q)>0, by monotonicity. Let L_x=sum_{j != i}g(x dot x_j)<=L. Directly contracting the harmonic identity against H(x) gives

45/28-(5/12)m0-(h/n)J(q) = L_x+(5/12)<D,xx^T>+<K_perp,H(x)>,

where m0=z q/3+(18-z)(1-q)/2. The sign is important: the negative off-diagonal f terms enter through positive L_x. The equality follows from <K,H(x)>=3/4-L_x-(5/12)x^T M x+18/21.

Subtract the block-trace components (q/3)P+((1-q)/2)(I-P) from xx^T, which do not pair with D. Subtract (J(q)/n)J from H(x), which does not pair with K_perp. The squared norm of the first remainder is 1-q^2/3-(1-q)^2/2; that of the second is 8/21-J(q)^2/n. Cauchy-Schwarz in the weighted direct sum, with (3), bounds the two contractions in total by sqrt(C(B-2L)), where

C=(5/12)(1-q^2/3-(1-q)^2/2)+8/21-J(q)^2/n <= (5/12)(1-Q^2/3)+8/21-j0^2/n < 7/10.

For 0<=2L<=B<=7/10, L+sqrt((7/10)(B-2L))<=sqrt((7/10)B): rationalizing the difference of the two square roots shows it is at least L. This retains the shared budget rather than spending it separately on both errors. Let m be the maximum of m0 at the four corners z in {l,u}, q in {Q,1}; it is an upper bound because m0 is bilinear. Then the left side of the exact equality is at least V=45/28-(5/12)m-U*j0/n. Thus every feasible interval must satisfy V<=sqrt((7/10)B). The second test rejects an interval when U<0, B<=7/10, V>0 and V^2>(7/10)B. Every inequality is rational, including the bound on C, and all intervals are covered. This proves the multiplicity theorem with strict threshold 64/125.

## 3. Geometric transfer to rank-three and rank-four residuals

For a k-plane P and any additional unit residuals r_j with |x_i dot r_j|<=1/2, choose nonnegative bounds e_j>=|| (I-P)r_j || sqrt(1-T_k). Form the polar strip intersection C_P={y in P: |y dot P r_j|<=1/2+e_j for all j}. If the projected r_j span P, it is a bounded polytope containing the origin in its interior. If max_{y in C_P}||y||^2<=T_k, the eighteen representatives are impossible: the theorem gives q_i>T_k, whence the perpendicular cross term is at most e_j and P x_i belongs to C_P, a contradiction. The rank-three second-order bound also forces at least two projections above 64/125; it is an additional constraint rather than a replacement of the maximal projection bound. The spectral tail of the residual frame provides a bound on each perpendicular norm when P is a principal eigenspace. No assumption that every residual is planar is used in this transfer.

For exact rank-k residuals take e_j=0. In rational orthonormal coordinates all vertices of C_P can be enumerated by choosing k independent active strip normals, setting the chosen inner products to their signed endpoints, solving and testing all inequalities. Convexity of squared norm gives its maximum at a vertex. The accompanying checkers illustrate this with five unit rank-three vectors (-364,52,31)/369, (450,175,126)/499, (1000,-1200,-9939)/10061, (-4600,15600,3387)/16613, (0,-7400,8631)/11369. The maximum residual dot is 2590597/6130197<1/2, and 10 nonsingular triples and 16 feasible signed vertices yield radius squared 2961062406249709/5456983737960000<139/250. This specific example also violates the previous weighted harmonic residual energy inequality; it illustrates the new certificate, not a claim of a region beyond every prior criterion.

## Reproduction, limitations and attribution

Run `python3 check.py` and `python3 independent.py` (standard library only); compare the JSON outputs. The first uses adaptive exact interval bounds, the second a fixed partition of 512 cells per greedy interval with degree-four Bernstein lower bounds, independent Gaussian elimination and stereographic reconstruction. Both cover real intervals, not just their endpoints or a grid of configurations. The adaptive checker visits 332 nodes over six proofs (four uniform rank caps, two branches for the multiplicity result), including 15 coupled leaves; the independent checker verifies 55,296 closed intervals, including 708 coupled tests. Both reject the scalar negative control at 557/1000, which is a limitation of the scalar certificate only, not a physical counterexample. The D5 lower bound is also replayed exactly (40 roots, 780 distinct pairs). No third-party data are redistributed.

This is a conditional restriction on eighteen signed-separated representatives, not a proof that all configurations of 41 or 43 points have eighteen antipodal pairs or that all rank-three/four residuals are impossible. It does not improve the unrestricted kissing-number bound. Tao's catalogue (https://teorth.github.io/optimizationproblems/constants/29a.html) lists 40–44; Tomar (https://www.mefyi.com/papers/kissing-numbers-five-seven/) reports an exact rational upper bound of 43, stronger than the catalogue's older 44. Prior scoped exclusions and independent verification remain separate. Native falsIF.ai review and full theorem formalization are outstanding; no claim of actual native execution or Governor release follows from this note or its local replay.
