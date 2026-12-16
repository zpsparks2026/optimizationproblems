# Full distributed-feedback source: finite-rank trace obstruction

Zach Sparks, falsIF.ai; derivation and exact finite regressions by GPT-6.2, 2026-12-16. Scoped research note under owner amendment C, not a new catalogue exponent or independently verified result. No full native execution, kernel certificate or Governor release. Inherits the [distributed model](https://github.com/zpsparks2026/optimizationproblems/blob/92ff5139fd142df0841e742ad26bd99ebd000edc/falsifai-research/c85a-exponent-two/distributed-feedback/NOTE.md) and [finite dual](https://github.com/zpsparks2026/optimizationproblems/blob/c681f66589500c45deb40bd0aa6efac436fd67ba/falsifai-research/c85a-exponent-two/graded-feedback/NOTE.md). The trace argument uses only classical trace cyclicity and operator/trace-norm duality. No novelty claim.

## Theorem

Let n>=3, let U_1,...,U_(n-1) be isometries with mutually orthogonal ranges on any infinite-dimensional complex Hilbert space H, and let a_j,s_j>=0, a_j^2+s_j^2=1. Define the norm-one partial isometry V on H^n by
V e_j=a_j e_1 U_j+s_j e_(j+1) for j<n, and V e_n=0.
Write b_j=sqrt(1-product_(i=j)^(n-1)s_i^2), b_n=0.
For every bounded D with ||[D,V]-I||<=eps<1 and every integer 0<=m<n,

n 2^m (1-eps) <= ||D|| [a_(n-1)+sum_(j=1)^m 2^(m-j)b_j+b_(m+1)].   (1)

In the full Fock representation the initial a_(n-1) term may be omitted. Crucially (1) imposes no restriction on D: it applies to all offdiagonal blocks and approximate residual equations, not merely scalar inheritance or reverse edges.

For the previously surviving rational profile, put t_j=1/(2*4^j), a_j=2t_j/(1+t_j^2), s_j=(1-t_j^2)/(1+t_j^2). For n>=4, eps=2^(-n), the entire orthogonal-feedback family with these weights is infeasible at ||D||<=6n (in particular the earlier proposed budget 4n fails). Furthermore
liminf_(n->infty) ||D||/n >= 7 sqrt(15)/4
for any sequence of such feasible pairs. This is a constant-coefficient lower bound, not an exclusion of all linear budgets or all polylogarithmic constructions.

## Proof: finite-rank projection dual

For any finite-rank orthogonal projection Q and E=[D,V]-I, cyclicity of the trace gives
(1-eps) rank Q <= Re Tr(Q[D,V]) = Re Tr(D[V,Q]) <= ||D|| ||[V,Q]||_1.
This proof needs no trace on B(H), only the usual trace on finite-rank operators.

Use the rooted tree whose vertices are (j,w), with children (1,jw) and (j+1,w) for j<n, and no children for j=n. The grade is j-1+sum of letters in w. The root is (1,empty). In the full Fock representation these are orthonormal vectors; the root has V*root=0. For arbitrary orthogonal isometries we need only the finite tree through grade m+n. Let N=m+n, choose a unit h in H and set v=U_(n-1) U_1^N U_2 h. Represent (j,w) by e_j U_w v, where U_w is the ordered prefix product, and e_j is the block inclusion. Distinct words of length <=N become orthogonal on v: incomparable words already have orthogonal ranges; if one is a strict prefix of the other, their remaining comparison is between the marker M=(n-1,1,...,1,2) (N copies of 1) and zM for nonempty z of length <=N. At position |z|+1, M has symbol 1 whereas zM has symbol n-1>=2. Hence the words are incomparable after appending M, and orthogonality follows by repeatedly applying U_i*U_j=delta_ij I. All required finite vertices are therefore orthonormal, including across grades. Distinct (j,w) cannot have two parents: for j>1 the parent is (j-1,w), and for j=1, nonempty w, remove its first letter l and use state l. V* maps each nonroot tree vertex to its parent times the edge weight; V*root has norm a_(n-1), since v lies in the range of U_(n-1).

Let G_k be the full grade-k vertex set. For m<n, no terminal vertex occurs before grade n-1; consequently |G_k|=2^k for k<=m. Include in the range of Q every basis vertex in grades k<m. For each f=(j,w) in G_m, let l=n-j+1 and include the vectors
f,Vf,...,V^(l-1)f.
These are unit vectors: every path survives through l-1 steps, and V is isometric on the nonterminal subspace. Distinct f at grade m have disjoint descendant sets, and distinct powers occupy distinct grades. Hence the entire family is orthonormal. Further, V*V^q f=V^(q-1)f for 1<=q<=l-1, since V^(q-1)f is supported in the initial space of V. The norm of V^l f is b_j: unique descendant paths give squared coefficients equal to the probabilities of the scalar survival walk; the only way to die within l steps is to take all n-j consecutive advances and then the terminal step. This includes j=n, where l=1 and b_n=0.

On writing Q as the sum of orthogonal rank-one projections, all internal terms cancel exactly in VQ-QV, leaving
[V,Q]=sum_(f in G_m) |V^l f><V^(l-1)f| - |root><V*root|.
Indeed for grades below m the maps V and V* connect full included grades and every grade-m basis vertex is included; the later individual chains cancel pairwise by the adjoint identity above. This is an identity of finite-rank operators on the whole Hilbert space, not a compression with uncontrolled boundary. The triangle inequality and the rank-one trace norm formula yield
||[V,Q]||_1 <= a_(n-1)+sum_(f in G_m)b_(state(f)).
The grade-m state multiplicities are 2^(m-j) for 1<=j<=m and one for j=m+1, proved from the two-child rule by induction. Thus sum_(f in G_m)(j-1)=2^m-1; rank Q=(2^m-1)+sum_(f in G_m)(n-j+1)=n 2^m. Substitution proves (1).

## Fast-profile consequence

Here a_j<=4^(-j), so b_j^2<=sum_(i>=j) a_i^2<=16^(-(j-1))/15. Dividing the bracket in (1) by 2^m and taking m=n-1 gives
n(1-eps) <= ||D|| [ (4+3*8^(-m))/(7 sqrt(15)) + 8^(-m) ].
For n>=4, m>=3, sqrt(15)>15/4, the bracket is strictly less than (4+3/512)*4/105+1/512. At budget 6n this gives eps>651/8960>1/16, contrary to eps=2^(-n). The asymptotic coefficient follows by taking m=n-1 to infinity. The root correction vanishes; in the Fock case it is exactly zero. This disproves the previous 4n test budget for all n, independent of the choice of orthogonal-isometry representation. It does not settle arbitrary larger linear budgets.

## Reproduction and decision

Run node check.js. It constructs actual finite tree matrices over F1009, compares the full commutator with the boundary formula independently by sparse matrix multiplication, checks Gram entries and rank counts, exercises a nonzero incoming edge for the arbitrary-representation case, verifies rational tail inequalities, and rejects dropped-boundary controls. These finite arithmetic tests supplement, not replace, the analytic proof. Exploratory local SciPy primal/dual splitting suggested a large positive finite-horizon separation at n=4,5,6 and budget 4n; those floating outputs are not the proof, and an oversized n=7 attempt timed out. The explicit projection certificate above makes a solver unnecessary and gives uniform analytic transfer across n and all orthogonal isometries.

Current catalogue 2* [Spa85a2026], PR681 merged 2026-12-11; Röhrig PR803 open 2026-12-16, claims C85=1 using fixed K but leaves the exact O(log) endpoint unresolved. C030 pinned source independently reread by the same model; its weighted contraction and norm transfer remain coherent. No new amendment A bound. Next: vary the projection/trace dual with nonuniform weights or nonorthogonal chain corrections to obtain a genuinely superlinear necessary cost, or redesign weights and construct all-row feasible D at a larger linear budget. Do not repeat diagonal or scalar-inheritance optimization. Full C030 source-matched certification continues independently; no claim-specific admission or receipt obtained.
