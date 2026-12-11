# Addendum: trace-coupled Gram-matrix exclusion

Zach Sparks — falsIF.ai. Research initiated December 10, 2026 (Central). Derivation and exact replay assisted by GPT-6.2; inherits the original note's tensor positivity, quantization and prior GPT/Claude work, and the first adaptive addendum's parameterized projection bound. This is a scoped conventional theorem, not a new unrestricted kissing bound or catalogue record. Full native and Lean certification and independent external review remain pending; no Governor release or novelty claim.

## Statement
Use exactly the original note and adaptive addendum's hypotheses and definitions: 18 unit signed representatives x_i and five unit residuals r_j in R^5, |x_i dot x_k| <= 1/2 for i != k and |x_i dot r_j| <= 1/2. Let G=R^T R, S=RR^T, P the orthogonal complement of the regular pentagon rank-two Gram projector, V=R^T X, F=(5/3)XX^T+S, d=||F-7I||_F, e=||V-Z||_F, m=||V||_F^2, b=||PV||_F. E,T,U as in the original note (E=2 sum_{j<k}(G_jk^4-G_jk^2/4)-5/2, T=tr(PG), U=tr(G^2)). For s>0 define A=20+19s, D=20(1+1/s), H=tr(PG^2), J=tr(PGPG). Then necessarily E>=0 and

    B = (3/5)[35-U-A(7T-H)]-(8/5)D E
    K = (9/25)[U-2A H+A^2 J-(5-A T)^2/5]
    B <= K/((8/3)D).

Here K>=0 for every realizable Gram matrix, even without the signed coherence hypotheses. Thus a strict positive gap B-K/((8/3)D) excludes that residual Gram matrix. No residual-residual coherence or rank restriction is assumed in the theorem. Radius 43/1000 is unchanged.

## Complete proof
The original note established the exact tensor-positive weighted harmonic identity and universal ternary projection/quantizer inequalities. In particular (5/12)d^2+(5/8)e^2<=E. The first adaptive addendum proved m<=A b^2+D e^2 for every s>0, by the displayed scalar sum-of-squares identity. We retain those hypotheses and derivations, not merely their sampled tests.

Put M=R P R^T (a PSD matrix), L=S-A M. Since P is an orthogonal projector, cyclic invariance of trace yields
    m-A b^2 = (3/5)tr((F-S)L).
The equalities tr(S)=5, tr(F)=35, tr(M)=T, tr(S^2)=U, tr(SM)=H and tr(M^2)=J follow from the definitions. Since tr(F-7I)=0,
    tr((F-7I)L)=tr((F-7I)(L-tr(L)I/5)).
Cauchy–Schwarz in the real matrix Frobenius inner product therefore gives
    m-A b^2 >= (3/5)[35-U-A(7T-H)] - sqrt(K) d,
where K=(9/25)||L-tr(L)I/5||_F^2 and expansion gives exactly the displayed Gram polynomial. From m-A b^2<=D e^2 and e^2<=(8/5)E-(2/3)d^2 we deduce
    B <= sqrt(K)d-(2/3)D d^2 <= K/((8/3)D).
The last gap is the square of sqrt(K)-((4/3)D)d, divided by (8/3)D. D>0. Thus the argument is universal and includes all rank-deficient cases.

For every fixed s this new criterion contains the earlier adaptive criterion: H=tr(SM)>=0, and hence the new B is at least the old B. Orthogonal traceless projection is a norm contraction, so
    sqrt(K) <= (3/5)(||S-I||_F+A||M||_F)
             <= (3/5)(W+A T)
whenever W>=0 and W^2>=U-5; the second inequality uses M PSD and ||M||_F<=tr(M). These comparisons hold for every signed relabeling. Thus the new exclusion gap is at least the old one for the same parameter and W.

## Strict separation from the entire prior one-parameter family
Take integer k=(85,768,2525,-2685,-819), p_i=k_i/1000, q_i=((1-p_i^2)/(1+p_i^2),2p_i/(1+p_i^2)), and
    G=(984/1000)(q_i dot q_j)+(16/1000)I.
All q_i are exact rational unit vectors and the ridge is positive, so G is a realizable rank-five residual Gram with diagonal one. The ten original off-diagonal entries are <=1/2. This is a residual candidate only, not a full kissing configuration.

The accompanying replay uses exact arithmetic in Q(sqrt(5)), with sign comparisons by integer squares. It checks that the displayed labeling minimizes T over all 5! * 2^5 = 3840 signed permutations (20 tied minimizers). E,U are invariant. It verifies T>0, E>0 and, with a=(399/5)T, b=32E, k0=(3/5)(35-U)-84T-32E, that k0+1>0 and 4ab>(k0+1)^2. For any s>0 the old B_s is k0-a s-b/s, and a s+b/s>=2sqrt(ab) follows from a square. Thus old B_s<-1 for every positive s in the displayed labeling, and for every signed permutation (old B_s decreases in T). Its subtracted nonnegative square cannot rescue the old exclusion gap for any permissible W. This is an analytic all-parameter proof, not numerical optimization over s.

For the new criterion at s=1/2, A=59/2, D=60, the exact replay establishes B-K/160>3/5 (approx. 0.61402139677). The old family fails even if allowed all signings, relabelings, parameters and permissible W. This demonstrates strict improvement over the published one-parameter family, not necessarily over the union of every earlier unpublished campaign predicate.

## Reproducibility
Run node trace_coupled_replay.js (standard BigInt only). All acceptance tests are exact; floating values are display only. The replay verifies the projector and actual rational witness, signed-permutation minimum, the universal-parameter comparison via exact squared AM–GM margin, independently expanded trace polynomial and four deliberately false controls. No third-party certificate material is redistributed. The conventional proof above establishes the continuous universal implications; tests do not substitute for them.

## Scope and status
The global problem is A(5,1/2). Tao's catalogue currently lists 40–44 (https://teorth.github.io/optimizationproblems/constants/29a.html); Tomar's 27 October 2026 preprint reports exact rational <=43 (https://www.mefyi.com/papers/kissing-numbers-five-seven/; Lean assumes zonal kernels PSD). No independent complete replay of that certificate is asserted. The new scoped result cannot establish an unrestricted <=42, since other antipodal counts and residual Gram regions remain open. No upstream catalogue PR, unrestricted record, external independent verification, full native claim-specific receipt or full Lean compilation is claimed. S192 route qualification is historical infrastructure evidence, not validation of this theorem. Earlier actual native campaign runs concerned finite arithmetic only.
