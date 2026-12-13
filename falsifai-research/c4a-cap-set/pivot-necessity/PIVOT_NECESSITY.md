# Three necessary incidence constraints for a frozen-prefix pivot-only one-zero rule
Zach Sparks, falsIF.ai. GPT-6.2 research assistance. 2026-12-13 UTC. Scoped ordinary proof and synthetic exact witnesses; not a new cap-set capacity bound, independently reviewed result, native receipt, or Lean theorem.

## Proposition
Consider a one-zero selection rule of the pivot-incidence form used in Lu, arXiv:2611.30110, Appendix C.1–C.2: for an invertible binary matrix V, a ternary word with plus-index set I, unique zero j, and all other coordinates minus is selected in the specified orientation exactly when the leading row-pivot sets P(V_I) and P(V_(I∪{j})) form an allowed incidence P⊂Q, |Q|=|P|+1. For fixed rank s, suppose the rule depends only on these pivot sets and is stable under padding by sufficiently many trailing ambient rows. Consider incidences at fixed rank s with a common frozen nonempty prefix (every target lies after that prefix). If the selection is a cap within each fixed coordinate-sum class for EVERY invertible V and all sufficiently large ambient dimensions, then:
1. Every lower pivot set has at most one allowed upper neighbor.
2. Every upper pivot set has at most one allowed lower neighbor.
3. The directed graph on lower pivot sets, with P→P' when P'≠P and P'⊂Q for an allowed P⊂Q, has no directed triangle.
These conclusions concern the indicated pivot-only one-zero rule, not arbitrary selection functions or cap-set constructions. Conditions (1)–(2) make the incidence relation a matching.

## Proof
Use a common plus-index set A of size s−1 and three other distinct column indices i,j,k. Three cyclic ternary words have plus sets A+i,A+j,A+k, zeros j,k,i respectively, and minus on the remaining coordinates. They are distinct, their coordinatewise sum is zero in F3, and their coordinate sums agree. It suffices to arrange their three pivot incidences to belong to the rule.

Write e_r for a standard binary unit column. Assign the columns indexed by A to the unit columns of a common row set R of size s−1. In each case below the three additional columns are independent modulo those common columns; hence the columns can be extended to an invertible ambient matrix by greedily adjoining independent standard unit columns.

Lower collision: suppose P has allowed upper neighbors P+d,P+e, d<e. Select p in the frozen prefix, so p<d,e, and let R=P−p. The additional columns e_p,e_p+e_d,e_p+e_e have individual leading pivot p modulo R. Their successive cyclic pairs have pivot sets {p,d},{p,d},{p,e} modulo R. Thus the cyclic words are selected by the two incidences, contradiction.

Upper collision: suppose U has distinct allowed lower neighbors U−q,U−p, p<q. Let R=U−{p,q}, and choose a padding row t>max U. Use additional columns e_p,e_p+e_q+e_t,e_q. Their individual leading pivots modulo R are p,p,q; the successive cyclic pairs all have leading pivot sets {p,q}. The padding-stability hypothesis preserves the selected incidences. All three words are selected, contradiction.

Directed triangle: by the first two conclusions, the three distinct lower sets P1,P2,P3 have distinct matched upper sets. Each pair is adjacent in the Johnson graph (their union is the intervening upper). Three pairwise adjacent s-sets either share a common (s−1)-set R or all lie in one common (s+1)-set. Indeed write P1=R+p,P2=R+q; if P3 does not contain R, adjacency forces P3=(R−x)+p+q. The latter case would give a shared upper, impossible by (2). In the former case P1=R+p,P2=R+q,P3=R+t for distinct p,q,t. Use additional columns e_p,e_q,e_t, and the three cyclic pair pivots are exactly the three selected uppers. Contradiction.

For reversed-dual orientation, the map V→J(V^{-1})^T (with the corresponding reversal convention) is bijective, so the same constructions apply after choosing the preimage. The necessity assertion does not rely on any numerical acceptance probability. Lu's sufficient matching/triangle exclusion is cited, not re-proved as a general converse here. The nonempty prefix ensures the lower-collision witness has p<d,e; no assertion is made when this fails. The padding hypothesis matters in the upper-collision case.

## Reproduction and scoped interpretation
Synthetic exact tests independently compute pivot sets by row rank, complete the columns to GL(b,2), and check three distinct equal-sum ternary words and their coordinatewise zero sum. Enumerate b=3,...,8. Results: 1524 lower collisions; 1023 upper collisions; 5122 directed star triangles; 7669 explicit witnesses total; 7 removed-edge negative controls. These finite controls corroborate the ordinary proof and are not its logical basis.

The constraints cannot simply be relaxed in this architecture to improve the one-zero coefficient. A changed matching must continue satisfying all three, and its own joint reader construction remains a separate requirement. No asymptotic rate increase follows from this note. Attribution: Lu's pivot-incidence framework, arXiv:2611.30110, Appendix C; proof above is a scoped independently derived converse, with novelty not asserted pending literature and independent review. No third-party source tables included.
