# Universal exclusion of three one-zero words via two five-dimensional diagrams

15 December 2026 — Zach Sparks / falsIF.ai, with GPT-6.2 mathematical derivation and exact computation. **Conditional research supplement, not a competitive cap witness, catalogue submission, human review, native receipt, or Lean/kernel certificate.**

This independently replaces the three-profile graph case analysis in Gu's simultaneous node proof by a dimension-five reduction and an exhaustive finite certificate. It does not replace Gu's other results. The precise source is Wu's FlagTable.lean at commit 39a732e2b70092dc748e480d9ffdb79ef74fb9a7, Git blob 57f231d7846da6195f0bce23b5779efb80757313, and Gu's proof (Sections 2–4) at f31ea166ae713a28124b59b8f9ae6d27719db3e9, blob c14a271c6da6bcf23fc3562569209aa025161328. Original table and code are not redistributed.

## 1. Statement and hypotheses

Let T be a full-column-rank binary matrix on b columns, with a sufficiently long row sequence for each selected seven-row window. Gu's acceptance test for a word with one zero uses the oriented plus set S (reverse signs if the plus count is less than three), U=S union {zero position}, the prefix ending at the (h-3)-rd pivot of S (empty if h=3), where h=|S|, identical pivots of U and S through that prefix, and one of Wu's 114 selected profile edges on the next seven rows, with block widths (1,2,2,1,1). Each block profile is the image on that block of vectors vanishing on all earlier rows.

**Theorem:** if three accepted one-zero words in F3^b sum to zero and have equal coordinate sums, they are identical.

If two zero positions coincide, so does the third, and every remaining coordinate must have three equal nonzero entries. Otherwise the three zero positions are distinct and at every other position the three signs agree. Their plus counts differ by at most two and are congruent mod 3 by equality of coordinate sums. They are therefore equal. Each word has exactly one plus, one minus and one zero at the three special positions. They use the same orientation. With K the span of the common oriented plus columns, and x_1,x_2,x_3 the three special columns in cyclic order, the three lower and upper spaces are

    V_i = K + <x_i>,    W_i = V_i + V_{i+1},  i mod 3.

The x_i are independent modulo K by full column rank. Write h=dim V_i; dim K=h-1 and dim H=h+2 for H=V_1+V_2+V_3.

## 2. The common prefix and the residual space

Let p_i be the prefix stopping row for V_i and let p=min_i p_i. At every truncation through p, the accepted edge rule implies that the projected ranks of W_i and V_i coincide. Since V_{i+1} is contained in W_i, the three lower projected ranks form a cyclic chain of inequalities and are equal. At p each rank is h-3, so each prefix ends there (also when h=3). Let P be projection on that common prefix. The inclusions P(V_i),P(V_{i+1}) in P(W_i) and equality of dimensions give

    P(V_1)=P(V_2)=P(V_3)=P(W_i)=P(H)=D,
    dim D=h-3.

Consequently H_0=H intersect ker P has dimension 5, V_i intersect H_0 has dimension 3 and W_i intersect H_0 has dimension 4. The projection P(K) has codimension 0 or 1 in D because K has codimension 1 in V_i. These are the only two cases. This reduction does not assume that kernels commute with taking sums.

Case A: P(K)=D. Choose k_i in K so that y_i=x_i+k_i is zero on the prefix. The three y_i are independent modulo K. K_0=K intersect ker P has dimension 2 and

    H_0=K_0 + <y_1,y_2,y_3>,
    V_i intersect H_0=K_0+<y_i>,
    W_i intersect H_0=K_0+<y_i,y_{i+1}>.

The displayed sums are direct modulo K_0. With an ordered basis of K_0 and then y_1,y_2,y_3, the lower spaces in F2^5 have bit-mask bases [1,2,4], [1,2,8], [1,2,16] and the respective upper bases are [1,2,4,8], [1,2,8,16], [1,2,16,4].

Case B: P(K) has codimension 1 in D. Every P(x_i) has the same nonzero quotient in D/P(K). Choose a representative d of that quotient and k_i in K so that P(y_i)=d for y_i=x_i+k_i. The space K_0 has dimension 3. A combination of the y_i can have its prefix cleared by K only if its coefficient parity is even. The two differences y_1+y_2 and y_2+y_3 are independent modulo K because the three x_i are independent modulo K. Their sum is y_3+y_1. It follows that

    H_0=K_0 + <y_1+y_2,y_2+y_3>,
    V_i intersect H_0=K_0,
    W_i intersect H_0=K_0+<y_i+y_{i+1}>.

In an ordered basis of K_0 followed by the two differences, the lower spaces all have mask basis [1,2,4]; the upper bases are [1,2,4,8], [1,2,4,16], [1,2,4,24]. This also proves that the three difference lines are distinct modulo K_0; treating the upper residuals as sums of the lower residuals in this case would be wrong.

Thus in either case, each of the next seven rows restricts to a binary linear functional on the SAME five-dimensional space. Every actual window is represented by one of the 32^7 possible lists of seven five-bit row masks in its case, whether or not those masks could extend to a complete full-rank matrix. Allowing all such windows is a safe overapproximation.

## 3. Exact finite certificate

For a lower or upper space A of the fixed diagram, its block image is obtained by taking A intersect the kernel of the preceding window rows, and mapping by the current one or two rows. This is precisely the image in the definition of the selected profile, since the common prefix already vanished. It is not the raw projection of A. For a one-row block the image is zero or the whole line. For a two-row block its digit is 0 for zero, 1 for <01>, 2 for <10>, 3 for <11>, 4 for the whole plane (row zero is the low bit).

The first verifier, compressed_cycle.cjs, uses the actual subspaces as sets of all binary vectors, encodes the kernel as a 32-bit bitset, evaluates both lower and upper block images directly, and prunes a branch only if at least one pair of partial profiles cannot extend to any selected source edge. Representatives of row masks with equal restriction to the current kernel have identical future effects; the multiplicity is the size of the equivalence class. At a two-row block both restrictions are taken on the same pre-block kernel. The new kernel is its intersection with both new row kernels. A memo key contains block index, current kernel and the three remaining edge-candidate sets. Induction on the remaining blocks proves the count is exact.

The second verifier, row_span_cycle.cjs, instead represents the span P' of preceding rows in the dual of F2^5. It represents each subspace by a basis, restricts P' to that basis, and determines the block digit by testing whether the new row restrictions and, for width two, their sum lie in the restricted span. This uses the fact that a functional vanishes on the common kernel of preceding rows if and only if it belongs to their span. For example, if both new restrictions are outside the previous span but their sum lies inside, the image is the diagonal line. A row can be taken modulo P'; each coset has |P'| representatives. At a width-two block, both rows are chosen modulo the pre-block P', not sequentially, and the multiplicity is |P'|^2. The iterative DP key is the actual prefix row span and all six partial profile integers. It independently counts all rejected complete raw matrices by multiplying each newly rejected raw prefix count by 32^(remaining rows).

For both diagrams the two independent implementations give zero surviving matrices on the actual table. The second proof's exact coverage is:

| Diagram | After 1 row | After 3 rows | After 5 rows | After 6 rows | After 7 rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 32 | 28688 | 1926468 | 5696448 | 0 |
| B | 32 | 30716 | 2567712 | 9268224 | 0 |

The sum of all disjoint rejected full-matrix classes is 34359738368=32^7 for A and separately for B. No acceptance remains. Both programs also detect concrete allowed triples when all rank-one profile edges (not the original selected 114) are permitted. In A the raw row masks [0,0,0,0,0,12,20] give edges (50,150),(50,150),(100,150). In B masks [0,0,0,0,0,8,16] give (0,50),(0,100),(0,50). These are nonvacuous controls on the diagram search, not physical competitive examples.

Every accepted cyclic triple would give a surviving matrix in one of A/B by Sections 1–2. The exact zero count therefore contradicts distinct zero positions for all b and all permitted full-rank input matrices. This proves the stated universal exclusion using only the source edge table, rather than needing to invoke its separate graph conditions and handle repeated profiles by ad hoc arguments.

## 4. Reproduction and remaining scope

Obtain the source table lawfully from https://github.com/deletfsi/cap-set-growth-constant/blob/39a732e2b70092dc748e480d9ffdb79ef74fb9a7/versions/v4/FlagTable.lean . Both Node wrappers independently verify the Git blob identity before parsing. Run:

    node compressed_cycle.cjs FlagTable.lean > replay.json
    node row_span_cycle.cjs FlagTable.lean > row_span_replay.json

The two core functions were actually executed twice each in the tool-enabled JavaScript environment against connector-fetched source of the stated blob; their respective outputs agreed exactly. The filesystem wrappers have not yet executed in the local container because anonymous raw-source DNS failed there. No third-party verifier was executed, and no source table is embedded.

The universal one-zero exclusion is one exact ordinary computational proof component. The mixed-word endpoint readers, acceptance probabilities, full finite weighted-block recursion, physical alphabet lifting, macro synchronization and trace/strict transfer must still be bound to the complete direct proof and reviewed. See the existing source law at https://github.com/zpsparks2026/optimizationproblems/blob/12f91683cf08714dbda9419e30bda6e844b022bc/falsifai-research/c4a-cap-set/ab-two-hole/gu-rate-transfer/finite-node-law/FINITE_NODE_LAW.md and direct finite proof at https://github.com/zpsparks2026/optimizationproblems/blob/098903126c261cec98a7427cac2140e9d5e5fd69/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/PROOF.md . The direct proof's shorter 2.2297185 and primary 2.2297192 remain unchanged. This supplement alone proves neither. Credit Gu for the simultaneous-node law and original graph argument; Wu/deletfsi for the selected edge table. The residual reduction and independent exact finite-window certificates are new work in this campaign, not a verified novelty claim.

Current catalogue human-contributor review requirement remains unattested. No native or kernel execution, independent admission, upstream submission or record count is implied. For human review, the key new obligations are only (i) the common-prefix rank equality, (ii) the two residual normal forms and (iii) the finite DP semantics and pinned-source identity, rather than all of the older graph case distinctions.
