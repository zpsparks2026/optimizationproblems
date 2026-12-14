# Signed-star fourth matching requires a nontrivial directed current

Zach Sparks (falsIF.ai), with GPT-6.2, 2026-12-14. Scoped analytical research note, not a universal commutator exponent or a catalogue record. Inherits the differential diagonal matching construction of André Röhrig (PR803) and our support-gap note. The potential argument uses elementary telescoping and total variation; no novelty claim.

## Theorem
Fix integer m>=2. In the equal-flow, two-partition scalar-star model each block v has center a and m children with labels b_j, distinct within the block, real, in a common interval of diameter D>0. Partition sign sigma reverses at every child. The prescribed second-order diagonal is alpha_0=-sigma*m/(m-1), alpha_j=sigma/(m-1). Star products are B_0j B_j0=alpha_j(b_j-a), with arbitrary signs allowed. Assume only a uniform parent-child gap |b_j-a|>=g>0 (no uniform sibling gap needed). Define the fourth-order diagonal by (A+zB)G-t z^3 G'=G Lambda, G_0=I and diag G_k=0 for k>=1, with common real |t|<m/(m-1). Let e bound the absolute leaf-to-child-center fourth-order mismatch everywhere. Set
    c_min=(m-|t|(m-1))/(m-1)^2,
    Rbar=m-m^2(m-1)/(2*(m^2-t^2(m-1)^2)),
    Hstar=1-2*Rbar/(m*(m+1)) >= (m-1)/m.
Choose any root and at each step a child uniformly, counting multiplicities even on directed cycles. For positive even N let mu_N be the average joint law of the parent and child labels over levels 0 through N-1; let V_N=TV(mu_N,mu_N^T), with TV=one half the l1 norm. For every beta>=0 let
    K_beta=sup_{g<=d<=D} (D-d)*|1/d-beta*d|.
Then
    e >= ((m+1)*c_min/D)*max(0,Hstar-K_beta*liminf_{N even -> infinity} V_N).
In particular, for g>=2D/5, take beta=17/(4D^2); K_beta<=12/25. Even with maximal nonreversibility, e >= (m+1)*c_min/(50D)>0. Thus no exact fourth matching of this real equal-flow scalar-star class can have all parent-child gaps at least 40% of the full label diameter. This excludes a class beyond the stationary reversible barrier, without assuming any stationary state law, bounded higher coefficients or uniform sibling gaps. For smaller g it gives a necessary quantitative lower bound on directed label current, not a construction or impossibility theorem for every gap.

## Proof
Translate labels into [-D/2,D/2]. Translation leaves all gaps, diagonal coefficients of positive degree and mismatch unchanged. Write W_v=sum_j 1/(b_j-a), c_sigma=(m+sigma*t*(m-1))/(m-1)^2 and q_sigma=1/(m+sigma*t*(m-1)). The fourth-order formulas in the support-gap note follow directly from coefficient comparison, and remain valid for arbitrary signed products, since they depend only on B_0j B_j0. At center v the fourth coefficient is c_{-sigma} W_v; at leaf b_j it is
    (m-1)^(-2)*sum_{i!=j}1/(b_j-b_i) - c_sigma/(b_j-a).
The child center has sign -sigma, so its coefficient is c_sigma W_child. Denote the difference leaf minus child by delta_j. Then
    delta_j/c_sigma=q_sigma*sum_{i!=j}1/(b_j-b_i)-1/(b_j-a)-W_child.
Multiply by b_j and sum. Each unordered sibling pair contributes exactly 1 to the double reciprocal sum, and sum_j b_j/(b_j-a)=m+a W_v. Consequently
    sum_j b_j delta_j/c_sigma = -R_sigma-a W_v-sum_j b_j W_child,
    R_sigma=m-q_sigma*m*(m-1)/2.
This is valid with arbitrary signs, nonzero t, and no sibling-gap bound. Since c_sigma>=c_min and |delta_j|<=e, the left has magnitude <=m D e/(2c_min).

Let Z_k=E[A_k W_k], where A_k is the center label at step k. Then |Z_k|<=m D/(2g). Taking expectations gives
    |m Z_(k+1)+Z_k+R_sigma(k)|<=m D e/(2c_min).
Average over even N and use the exact alternating sign average of R_sigma, namely Rbar. With Zbar=N^(-1)sum_(k=0)^(N-1) Z_k, telescoping yields
    |(m+1)Zbar+Rbar|<=m D e/(2c_min)+m^2 D/(gN).
Define H(A,B)=(A+B)/(B-A). Since A/(B-A)=(H-1)/2 and the child is uniform, E_mu_N H=1+2Zbar/m. Hence
    |E_mu_N H-Hstar|<=D e/((m+1)c_min)+2m D/((m+1)gN).
For the antisymmetric function F_beta(A,B)=H(A,B)-beta*(B^2-A^2), one has |A+B|<=D-|B-A| and therefore |F_beta|<=K_beta. By antisymmetry and the definition of total variation, |E_mu_N F_beta|<=K_beta V_N. The subtracted term is a telescoping difference of a bounded potential: |E_mu_N beta*(B^2-A^2)|<=beta D^2/(4N). These yield
    Hstar<=K_beta V_N+D e/((m+1)c_min)+2m D/((m+1)gN)+beta D^2/(4N).
Take liminf along even N and use e>=0. This proves the first inequality, even if no stationary measure exists.

For the explicit gap exclusion, put x=d/D in [2/5,1], beta=17/(4D^2). The expression is (1-x)|1/x-17x/4|. Where the inner difference is nonnegative, both nonnegative factors decrease with x, so the maximum is at 2/5 and equals 12/25. For the negative branch the bound by 12/25 is equivalent (multiply by 100x>0) to P(x)=425x^3-425x^2-52x+100>=0. Set y=x-3/4>=-7/20. Then P=79/64+(443/16)y+(2125/4)y^2+425y^3 >=79/64+(443/16)y+(765/2)y^2>0, because its minimum is at least 79/64-(443/16)^2/1530>0. Thus K_beta<=12/25. Since Hstar>=1/2 and V_N<=1, the residual is at least (m+1)c_min/(50D). QED.

## Reproduction, limits and attribution
Run node check.js. The exact rational supplemental checker rederives the order-four diagonal using the matrix coefficient recurrence on signed star products (including nonzero positive and negative t), checks the weighted identity against arbitrary child W values, rejects derivative-sign mutation, checks the rational potential envelope and the exact quadratic minimum, antisymmetry, and finite telescoping. Finite checks are not the universal proof; the derivation above is. No third-party source copied.
Sources: support-gap/NOTE.md at https://github.com/zpsparks2026/optimizationproblems/blob/a756e83c3ddde322e05b2c4b6495695c34087f38/falsifai-research/c85a-exponent-two/support-gap/NOTE.md ; Röhrig's pending PR https://github.com/teorth/optimizationproblems/pull/803 ; catalogue https://teorth.github.io/optimizationproblems/constants/85a.html . The latter lists Sparks exponent 2* (provisional). Röhrig's claimed exponent 1 does not settle the linear logarithmic endpoint. This note gives no new exponent or bound on m_H. Independent mathematical review and claim-specific native/Lean execution remain outstanding; no Governor release claimed.
