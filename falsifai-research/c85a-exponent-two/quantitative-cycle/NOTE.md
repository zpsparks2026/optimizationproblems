# Explicit quantitative majorants for the high-order cycle construction

Zach Sparks (falsIF.ai), GPT-6.2 analytical assistance, 14 December 2026. **Provisional derived quantitative corollary of André Röhrig's public exponent-one argument, not a claim of priority for that argument, a new catalogue exponent, an independent referee report, or native/kernel certification.** The source remains attributed to Röhrig. This is an independently written estimate, not a redistribution of his manuscript or code. Source: [pinned written proof](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md), blob 1b862a9114a18c672f626b02067d07b03bc0d61b, and [PR 803](https://github.com/teorth/optimizationproblems/pull/803), open at audit. Its underlying cycle matching and commutator template are credited to Röhrig and Tao respectively. No assumption that PR 803 has been accepted; this note is contingent on the mathematical validity of the cited construction. The historical [Sparks exponent-two contribution](https://github.com/teorth/optimizationproblems/pull/681) remains a separate provisional result.

## Claim and scope

For an infinite-dimensional complex Hilbert space H, denote by m_H(eps) the catalogue infimum of norm products for commutator error at most eps. We track the dependence on the matching order K in the cited construction, rather than taking K fixed without quantitative control. With s=log_2(1/eps), the resulting estimate, for s>=32768, is

    m_H(eps) <= 3s * 2^(717*(log_2(3s))^(3/4)).

This is a subpower correction to the logarithmic scale. It is eventually smaller than any fixed s^(1+alpha), alpha>0, but does not imply O(s), improve exponent one, or purport to be the best quantitative consequence of the source.

## 1. Reduce arm count by tracking residues on a single arm

Use the cited two-partition construction with K>=1, and set Q=4K+4, M=2^(10K+1), d=1+KM. The center label a_c has sign opposite to all its arm labels. Within a particular arm i, the label at depth r is signed (2r+i/M), so differences along that arm are exactly 2|r-l| in magnitude. Labels in each block are distinct and gaps at least 1/M; all gaps are at most Q. These statements follow directly from the source label assignment, regardless of the bijection used for the partitions.

For the cycle through center and depths 1,...,j, denote the residue denominator at y by P(y)=product of a_y-a_x over the other cycle vertices. For y at depth l<=j, cancel the common center-y gap in |P(c)/P(y)|. The remaining numerator is at most (4K+2)^(j-1) and the denominator is exactly 2^(j-1)(l-1)!(j-l)!. Hence

    |P(c)/P(y)| <= (4K+2)^(j-1)/(2^(j-1)(l-1)!(j-l)!)
                 <= (4K+2)^(j-1)/(j-1)!
                 <= exp(4K+2) < 3^(6K) < 2^(10K).

The middle inequality uses binom(j-1,l-1)<=2^(j-1). Thus sharing a center correction over M arms yields a coefficient at any noncentral vertex of magnitude <=1/2, as needed for the source's sup-norm contraction, with M exponential in K instead of its more conservative stated M. The return-weight update multiplier |P(c)|/M need not now be <=1/2: retain the honest bound Q^j. No assumption of small sibling spectral gaps is dropped; the global minimum 1/M is retained in the later norm estimates.

## 2. Depth-scaled majorant for the nonlinear matching stages

For the coefficient recurrence of the cited finite-block diagonalization, use the absolute row-sum norm. For a row-sum bound b>=1 on the edge matrix, t=1/n, and 1<=m<=n, its recurrence gives g_0=1, g_{-1}=0 and

    g_m <= M (g_{m-2} + b * sum_{i=0}^{m-1} g_i g_{m-1-i}),
    ||Lambda_m||_row <= b*g_{m-1}.

This uses the actual entrywise division by gaps >=1/M, the diagonal coefficient bound, and |t(m-2)|<=1. Writing B0=M(b+1), induction with the Catalan numbers T_m gives g_m<=B0^m T_m: the normalized coefficient budget is M/B0^2+Mb/B0<=1, and T_{m-2}<=T_m. Since T_m<=4^m, the bound is (4B0)^m.

At the start of stage j (1<=j<=K) let every already inserted return at depth l<j have magnitude <=A^(l+1), A>=1. All later returns are zero. Conjugate each finite block by the diagonal with entries A^depth, center depth zero. The forward edges then have magnitude A and the earlier returns have magnitude <=A. Diagonal series coefficients are unchanged by this constant diagonal conjugacy (it commutes with the diagonal label matrix and formal derivative, and preserves the zero-diagonal gauge). The conjugated edge row-sum is <=dA, so with C=8Md the preceding estimate gives diagonal coefficient bound (CA)^m for m<=n. In particular, taking n>=K+1, the discrepancy e at order j+1 has sup norm <=3(CA)^(j+1), including the quadratic identity term.

The source center-correction map has Lipschitz factor <=1/2 by Section 1, on the complete space of bounded real vertex families. Its fixed point has sup norm <=6(CA)^(j+1). The new return at depth j is at most Q^j times this quantity, which is <=(3QCA)^(j+1). Earlier coefficients remain unchanged by the source's minimal-cycle-length argument. Thus the induction closes with A replaced by 3QCA at every stage. After K stages, A=(3QC)^K bounds all returns at depth l by A^(l+1). This is an actual uniform bound, not an estimate depending on a finite truncation of the vertex graph.

For the completed, unscaled block matrices the row-sum bound is d A^(K+1). Applying the same Catalan estimate and converting row-sum to Hilbert operator norm at cost <=sqrt(d) gives

    L = C*d*A^(K+1),
    ||G_m||, ||Lambda_m|| <= L^m   (1<=m<=n).

Also ||u||<=Q<=L and ||v||,||w||<=L. All estimates hold for the bounded direct sums because each partition is disjoint, each block has the same finite size, and the bounds are uniform. The cycle matching, fixed-point identity and earlier-coefficient invariance used here are those of the source, reviewed at the pinned revision; no claim of having independently kernel-checked them.

## 3. Transfer to norm product and error

In the cited truncated formal-series construction the residual diagonal discrepancy starts in degree K+2. With rho=(8L^3)^(-1)*n^(-1/K), the rho-weighted coefficient sum of each positive-degree gauge part is <=1/7. The integrated diagonal discrepancy P has norm <=2n L^2 (L rho)^K/(1-L rho)<=1. The exponential and inverse gauge then give ||F||_rho<4, by submultiplicativity, (8/7)*exp(1)*(7/6)<4. Consequently the coefficients c_j of the source's commutator column satisfy ||c_j||<=4rho^(-j-1). This uses the exact truncated-series product rule and the common diagonal, not an approximate coefficient comparison.

For completeness track constants in the final similarity of the cited Tao matrices. Let q=2/rho, n>=K+1, n>=2. The conjugated last column of c_j has norm <=8/rho, by triangle inequality and geometric summation; multiplication on the right by u costs <=Q. Thus

    ||X|| <= 10/rho,
    ||D|| <= n(10Q+L+1)/rho <= 12Ln/rho.

All but the first row of the residual last column vanish by the source coefficient identities. Its first row before similarity has norm at most 44 n L rho^(-n-1), from the bracket with v, the next-row term, and the product involving [u,c_0]. Conjugation multiplies this corner by q^(1-n), giving error <=88 n L rho^(-2) 2^(-n). Both the product and the error therefore obey

    product <= 7680 L^7 n^(1+2/K),
    error   <= 7680 L^7 n^(1+2/K) 2^(-n).

The source infinite-dimensional transfer by amplification is norm preserving for every infinite Hilbert dimension. The proof uses no finite matrix approximation to the identity commutator.

## 4. Optimize the explicit matching order

For K>=1, M<=2^(11K), d<=2^(12K), C<=2^(26K), Q<=2^(3K), and 3QC<=2^(31K). Hence A<=2^(31K^2) and L<=2^(38K+31K^2(K+1))<=2^(100K^3). In particular 7680 L^7<=2^(713K^3).

Take n>=16 and K=floor((log_2 n)^(1/4)); then n>=K+1, K>= (log_2 n)^(1/4)/2. Both product and error are bounded by n*2^(717*(log_2 n)^(3/4)), the latter multiplied by 2^(-n). Indeed 713K^3+2log_2(n)/K<=717(log_2 n)^(3/4). For n>=2^16, put t=log_2 n>=16; t+717t^(3/4)<=360t<=2^(t-1)=n/2, by monotonicity of 2^t/t. Thus error<=2^(-n/2). For s>=32768, n=ceil(2s) is admissible, n<=3s, proving the stated bound.

## Integrity and reproduction

Run check.js with Node.js for exact integer tests of the residue bound, coefficient-budget inequalities, stage enlargement, exponent majorants, and weakened undiluted controls. The calculations supplement the analytic inequalities; they are not a proof by enumeration. The result is based on the public competing construction; no claim of a new catalogue record, endpoint O(log(1/eps)), novelty, independent review, kernel replay, native execution, or Governor release. The source-matched full operator proof and new K-dependent estimates need independent validation. The earlier exponent-two proof was also checked in this sprint at public blob a519ff3530de769d84485ccd122347beb81db779: the weighted right-inverse norm, boundary-source invariant ball, nonlinear contraction and final norm transfer are internally consistent on rereading; no new independent assurance or record is implied. No competitor source or code is redistributed.
