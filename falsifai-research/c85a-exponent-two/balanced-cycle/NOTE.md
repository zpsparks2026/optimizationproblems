# Permanent block balancing in the high-order cycle construction

Zach Sparks (falsIF.ai), GPT-6.2 analytical assistance, 14 December 2026. **Conditional quantitative corollary of André Röhrig's public exponent-one construction, not a new exponent, independent proof of that construction, native/kernel certification, or priority claim.** Source: [Röhrig, pinned proof](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md), blob 1b862a9114a18c672f626b02067d07b03bc0d61b, and [PR803](https://github.com/teorth/optimizationproblems/pull/803), open on 14 December. We build on the [preceding quantitative majorants](https://github.com/zpsparks2026/optimizationproblems/tree/e6acb809f535f2064b12dd0a889086208eeb2b80/falsifai-research/c85a-exponent-two/quantitative-cycle). The underlying construction is Röhrig's and the block commutator template is Tao's. No third-party source files are copied.

## Main claim

Conditional on the cited matching and transfer construction, put s=log_2(1/eps). For every infinite-dimensional complex Hilbert space H and s>=32768,

    m_H(eps) <= 3s * 2^(500*(log_2(3s))^(2/3)).

This replaces the earlier conditional exponent 3/4 in the subpower overhead by 2/3. It does not establish O(s), nor improve the exponent-one catalogue candidate.

## 1. Separate similarities, shared diagonal

Use the previous quantitative note's M=2^(10K+1), d=1+KM, Q=4K+4, C=8Md, A=(3QC)^K. Its stage induction bounds every completed return from depth j by A^(j+1). All forward edges have weight one. The earlier final bound applied the coefficient majorant to unscaled blocks; this loses a factor A^K.

For each partition separately define an invertible diagonal operator S_v or S_w by the entry A^depth, with depth zero at that partition's centers. Both are bounded by A^K and their inverses by 1 for each fixed K, including on the infinite vertex set. They commute with the common label operator u. Replace the two edge operators by v'=S_v v S_v^(-1) and w'=S_w w S_w^(-1). These are separate similarities, not a joint conjugation of the original F. A forward edge becomes A; a return at depth j becomes at most A^(j+1) A^(-j)=A. Both new blocks have maximum absolute row sum <=d A.

The diagonalization equation (6) of the source is equivariant under any constant invertible diagonal similarity S: G'=SGS^(-1), Lambda'=Lambda. Indeed S commutes with u and the diagonal Lambda; the derivative commutes with constant S; the zero-diagonal gauge and G_0=I are preserved. Equivalently, the coefficient recurrence determines the same diagonal coefficients after conjugation, by uniqueness. Apply independently to the two partitions: Lambda^v and Lambda^w are unchanged on the common vertex basis, so the complete discrepancy Delta=Lambda^v+z^2 I-Lambda^w is unchanged, not merely its first K+1 coefficients. The modified F is constructed anew from G'^v, G'^w and the original diagonal correction R, with constant term I. No product of the two similarities and no condition-number penalty occurs in the final norm product because the Tao matrices use v',w' directly.

## 2. Improved uniform coefficient budget

Use the same absolute-row-sum recurrence and Catalan majorant from the previous note, now on the already balanced blocks. Their row bound b=dA implies 4M(b+1)<=8MdA=CA. Conversion to Hilbert operator norm costs at most sqrt(d) <= d, hence

    L=C d A,
    ||G_m||, ||Lambda_m|| <= L^m  (1<=m<=n),
    ||u||, ||v'||, ||w'|| <= L.

All block sizes and norms are uniformly bounded for fixed K, so the direct sums are bounded in the infinite-dimensional construction. The exact inequalities from the prior note are M<=2^(11K), d<=2^(12K), C<=2^(26K), Q<=2^(3K), 3QC<=2^(31K). Therefore

    L<=2^(31K^2+38K)<=2^(69K^2).

This reduces the majorant growth by a full power of K. No inverse-gap assumption was removed; the minimum spectral gap is still 1/M.

## 3. Refined radius and transfer

Take n>=K+1 and rho=(8L)^(-1)*(n L^2)^(-1/K), so L rho<=1/8. The weighted truncated series norm is submultiplicative. Each positive-degree gauge part has norm <=1/7; the integrated diagonal discrepancy satisfies

    ||P||_rho <= 2n L^2 (L rho)^K/(1-L rho)
               <= 16/(7*8^K) <= 1.

Thus ||F||_rho <4, by the same geometric-inverse and exponential estimates. The prior note's explicit final transfer gives product <=120 L n rho^(-2), error <=88 L n rho^(-2) 2^(-n). The same bound covers both, with the latter multiplied by 2^(-n):

    B(n,K)=7680 L^(3+4/K) n^(1+2/K)
         <= n * 2^(93K^2+238K+165+2 log_2(n)/K)
         <= n * 2^(496K^2+2 log_2(n)/K).

For the middle bound expand (3+4/K)(31K^2+38K) and use 7680<2^13. For the last bound use 3+4/K<=7 and log_2 L<=69K^2. This radius is optional for the coarse 2/3 result; the prior rho=(8L^3)^(-1)n^(-1/K) also works.

Let t=log_2 n>=16 and K=floor(t^(1/3)). Then K>=t^(1/3)/2, K<=t^(1/3), n>=K+1 and

    496K^2+2t/K <= 500 t^(2/3).

Since t^(1/3)>=5/2, t+500t^(2/3)<=201t<=2^(t-1) for t>=16 (2^t/t is increasing there). The residual is therefore at most 2^(-n/2). For s>=32768 choose n=ceil(2s)<=3s to get the claim. One can tighten the large-t constant further: for t>=93 take K=floor((t/93)^(1/3)); since 4<93^(1/3)<5, the middle exponent is <=25t^(2/3)+60t^(1/3)+165<=51t^(2/3). This yields the same display with 51 for s>=2^92, and is not needed for the main bound.

## Scope and reproduction

Run check.js with Node.js. Exact modular recurrence tests use two primes, distinct labels, two different role assignments and independent similarity factors; the controls scale forward edges without compensating returns and must change a diagonal coefficient. They verify the finite identities, not universal proof by enumeration. BigInt controls check the explicit integer envelopes and rounding. No arbitrary infinite-dimensional conclusion is inferred solely from the finite tests. The analytical argument above provides the conditional transfer through the cited source. Independent review of the underlying PR803 construction, actual native evaluation and full kernel certification are outstanding. The existing exponent-two entry is separate; no new catalogue or NSF record is claimed.
