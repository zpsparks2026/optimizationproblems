# A two-cell exact refinement for the Erdős minimum overlap constant

**Zach Sparks — falsIF.ai, 20 December 2026 (CST).** Model-assisted research directed by Zach Sparks, with GPT-6.2 preparing the mathematical construction, independently implemented replay and documentation. Human review and independent third-party certification are pending; this is an unrefereed reproducible computational proof, not a Governor release or a Lean-certified result.

## Bound

\[
 C_{1b}\le \frac{3385499465470244958419211169194852949}{8889212221811624900044209715624804352}
 <0.3808548362883250923 .
\]

This is a strict, very small improvement over the exact underlying bound in Nakul Tiruviluamala's [PR #1365](https://github.com/teorth/optimizationproblems/pull/1365) (20 December 2026 CST), not merely over its rounded display. Both constructions use \(N=219136\), \(D=2^{53}\). The old and new maximum integer overlap differ by \(3378619713192975279\), so the exact reduction in the bound is that integer divided by \(8889212221811624900044209715624804352\), approximately \(3.80081\times10^{-19}\).

## Reconstruction, without redistributing source data

Obtain the exact compressed witness from [Tiruviluamala's pinned original package](https://github.com/theslyprofessor/opt-certs-2026-12/tree/fe2c00328f700e918dc24972cebde44234f5e412/C_1b_ub_v2). File: witness_c1b_n219136.i64le.xz, Git blob 40acc9c784155d69d862f5ef25ed00d2162968a1.

    curl --fail --location https://raw.githubusercontent.com/theslyprofessor/opt-certs-2026-12/fe2c00328f700e918dc24972cebde44234f5e412/C_1b_ub_v2/witness_c1b_n219136.i64le.xz -o witness.xz
    node verify.cjs witness.xz

The compressed SHA-256 is 0bb323bf33e7def6eb487d5ebcebcf29e1e72c3d133b58b691600746783ce2f5. The decompressed signed little-endian int64 stream SHA-256 is fbdabc2de36de44a896987e2be948242271499f9be8ee92aef5c40afc6c0a615. Apply the following two zero-based index changes only:

| Index | Original height | New height |
| --- | ---: | ---: |
| 215976 | 0 | 189 |
| 48299 | 6153189175375067 | 6153189175374878 |

The reconstructed stream's SHA-256 is bf7f65d8e1fcea4ea84cd24361ff3a044d592406c8f5c3d003da647bd2265459. No original or modified witness bytes are redistributed here. Credit the exact pinned Tiruviluamala witness and its inherited Sun2026-1b, Qua2026 and Cor2026 lineage as specified by the original source. The two-cell exact descent and this independent replay are the scope of this contribution.

## Complete mathematical transfer

Use the [catalogue definition](https://github.com/teorth/optimizationproblems/blob/17acb035c4fe21598e2c83649810c93ddb005643/constants/1b.md). Partition \([-1,1]\) into \(N\) equal cells, and put \(f=q_i/D\), \(g=1-f\) on each cell, with both zero outside the interval. The verifier checks all \(0\le q_i\le D\) and \(2\sum_iq_i=ND\); these imply the required unit integral and pointwise constraints (define endpoint values consistently).

Write \(T(k)=\sum_{0\le i,i-k<N}q_i(D-q_{i-k})\). The shifted overlap at \(x=-2k/N\) is \(2T(k)/(ND^2)\). Between consecutive grid shifts the lengths of overlaps between any pair of cells are affine functions of the shift; hence their weighted sum is affine. The overlap is zero at shifts \(\pm2\). Thus the maximum over the entire continuous shift interval is exactly \(2\max_k T(k)/(ND^2)\), not a sampled approximation. A single feasible pair of functions proves an upper bound on the universal constant.

For the fixed two-cell transfer \(q'=q+s(e_i-e_j)\), define \(g_i(k)=\mathbf1_{0\le i-k<N}(D-q_{i-k})-\mathbf1_{0\le i+k<N}q_{i+k}\). Expanding the products gives
\[
T'(k)=T(k)+s(g_i(k)-g_j(k))-s^2 B(k)
\]
where \(B(0)=2\), \(B(\pm(i-j))=-1\), and \(B(k)=0\) otherwise. The replay checks this identity on all 438271 shifts against a separately recomputed full correlation, not only at the peak. For the reconstructed witness the maximum is \(3385499465470244958419211169194852949\), attained uniquely at \(k=-47600\). The displayed fraction follows since \(ND^2/2=8889212221811624900044209715624804352\).

## Exact computational certificate

The independently implemented verifier constructs the full integer polynomial product of the height vector and the reversed complement. Coefficient \(k+N-1\) equals \(T(k)\). Zero-padding to 524288 prevents cyclic aliasing. It uses five prime-modulus number-theoretic transforms and CRT reconstruction. Each prime is checked by trial division and each root is checked to have exact transform order. All modular products are integers below \(2^{52}\), representable exactly in binary64; decoded heights are integers at most \(2^{53}\), also exactly representable. CRT arithmetic and all final comparisons use BigInt. The product of the five primes is 45995615253114360231066220502427107329, strictly larger than the coefficient ceiling \(ND^2/2\), which follows from nonnegative heights and unit mass. Therefore residues determine every coefficient uniquely. The independent direct peak sum, polynomial mass identity, 438271 coefficient-wise transfer identities, four small-profile checks and five planted negative controls passed.

The actual replay was executed in a JavaScript runtime using the same computation functions in verify.cjs, on decoded bytes obtained directly from the pinned source. The Node command is a portable wrapper; it was not separately executed in Node on the full witness in this invocation. See replay.json for the observed results and exact parameters.

**Provenance and limits.** This is an exact conventional witness computation by GPT-6.2, derived from an earlier falsIF.ai research perturbation argument. Claim-specific native falsIF.ai admission/verification, Governor release, Lean kernel proof, independent human review and catalogue acceptance have not occurred. It is intended for the provisional starred route after human contributor review under the catalogue's current AI disclosure policy. No source witness data or upstream verifier code is copied into this package.
