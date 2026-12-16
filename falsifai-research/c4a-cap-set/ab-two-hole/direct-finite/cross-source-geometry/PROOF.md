# Cross-source geometry and independent binary elimination

16 December 2026 — Zach Sparks / falsIF.ai; GPT-6.2 derivation and computation. **Amendment C finite geometry supplement only.** This checks the actual source alphabet dependency of the frozen conditional bounds 2.2297185 and 2.2297192. It is not an independent human review, new capacity theorem, native receipt, or catalogue submission.

## Source identity
The original input is [Gu's verify.py](https://github.com/FireflySentinel/wp-open-math-problem-llm-experiment/blob/f31ea166ae713a28124b59b8f9ae6d27719db3e9/cap-set-constant/verify.py), verified through the GitHub connector as blob da9b944b0a9221bae547a89a6f5c4e0249f93be7. Its SEED has nine rows, three 81-bit masks per row. After checking row indices, stripping leading zeroes and serializing the masks as lowercase hex separated by spaces, the SHA-256 is 01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44, exactly the pinned [Lu Table 4 reconstruction](https://github.com/zpsparks2026/optimizationproblems/tree/a03730853d8cf874d1eb2aa5e9794b3c19f5248d/falsifai-research/c4a-cap-set/ab-two-hole/self-contained-review/source-geometry) identity. This independently binds the two source routes to the same physical alphabet, rather than accepting a common cardinality as an identity check.

## Exact algebraic colour certificate
Fix the zero subset Z of an alphabet A. Represent the two nonzero ternary labels as 1+t_x, where t_x belongs to F2. A proper line with two zero labels is impossible, a line with three nonzero labels is additive precisely when all three bits agree, and a line with one zero label is additive precisely when the two nonzero bits differ. Lines wholly in Z impose no constraint. Repeated zero-sum triples are automatically additive. Thus the additive label condition is equivalent to an explicit affine system over F2.

Use independent high-pivot Gaussian elimination with the source anchors first in the ordering. Set free bits to zero and solve in increasing pivot order. Direct replay of every line verifies the resulting labels, not merely the rank or number of solutions. This replaces the source sign-graph propagation with an algebraic certificate.

* T, M, U have 160, 182, 200 points; all 16,653 unordered M pairs including repeats exclude the third point from U. In particular M and U are disjoint.
* U has 64 isolated points and 136 active points; the active colour classes have sizes 8,64,64 and are themselves caps. Its 80 binary equations have rank 72.
* E has four isolated points relative to E union C; C has eight proper lines, with its linear map to three cap fibres of four points each checked directly.
* M has 336 proper lines, 468 binary equations of rank 161, and colour classes 16,83,83. Each sign class has 24 isolated points. Its 59 active points split as 1,29,29 by 79 equations of rank 51.
* Each of the four 29-point children consists of six isolated points and a star with 11 distinct lines through one centre, 22 distinct leaves. Splitting the leaves of each line across the two signs gives genuine cap fibres of sizes 1,11,11; this follows because every proper line in that child contains its centre and exactly one leaf from each sign. All are checked directly.

This proves the finite prerequisites for Gu's Section 5 lift with the actual source weights, rather than proving the weighted recursion or coefficient recurrence again. It does not supply the universal node theorem on its own.

## Replay and limitations
Acquire the original pinned verify.py by link, then run:
`python3 verify_geometry.py verify.py`
The default mode checks the full original Git blob identity. The alternate `--extract` mode checks the normalized table identity. In this invocation DNS prevented direct raw retrieval in the local shell; the connector did retrieve the original verified blob and its SEED was transcribed into a temporary input. Actual runs were `python3 verify_geometry.py /tmp/cap_gu_seed_extract.txt --extract` and the same with `python3 -O`. Both outputs matched byte-for-byte. The full-file CLI path was not run. The normalized hash above was actually checked. There are 410 actual single-sign mutation rejections and one source-mask mutation rejection. No original table is bundled or redistributed.

Checker SHA256 b8c8da3ff73c3d916c416b28de61cb5b88d5db8b90b22bb4506c63fdde060714; result SHA256 a02d3ad7b8bc6bd39507f9fbb28ccf0066e72804f933df6da224924fa9c8f1fd. See the prior [four-gate review packet](https://github.com/zpsparks2026/optimizationproblems/blob/0e2c1721d387751c822f45d29be44d69f54917fb/falsifai-research/c4a-cap-set/ab-two-hole/direct-finite/source-theorem-review/REVIEW_PACKET.md). The original source theorem, exact macro coefficients and complete human contributor verification remain the review scope. This result is model-assisted finite source verification, not independent human review. No new record, upstream submission, NSF increment, native kernel check or Governor release.

Credit Lu for the seven-dimensional geometry and Gu for the cited alphabet construction and price theorem. No new novelty claim.
