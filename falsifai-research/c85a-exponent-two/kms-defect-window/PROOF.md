# Exact one-defect window and even first wraps in C030

Zach Sparks (falsIF.ai), 20 December 2026. Derivation and same-agent exact arithmetic by GPT-6.2. Amendment C scoped companion, not a new catalogue exponent or universal record; independent external and full native validation pending. Inherits Tao (2019), the [C030 analytical proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), [general mixed recursion](https://github.com/zpsparks2026/optimizationproblems/tree/429a6df8072c454daa8558299d556a68d8a77135/falsifai-research/c85a-exponent-two/kms-general-wrap/) and [odd first-wrap all-word formula](https://github.com/zpsparks2026/optimizationproblems/tree/055e1cac5ffa7fbf24098e6e09b232ddb72773a2/falsifai-research/c85a-exponent-two/kms-all-words/). No novelty claimed for normal ordering or KMS traces.

## 1. Defect hierarchy, exact below the second wrap

Use the pinned C030 operators D=D0, X=X0, F=[D,X]-I supported in block (1,n); t=(sqrt(5)-1)/2, b=1-t, and outer KMS state tau. The grades of D,X,F are 1,-1,0. For a word with q defects and L ordinary letters, every nonzero diagonal block path requires at least n-1 ordinary letters in each cyclic gap between defects: each F jumps from row index 1 to column index n when following products left to right, and each ordinary block decreases the current index by at most one. Thus tau is zero unless L>=q(n-1). The same argument gives zero for any word with a shorter cyclic gap even when total length passes the threshold. Normal ordering replaces DX by XD+I+F. The expanded length L+2q never increases. In particular a balanced D/X word of length 2m can generate at most floor(2m/(n+1)) contributing defects. These statements use the actual infinite-dimensional block form, not finite scalar matrices.

Let k=floor(n/2), K_j=tau(F X^j D^j) and H_j=tau(X^j D^j). Then K_j=0 for j<k. For j<n, any balanced ordinary word w with j X and j D has exact anchored trace

    tau(F w)=sum_{h=0}^j R_h(w) K_{j-h},

where R_h are the ordinary Weyl normal-order coefficients defined by DX=XD+I, with h identity contractions. Proof: swapping adjacent DX behind F generates a second F, whose trace vanishes by the preceding cutoff since there would be at most 2j-2 ordinary letters and 2j-2<2(n-1). Identity terms preserve the anchored form at a smaller j. Recursion terminates by inversions and length; ordinary Weyl normal ordering is unique (e.g. polynomial differentiation and multiplication model).

For every 1<=m<=n the exact triangular sorted-moment identity is

    (t-1) H_m = m H_(m-1)
      + sum_{i=0}^{m-1} t^(-i) sum_{h=0}^i
          binom(m-1,h) binom(i,h) h! K_(m-1-h).

Indeed expand D X^m by the exact commutator, multiply D^(m-1) on the right and rotate the initial D (KMS factor t). The i-th defect term rotates an initial X^i (factor t^(-i)) to yield F X^(m-1-i) D^(m-1) X^i. Ordinary normal ordering of the latter gives the coefficients displayed. H_0=1. The coefficient of K_(m-1) in the right side is sum_i t^(-i)>0. Hence the entire vector K_0,...,K_(n-1) can also be recovered uniquely from H_0,...,H_n.

For any balanced w=P DX Q, w'=P XD Q, at m<=n,

    tau(w)-tau(w')=tau(PQ)+t^deg(P) sum_h R_h(QP) K_(m-1-h).

Together with the sorted recurrence, this determines every trace at this length in terms of just n-k potentially nonzero scalars, not exponentially many word-dependent unknowns. The formula does not assume arbitrary K_j are realized by a C*-algebra, and makes no numerical claim for the unevaluated later K_j.

For all degrees the same anchored procedure terminates: rotate a defect to the front and normal order each F-free gap, creating identity or additional defect terms with fewer ordinary letters; swaps decrease gap inversions. Thus the canonical unknowns are traces of F X^a1 D^b1 ... F X^aq D^bq with the same cutoff, plus sorted H_m determined by the exact commutator expansion and shorter-degree anchored traces. For the first possible two-defect terms, m=n+1, exactly n-1 ordinary letters must occupy each gap and all must be lower shifts. If N=n-1 and p of the D letters occur in the first gap, the only new two-defect scalar types are

    T_p = w_1 delta^(-N) phi(r u^p r u^(N-p)), 0<=p<=N,
    T_p = t^(2p-N) T_(N-p),

where F=C_r with only r_1=r nonzero, w_1=t^(n-1)/sum_{j=0}^{n-1}t^j, and phi is the inner pinned Cuntz KMS state. The rotation equality follows from the grade of the first gap including F. Therefore at most ceil(n/2) two-defect scalars are required at the first second wrap, in addition to the one-defect K_n. This is an exact reduction, not an evaluation or positivity assertion for those scalars.

## 2. Even-n first wrap, actual exact mixed recursion

Let n=2k>=4, m=k+1. A single F at first wrap leaves exactly 2k ordinary factors, one more than the required n-1 lower steps. Thus every contributing path has exactly one stationary factor and all other factors are lower shifts. No upward block or nonterminal last-column block can contribute. In the sorted word F X^k D^k, a stationary X can occur only at the initial row n and is delta b_n. Its contribution vanishes since b_n u=0. The stationary D has diagonal v/delta. The lower D blocks are u/delta, and lower X blocks I. Therefore

    K_k = w_1 delta^(-k) sum_{p=0}^{k-1} phi(r u^p v u^(k-1-p)).

This is independent of the order of the balanced ordinary factors because exchanging DX creates shorter single-defect or two-defect traces, both zero at first wrap. It follows that the exact all-word first-wrap formulas and minimax estimates in the preceding odd note also hold with m=k+1 for even n. In particular the sorted H_m=(-1)^m m!/b^m - K_k sum_{i=0}^{m-1}t^(-i)/b.

For completeness the actual r=[v,b_1]+delta b_2+delta b_1[u,b_n], b_1=-c_1 x_2 u*, b_n=-a_n x_n v*, and b_2=-a_2 x_2 v*-c_2 x_3 u*. The p=0 term reduces exactly to

    phi(r v u^(k-1))=delta[-a_2 phi(x_2 u^(k-1))
                               +c_1 a_n phi(x_2 x_n u^(k-1))].

For p>=1 set W=u^(p-1) v u^(k-1-p). Then

    phi(r u W)=-t c_1 phi(x_2 W v)-delta c_2 phi(x_3 W).

Indeed b_1 v=0, b_n u=0 and v* u=0; the remaining v is rotated by the KMS rule. These are precisely the neutral mixed moments of the pinned recursion, so exact Q(sqrt(5)) closure applies for even n as well. Normalize each moment by delta to the power of the positive-letter count. In the p=0 formula both counts are k-1; for p>=1 they are k and k-1. Consequently delta^(-k) cancels identically, with no Taylor truncation or commutativity assumption.

Actual local exact results:
n=4: K_k=1.09581227005739508..., sorted trace root in (4.968,4.969).
n=6: K_k=2.37619028710366065..., sorted trace root in (5.717,5.718).
n=8: K_k=3.99330174530449015..., sorted trace root in (6.836,6.837).

All brackets are strictly verified over Q(sqrt(5)), not inferred from decimal rounding. In each case the preceding all-word real-K criterion holds, so the sorted trace maximizes the absolute first-wrap trace. Every balanced word lies in the neutral algebra; by the positive-similarity/tracial argument in the pinned note, its trace root is a lower bound on the norm product under every bounded invertible similarity of this C030 pair. These are finite construction-specific lower bounds, not universal inequalities or upper bounds on the norm product. Even first-wrap signs differ from the tested odd signs; no asymptotic sign or growth law follows.

## 3. Reproduction and limitations

Run python check.py (stdlib). It tests normal order from both sides, trace swap/rotation consistency for exact rational test t and K, triangular inversion and two-defect cutoff, and negative controls. These formal arbitrary-input identities are not bounded-operator existence tests. Run python even.py with SymPy and the exact pinned sibling kms-general-wrap/check.py (default relative path, or first argument pointing to that exact file); it verifies Git blob 40abd76f893b073551a5945c4ad2848ab74a7225, extracts the common unchanged recursion and removes only its odd-only entry guard. No third-party source redistributed. All even cases use the actual C030 recurrence, exact row-sum checks, elimination and rational bounds.

Local counts: 12,912 normal-order comparisons, 12,912 all-word comparisons, 12,912 cyclic checks, 40,382 adjacent-swap checks, 50 sorted recurrences and 50 triangular recoveries, 245 first two-defect path controls, 25 two-defect rotation identities, 15 deliberately rejected mutations. Even n=4,6,8: 19 systems, 202 exact rows, 202 nonzero elimination pivots, 202 row-sum bounds, three strict rational brackets and three extremum checks. No independent or native replay. The first-wrap minimax extends to even n, but does not by itself improve the stronger earlier simultaneous residual corner-tail lower coefficient. The new second-wrap scalar reduction does not evaluate T_p or prove a superlinear obstruction.

## 4. Assurance

C030's public exponent-two remains catalogue-listed (PR681 merged 11 Dec 2026); no new A-eligible universal exponent. Pinned analytical proof reaudited: weighted TL=I-E, 32n invariant ball, contraction 1040/4096 and arbitrary infinite-H norm transfer consistent. PR803 open on 20 Dec; its exponent-one result has an independent replay reported on the PR, and is not the exact O(log) endpoint. Targeted Feng query empty, nonexhaustive. Native S192 existing profile qualified, full C100/C039 five-target source-specific admission, measured 26-import full-project host and included allowance remain unconfirmed; C048 strict controls required. No claim of Governor release, new native certification, NSF record or additional expenditure.
