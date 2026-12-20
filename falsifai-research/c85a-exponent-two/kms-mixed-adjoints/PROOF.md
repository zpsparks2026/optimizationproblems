# All-degree mixed-adjoint moment closure and exact two-defect returns in C030

Zach Sparks (falsIF.ai), 20 December 2026. Mathematical derivation and exact same-agent arithmetic: GPT-6.2. Scoped amendment-C companion, not a new catalogue exponent or record. No independent replay, full native validation, or Governor release. Inherits [Tao 2019](https://arxiv.org/abs/1805.11131), [C030](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), [general mixed recursion](https://github.com/zpsparks2026/optimizationproblems/tree/429a6df8072c454daa8558299d556a68d8a77135/falsifai-research/c85a-exponent-two/kms-general-wrap/) and [defect window](https://github.com/zpsparks2026/optimizationproblems/tree/77be208b7af57bde78eefbd594257e284c901344/falsifai-research/c85a-exponent-two/kms-defect-window/). No novelty assertion for the general KMS/normal ordering technique.

## 1. Actual mixed-adjoint elimination

Use the pinned fixed point x, a_i,c_i, Cuntz u,v, t=(sqrt(5)-1)/2, positive delta in the proved contraction range, and inner KMS state phi. The earlier finite closure proof evaluates any neutral word x_(i1)...x_(ir) w with a positive u/v word w, by exact finite blocks with row norm <=3/4. Degrees: v=1,u=2, adjoints opposite, x_i=i-n. KMS rotation of a homogeneous prefix P multiplies the trace by t^deg(P). Let l and j be the number of positive letters and adjoint letters in any finite word in the alphabet x_i,u,v,u*,v* (not x_i*). Define charge l-j, distinct from gauge degree.

Claim: every neutral such word has phi equal to delta^(l-j) times an explicitly computable element of Q(sqrt(5)), independent of delta throughout the fixed-point existence range. If l<j the value is zero.

Proof: use the actual two row rules from the pinned general recursion,
    x_i v = v a_i x_i + u a_(i-1)x_(i-1) + s_i v
        + delta[i a_(i+1)x_(i+1) - c_i a_n x_(i+1)x_n],
    x_i u = v c_i x_(i+1) + u c_(i-1)x_i + s_i u
        + delta i c_(i+1)x_(i+2).
Missing terms vanish, s_n=n and other sources zero. Every surviving linear crossing preserves l,j, and x-count or removes one x in the source term. Every nonlinear/delta term consumes precisely one positive letter and carries one delta, with at most one extra x. It follows that total token count never increases.

If an adjoint is present, neutrality implies at least one positive letter is present, since all x_i have nonpositive degree. In the cyclic sequence after deleting x letters there must be an adjoint followed by a positive letter. Rotate the prefix before this adjoint using KMS. Cross the selected positive letter left through the intervening x tuple by the exact row rules. The surviving letter either meets the adjoint, giving 0 or I by the Cuntz identities, or is consumed by a delta term. In the latter case the resulting word has one fewer positive letter; in the former case both a positive and an adjoint are removed. This is a finite expansion, with each recursive word strictly decreasing l (if a positive letter is consumed during crossing) and never increasing j. Any remaining adjoint-only neutral word would have negative degree, so its trace is zero. Thus after finitely many steps every nonzero branch has no adjoints.

With no adjoints, move the positive letters to the front by adjacent x/positive crossings, then rotate the positive prefix to the end with KMS. This terminates: if a letter is consumed l decreases; otherwise the number of x's decreases or the number of x-before-positive inversions decreases. Equivalently, first-positive crossing followed by KMS rotation decreases the count of positive-before-x inversions when neither x nor positive count decreases. Use the proved finite blocks on the resulting contiguous x tuple and positive word. The terminal moments and all linear solve coefficients are in Q(sqrt(5)). For an individual nonzero branch, exactly j positive letters cancel adjoints, and some h are consumed by delta terms; the remaining normalized moment scales as delta^(l-j-h). Multiplying the h delta factors gives the asserted scale. In particular l<j forces zero. This is a finite exact procedure for all words in the specified alphabet, not a Taylor approximation or a proof of closure for words containing x_i*.

## 2. All balanced outer moments are delta-independent

Every block of the actual unscaled D0,X0,F=[D0,X0]-I is a finite sum of words of the preceding type. Expand each b_i=-a_i x_i v* - c_i x_(i+1)u* and b_i u=-c_i x_(i+1). For D0, J_u and V each carry delta^(-1) with one positive letter, U has neither, and C_(bu) has neither. For X0, J has neither and delta C_b carries delta with one adjoint. The single defect is F=C_r,
    r= -c_1 v x_2 u* - delta c_2 x_3 u*
       - delta a_2 x_2 v* + delta c_1 a_n x_2 x_n v*.
This follows directly from r=[v,b_1]+delta b_2+delta b_1[u,b_n], u*v=0, b_n u=0. Each monomial including its prefactor has delta exponent equal to minus its charge. Expand any balanced word in D0,X0,F into diagonal block paths, which are neutral in the inner grading; nonneutral terms vanish by KMS. Every nonzero term therefore has its external delta factor exactly canceled by the preceding inner scaling. The outer weighted state uses weights w_i=t^(n-i)/sum_j t^j, also independent of delta. Hence every balanced trace moment in D0,X0,F is computable over Q(sqrt(5)) and independent of delta for each fixed n across the proved fixed-point range. This is stronger than first-wrap closure, but is not equality of spectra or a superlinear lower bound, and does not cover moments involving adjoints of D0 or X0 (which could introduce x_i*).

## 3. Actual first two-defect scalars

Let N=n-1 and w1=t^N/sum_(j=0)^N t^j. The first two-defect scalar family from the pinned defect-window proof is
    T_p = w1 delta^(-N) phi(r u^p r u^(N-p)), 0<=p<=N.
The r formula and Section 1 eliminate every adjoint, including p=0,N where direct cancellation of both r's is unavailable. All delta factors cancel exactly, so the checker uses the normalized row rules with delta formally set to 1; it does NOT assert a fixed point exists at delta=1. KMS gives T_p=t^(2p-N) T_(N-p). For n=3 the exact values are positive; n=4 they are negative, as certified by exact field sign inequalities. Display approximations:
    n=3: 0.6203925397, 0.9934156070, 0.2369688638.
    n=4: -1.5462691635, -1.0349596934, -0.6396402675, -0.3650246341.
All exact values are triples (a,b,d) representing (a+b sqrt(5))/d in result.json. This also independently reconstructs the old n=3 first-wrap K exactly. Neither signs nor size imply an asymptotic law. The later one-defect K_n and higher balanced trace extrema are computable in principle by Section 2 but not evaluated in this note; the complete numerical second-wrap trace bound is not claimed.

## 4. Reproduction and limitations

Run node check.js (BigInt exact Q(sqrt(5)), no dependencies). The implementation is a new direct translation of the pinned row rules and mixed-block inverse. It performs 12 systems, 81 exact row equalities, 81 nonzero pivots, 81 row-sum checks, 172 adjoint reductions, 177 KMS rotations, 21 interleaving reductions, 7 two-defect cyclic identities, 7 strict sign checks and 4 negative controls (reverse KMS factor and reverse noncentral T_p rotation), plus Cuntz and prior K checks. The degree and recursion invariants are checked in code. Local execution is same-agent arithmetic, not independent or native validation; approximate output is display only.

C030 A-route reaudited: weighted TL=I-E, 32n invariant ball, 1040/4096 Lipschitz, arbitrary-H norm/error transfer consistent. Existing PR681 merged 11 Dec 2026, 2* still catalogue-listed; established unstarred upper 4. PR803 open 20 Dec (exponent 1, not exact O(log)); targeted Feng query empty, not exhaustive. No additional same-scope competitive universal improvement. Native request/assurance remains subject to independently admitted C100/C039 five targets, C048 strict controls, measured authorized 26-import full-project host and included allowance. No new spend, native receipt, independent certification, or Governor release. Next: derive quantitative upper/lower growth for all-degree normalized trace hierarchy or genuinely new inner geometry; do not extrapolate n=3,4 signs or equate computability with growth.
