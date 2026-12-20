# All balanced first-wrap words and sharp cancellation screening

Zach Sparks (falsIF.ai), 20 December 2026. Mathematical derivation and exact local arithmetic: GPT-6.2. Scoped amendment-C analytical companion, not a new catalogue exponent or universal record. Full claim-specific native validation, independent external review and Governor release not obtained. No novelty claimed for normal ordering, the harmonic oscillator, or thermal trace methods. Inherits Tao (2019), the [C030 construction](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), and the [general nonlinear first-wrap recursion](https://github.com/zpsparks2026/optimizationproblems/tree/429a6df8072c454daa8558299d556a68d8a77135/falsifai-research/c85a-exponent-two/kms-general-wrap/). This is a further derivation for the actual C030 nonlinear solution, not a finite matrix surrogate.

## 1. Exact all-word formula
Let n=2m-1, m>=2, t=(sqrt(5)-1)/2, b=1-t=t^2. Use D=D0, X=X0, F=[D,X]-I and the weighted outer KMS state tau of the pinned first-wrap proof. Degrees of D,X,F are 1,-1,0. The residual F is supported in (1,n). Every trace word containing a defect needs at least n-1 ordinary factors per defect, because each ordinary factor advances its row index by at most one. At first-wrap length 2m an insertion replacing DX by F leaves exactly n-1 ordinary factors; these must all be lower shifts. The trace with F first is the scalar K of the pinned recursion, independent of the order of the remaining m-1 D and m-1 X factors (the lower blocks are delta^-1 u and I). Rotation of a homogeneous prefix of degree g multiplies its trace by t^g. Any identity contraction in an already defect-containing first-wrap term or a second defect makes the trace zero.

For a balanced word w with m D and m X, write d_j for the number of D letters before its j-th X (j=1,...,m). Define S(w)=sum_j t^(d_j+1-j), C(w)=-S(w)/b. Let B(w) be the positive defect-free signed thermal oscillator moment defined below. Then

    tau(w)=(-1)^m B(w)+C(w) K.                         (1)

Proof: for w0=X^m D^m, the pinned KMS recurrence gives (t-1)tau(w0)=m tau(X^(m-1)D^(m-1))+K sum_(j=0)^(m-1)t^-j. Lower moments are defect-free. Thus the coefficient at w0 is C(w0), and its baseline is (-1)^m H_m, H_j=j!/b^j. If w=P DX Q and v=P XD Q, the exact commutator and row cutoff give tau(w)-tau(v)=tau(PQ)+t^g K, g=deg P, with the shorter word defect-free. Direct substitution shows C(w)-C(v)=t^g (only the exponent for the exchanged X changes from g+1 to g). Adjacent swaps sort every word, establishing (1). In particular C((XD)^m)=-m/b, reproducing the pinned identity; all C(w) are negative.

For the baseline take the formal oscillator on basis e_j, j>=0, with X e_j=sqrt(j)e_(j-1), D e_j=-sqrt(j+1)e_(j+1), and Gibbs weights b t^j. These are unbounded operators used only to evaluate finite polynomials on the basis; no bounded commutator witness is inferred. All finite-word weighted diagonal sums converge absolutely, and KMS rotation follows by shifting the summation index (or comparing each ladder transition). The signed balanced value B(w) is the expectation of the product of down-edge factors j+h, with the path traversed from right to left and h the height before each X, starting at height zero. If the path attempts a negative index a zero factor occurs. Balanced paths have matched up/down edge multiplicities, so this polynomial expression exactly equals the signed diagonal value. Normal ordering uses DX-XD=I on the finite basis domain, the same KMS recurrence for lower degrees, and agrees with the defect-free baseline. For w=P DX Q, v=P XD Q, B(v)-B(w)=B(PQ)>=0. Thus

    t^m H_m=B(D^m X^m) <= B(w) <= B(X^m D^m)=H_m.

The endpoints follow either by KMS or geometric factorial moments (E[(J+1)...(J+m)]=m!/b^m).

## 2. Exact extremal-word criterion
For real K, the signed moment (-1)^m tau(w) increases under *every* adjacent exchange DX -> XD if and only if

    (-1)^m K <= t^(m-1) H_(m-1) = (m-1)!/t^(m-1).     (2)

Indeed its increment at prefix P is B(PQ)-(-1)^m t^g K = t^g[B(QP)-(-1)^m K]. The minimum possible shorter signed baseline B(QP) is exactly t^(m-1)H_(m-1); it is attained with P empty and Q=D^(m-1)X^(m-1). This also provides a negative control immediately above the threshold. Under (2), signed values lie between the two sorted endpoints, which differ by the positive factor t^m by KMS. Therefore the larger endpoint must be nonnegative and all signed values are nonnegative. In particular the largest absolute moment among all balanced words at first-wrap length is exactly |tau(X^m D^m)|. This is an extremum of the trace certificates, not a spectral-radius equality.

## 3. Uniform asymptotic cancellation theorem
No assumption on the sign, reality or magnitude of K is needed here. Put A_m(K)=max over balanced words w of |(-1)^m B(w)+C(w)K|. For 1<=r<m, use w_r=X^(m-r)(DX)^r D^(m-r). Its number of inversions is r(r+1)/2. Each adjacent exchange changes B by at most H_(m-1), hence

    B(w_r) >= H_m - r(r+1)H_(m-1)/2.
    theta=C(w_r)/C(w0)=t^r(1-t^(m-r)+r b)/(1-t^m).

Subtract theta times the w0 trace from the w_r trace. The K term cancels identically, even for complex K. The triangle inequality yields

    A_m(K)/H_m >= [1-b r(r+1)/(2m)-theta]/(1+theta).   (3)

(The bound is vacuous if the numerator is negative.) For example r=ceil(2 log(m)/log(1/t)) is admissible for all sufficiently large m; theta=O(log(m)/m^2). Consequently uniformly over K in C,

    inf_K A_m(K)/H_m = 1 - O(log(m)^2/m),

where the upper bound 1 follows by K=0. More precisely the ratio is between 1-O(log(m)^2/m) and 1. This closes the asymptotic minimax first-wrap problem: a single unknown nonlinear return cannot cancel an asymptotically nonzero fraction of the optimal factorial trace certificate.

Let C_m=|C(w0)|=(sum_(j=0)^(m-1)t^-j)/b. Then A_m(K)<=H_m+C_m|K|, while A_m(K)>=C_m|K|-H_m (w0 alone). For sufficiently large m, (3) gives A_m(K)>=H_m/2, so H_m+C_m|K|<=5 A_m(K). Thus, uniformly even for complex K_m, A_m(K_m)^(1/m) is comparable to max(m,|K_m|^(1/m)) with absolute constants; use Stirling and C_m^(1/m)->1/t. An unbounded superlinear ratio from *these first-wrap single-word trace certificates alone* requires |K_m|^(1/m)/m unbounded, and conversely such unboundedness yields an unbounded trace-root ratio. No assertion about actual K_m growth follows. This delineates the remaining question instead of extrapolating finite signs.

For any bounded invertible similarity of the actual D,X, every balanced word is similar to the corresponding product and its spectral radius is unchanged. It is neutral, so tau restricts to a tracial state on the fixed C*-algebra. The norm-convergent positive similarity from the pinned proof gives |tau(w)|<=rho(w)<=||D'||^m ||X'||^m; this step is not a norm bound on an arbitrary non-neutral state. Formula (3) therefore gives a uniform linear lower coefficient liminf ||D'||||X'||/n >=1/(2 e b) for the C030 odd family without evaluating K. The earlier corner-weighted factorial-tail constraint is stronger when imposing its simultaneous exponential residual hypothesis; this note does not supersede it. No superlinear lower bound, universal exponent change, or exact O(log) construction is established.

## 4. Reproduction
Run python check.py in this directory with SymPy. It imports only the hash-pinned original sibling kms-general-wrap/check.py (Git blob 40abd76f893b073551a5945c4ad2848ab74a7225). The actual nonlinear K values for n=3,5,7,9 are recalculated exactly, not taken from rounded decimals. Local run: 1272 balanced words, 1272 cyclic comparisons, 3578 adjacent swap comparisons, 5 sharp boundary equalities and 5 deliberately violated threshold controls, 348 actual extremum comparisons, 15 robust cancellation cases. The inherited exact elimination replays 212 rows, 212 pivots and 212 row-sum bounds. For n=3,5,7,9 respectively, strict rational brackets on |tau(X^m D^m)|^(1/m) are (4.032,4.033), (4.696,4.697), (5.804,5.805), (6.818,6.819), improving the prior alternating-word certificates. No upper bound on actual operator norm product follows from the upper endpoint of a trace-root bracket. The local checker SHA256 is 128e7046e374097c58de47f181d00bc178e2d6eaf78dd1e75783b0a76896e9dd. These are same-agent exact arithmetic controls, not external or native validation.

## 5. Assurance and publication
Existing C030 exponent two remains a provisional catalogue entry (PR681 merged 11 Dec 2026, 2* listed 20 Dec; established unstarred upper 4). The actual C030 weighted inverse, 32n invariant ball, Lipschitz 1040/4096 and arbitrary infinite-H norm/error transfer are consistent. The open competing PR803 (14 Dec) claims exponent one with fixed K, not exact O(log). No new A-eligible universal improvement. C100/C039 five-target full-project native replay and C048 controls remain primary: independent admission, measured 26-import host and included allowance unconfirmed. No new native receipt, Governor release, or NSF record. Next use the exact all-word coefficient to examine later wraps/multiple defect returns or genuinely new geometry; do not infer K growth from finite values.
