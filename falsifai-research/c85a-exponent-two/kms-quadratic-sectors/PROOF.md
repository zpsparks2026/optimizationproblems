# Signed quadratic-sector polynomials and a sector-resolved moment majorant for C030

Zach Sparks (falsIF.ai), 20 December 2026. Derivation and same-agent exact arithmetic: GPT-6.2. Amendment C scoped companion, not a new catalogue/NSF record, independent certification or native/Governor release. Inherits [Tao 2019](https://arxiv.org/abs/1805.11131), [C030](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), [general wrap](https://github.com/zpsparks2026/optimizationproblems/tree/429a6df8072c454daa8558299d556a68d8a77135/falsifai-research/c85a-exponent-two/kms-general-wrap/), [mixed adjoints](https://github.com/zpsparks2026/optimizationproblems/tree/81b02f2ce76f0a8e27ec62661b93e5de00c87338/falsifai-research/c85a-exponent-two/kms-mixed-adjoints/) and [quantitative envelope](https://github.com/zpsparks2026/optimizationproblems/tree/127436715c6118c390651a6273856d68f46578b0/falsifai-research/c85a-exponent-two/kms-quantitative-envelope/). The polynomial, finite-difference and generating-function techniques are classical; no novelty assertion.

## 1. Exact signed sector decomposition

Use the pinned C030 notation, n>=3, t=(sqrt(5)-1)/2, 0<delta<=1/(4096n^2). Introduce an independent scalar lambda with |lambda|<=1 into the nonlinear fixed-point map by replacing N_i(b) with -i b_(i+1)-lambda b_i[u,b_n]. The same 32n invariant ball and Lipschitz bound 1040/4096 prove existence and uniqueness throughout this disk; gauge equivariance still holds. This modified system need not be an approximate-identity commutator for lambda !=1: only lambda=1 represents the original construction. In the exact row rules only the term -delta c_i a_n x_(i+1)x_n in x_i v is multiplied by lambda. Terminal source and moments unchanged. Let z=-lambda, and treat the normalized moment as a polynomial in z.

For every neutral word W in x_i,u,v,u*,v* (excluding x_i*) with r coordinates, l positives, j adjoints and charge k=l-j>=0, there are exact coefficients p_q in Q(sqrt(5)), all nonnegative in the usual real embedding, such that
    delta^(-k) phi(W) = sum_(q=0)^k p_q z^q.
For k<0 the moment is zero. The coefficients count weighted quadratic-consumption sectors, not literal counts or a positivity assertion about the original operators. Proof: use the exact row rules and KMS rotation as in the pinned proofs. Every nonconsuming crossing, source term, linear consumption and surviving Cuntz cancellation has a nonnegative scalar coefficient. Quadratic consumption has a nonnegative coefficient times z. Every consumption removes one positive letter and carries one delta; exactly j positive letters cancel adjoints in a nonzero branch, hence exactly k consumptions occur before reaching the neutral terminal moment. Terminal moments are positive by the recurrence with positive denominator 1-g_r. In positive-only same-size blocks, the preserving coefficient matrix P is independent of z, nonnegative, and has infinity norm <=3/4. Its inverse (I-P)^(-1)=sum P^s is entrywise nonnegative and is exactly in Q(sqrt(5)) by finite matrix inversion. Induction in (l,r), then adjoint elimination in l, proves the stated polynomial degree, signs and delta normalization. No infinite sum over quadratic degree is involved; use the actual fixed point for complex lambda in the specified disk, not a fixed point at delta=1.

For odd n=2k+1, k>=1, the first-wrap coefficient in the original construction satisfies
    K(lambda)=-w1 [t c1 delta^(-k) phi(x2 u^(k-1)v)
                      +c2 delta^(-(k-1)) phi(x3 u^(k-1))].
At lambda=1 this is exactly the prior first-wrap K. Thus K(lambda)=-sum_(q=0)^k C_q (-lambda)^q with C_q>=0, C_q in Q(sqrt(5)). At lambda=-1 the unsigned mass is -K(-1)=sum C_q, whereas the physical coefficient at lambda=1 is an alternating sum. This is a precise cancellation mechanism, not a proof that cancellation is uniform asymptotically.

## 2. Sector-resolved upper envelope

Take A_i=8n/d_i, y_i=x_i/A_i, H=max(8n,128), f(r)=min(r,H). From the pinned envelope, nonconsuming normalized one-letter transfer including terminal source has Euclidean norm <=1-1/H; KMS rotation weight norm <=3/4. Split its consumption vector into two:
* linear: input-v bound 21n/16, input-u bound 3n/4, Euclidean norm <=sqrt(585)n/16 <25n/16;
* quadratic: input-v bound 3n, input-u zero.
The linear term preserves coordinate count; quadratic increases it by one. Summing crossing positions through r coordinates costs at most f(r) in either case. All normalization weights A_i are positive. Coefficientwise inequalities below are over the real numbers; Q(sqrt(5)) assertion refers to unnormalized moments.

Define alpha=25n/4, beta=12n and nonnegative polynomials B(r,0;z)=1,
    B(r,k;z)=f(r)[alpha B(r,k-1;z)+beta z B(r+1,k-1;z)].
For the normalized moment polynomial of an arbitrary neutral mixed word, its z^q coefficient is bounded by
    (prod coordinates A_i) (4/3)^j [z^q] B(r,k;z).
Indeed, use the prior U,V recurrences coefficientwise with at most r coordinates. With no adjoints, crossing the first positive left and rotating its surviving term costs <=3/4 of the maximum coefficient at the same (r,l). The two consumption vectors above contribute at most (alpha/4) f(r) times the coefficient at (r,l-1), or (beta/4) f(r) times the preceding coefficient at (r+1,l-1); this gives B by induction. Base case terminal moments normalized by A_n=8n are <=1. For j>0 use the prior adjacent adjoint/positive elimination, rotating only a nonnegative-degree prefix when needed, hence no increasing KMS penalty. Matching cancellation contributes at most V(r,l-1,j-1), consumption contributes the same two terms with coefficients alpha/4, beta/4. The cancellation fraction is 3/4 of the proposed (4/3)^j bound, consumption fraction at most 1/4, proving the induction including k=0 (consumption term zero). Words with k<0 have zero moment as proved above.

An exact formula for this scalar majorant is
    [z^q] B(r,k;z)=alpha^(k-q) beta^q
      (prod_(i=0)^(q-1) f(r+i)) h_(k-q)(f(r),...,f(r+q)),
where h_d is the complete homogeneous polynomial (sum of monomials with nonnegative exponent vector summing to d, each counted once). Proof: a path of k consumptions with q quadratic choices has q increments of coordinate count, at levels r,...,r+q-1. Distribute the remaining k-q linear steps into the q+1 intervals; this gives exactly the displayed h. Empty products and h_0 equal 1. For r=0 and k>0 the recurrence gives zero. Dropping the cap gives the upper bound
    [z^q] B(r,k;z) <= alpha^(k-q) beta^q binom(k,q)
       (r)(r+1)...(r+q-1) (r+q)^(k-q).
The uncapped majorant also has formal exponential generating function
    sum_(k>=0) B_uncapped(r,k;z) s^k/k!
      = [exp(alpha s)/(1-(beta z/alpha)(exp(alpha s)-1))]^r.
To verify, set F_r=g^r with g(0)=1 and g'=alpha g+beta z g^2; then F_r'=r(alpha F_r+beta z F_(r+1)), exactly the recurrence. This is a generating function for the majorant, NOT an equality for the actual moments.

## 3. Asymptotic implication for first-wrap sectors

For fixed r>=1 and Q<=k, sum of coefficient bounds for q<=Q is at most [24n(r+Q)]^k: each scalar factor is bounded by 12n(r+Q), and the sum of binomial counts is at most 2^k. Apply to both r=1 moment polynomials in K, with k and k-1 respectively; prefactors A_i<=8n, t,c_i,w1<=1. For Q>=0, the sum of the C_q through q<=min(Q,k) is at most 16n[24n(1+Q)]^k. Thus any fixed-Q sector truncation has (k+1)-th root O_Q(n), and Q=n^{o(1)} gives n^{1+o(1)}. More precisely, if along some sequence |K(1)|^(1/(k+1)) >= n^(1+eta) for eta>0, then for any fixed 0<theta<eta, the sectors q<=floor(n^theta) have total absolute mass o(|K(1)|) on that sequence. Superlinear polynomial-in-n first-wrap trace-root growth therefore requires contributions from genuinely growing quadratic sectors, not just any fixed-order nonlinear correction. This is a necessary mechanism for that growth, not evidence that it happens, and does not establish a lower bound on the norm product of general operators or resolve O(log).

## 4. Exact reproduction and negative controls

Run node check.js, no dependencies. It solves the pinned finite moment systems simultaneously for every polynomial coefficient by exact BigInt Q(sqrt(5)) arithmetic. All coefficients nonnegative, all row equations checked; the actual alternating value reconstructs the earlier n=3,5 exact values. Four negative controls replace the alternating sign by unsigned mass and are rejected. The result.json retains exact field triples (a,b,d) meaning (a+b sqrt(5))/d. Display only:
| n | actual K(1) | unsigned mass -K(-1) |
|---:|---:|---:|
|3|-0.3724575375|1.6428399530|
|5|-0.2971853632|7.0186630330|
|7|-0.3067586865|52.6454371538|
|9|-0.3665380649|605.0427742973|

For n=9 the unsigned mass is over 1600 times the actual magnitude (exact triples available; display ratio not a universal inequality). No extrapolation to arbitrary n. Exact checker counts: 20 systems, 212 rows and nonzero pivots, 671 nonnegative polynomial coefficient tests, 671 exact row residuals, 5320 independent scalar combinatorial recurrence comparisons including cap, and four rejected controls. These are same-agent supplemental computations, not native receipts or independent mathematical review.

## 5. Release and next obligation

C030 right-inverse, 32n ball, 1040/4096 contraction and arbitrary infinite-H transfer reaudited. PR681 merged Dec 11; catalogue 2* remains provisional, unstarred 4. PR803 open Dec 20, claims exponent 1 with fixed K, not exact O(log); targeted Feng commutator PR search empty, not exhaustive. No new same-scope competitive bound. Full C100/C039 five-target proof and C048 strict controls remain native priorities; S192 qualification 47455464991 both jobs success; current exact source-specific independent admission, measured 26-import host and included allowance unconfirmed, no new workflow dispatch. No Governor release or new expenditure. Next: exploit signed sector polynomials to obtain cancellation controls uniform in n (e.g. recurrence at z=-1 rather than absolute values), or change operator geometry; do not count unsigned mass as a lower bound or repeat finite enumeration as primary research.
