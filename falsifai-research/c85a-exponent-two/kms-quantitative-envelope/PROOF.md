# Quantitative all-degree KMS moment envelope for C030

Zach Sparks (falsIF.ai), 20 December 2026. Derivation and same-agent exact scalar checks: GPT-6.2. Scoped analytical research companion under amendment C, not a new catalogue bound, independent verification or native/Governor release. Inherits [Tao 2019](https://arxiv.org/abs/1805.11131), [C030](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), [general recursion](https://github.com/zpsparks2026/optimizationproblems/tree/429a6df8072c454daa8558299d556a68d8a77135/falsifai-research/c85a-exponent-two/kms-general-wrap/) and [mixed-adjoint closure](https://github.com/zpsparks2026/optimizationproblems/tree/81b02f2ce76f0a8e27ec62661b93e5de00c87338/falsifai-research/c85a-exponent-two/kms-mixed-adjoints/). No novelty claim for KMS or nonnegative transfer estimates.

## 1. Claim

Fix n>=3, the actual C030 fixed point with positive delta in its proved existence range, h=1/(4n), a_i=1/2+ih, c_i=1-a_(i+1) for i<n, c_n=0, weights d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i), and t=(sqrt(5)-1)/2. Put A_i=8n/d_i, H=max(8n,128), and
    B(r,k)=(18n)^k prod_(s=0)^(k-1) min(r+s,H), B(r,0)=1.
For an arbitrary neutral word W in x_i,u,v,u*,v* (not x_i*) containing r x coordinates i_1,...,i_r, l positive letters u,v and j adjoints, write k=l-j. Then phi(W)=0 if k<0. If k>=0,
    |delta^(-k) phi(W)| <= (prod_i A_(i_i)) (4/3)^j B(r,k).
No order restriction on the letters. For fixed r and k<=H-r the product is the rising factorial r(r+1)...(r+k-1); for all k it is capped by H^k. This gives quantitative control of arbitrary finite mixed moments, not merely a computability statement. It is not a bound on arbitrary words containing x_i*, on all operator norms, or on universal C85.

## 2. Normalized one-letter transfer

Set y_i=x_i/A_i. In the exact row rules of the pinned recursion, the coefficients for a positive letter crossing a y_i to its left, preserving that letter, are nonnegative. With rows indexed by output letter v,u and columns by input v,u, their summed two-by-two matrix is
    P_i=[[a_i,sqrt(a_i c_i)],[sqrt(a_(i-1)c_(i-1)),c_(i-1)]]
with absent boundary terms deleted. A source term at i=n removes y_n and preserves the letter, adding (1/8)I to this matrix. Each interior (and lower boundary) Frobenius norm squared is <=1-h by C030. At the terminal row the resulting matrix is [[7/8,0],[g,3/8]], g^2=a_(n-1)c_(n-1)<=3/16. Its squared Euclidean operator norm is <=63/64: subtract its Gram matrix from (63/64)I; the diagonal entries are at least 1/32 and 27/32 and the squared offdiagonal is at most 27/1024, so it is positive semidefinite. Since sqrt(63/64)<=127/128 and sqrt(1-h)<=1-1/(8n), all these matrices have norm <=q=1-1/H.

The delta terms consume the crossing positive letter. After removing the common factor delta, the sum of their absolute coefficients for input v is at most 21n/16+3n: the linear coefficient i a_(i+1) A_(i+1)/A_i <= (3/4)(7/4)n, and the quadratic coefficient c_i a_n A_(i+1) A_n/A_i <= (3/4)(1/2)(8n). For input u the coefficient i c_(i+1) A_(i+2)/A_i equals i sqrt(a_i a_(i+1)c_(i+1)/c_i)<=3n/4, using c_(i+1)<=c_i (missing terms zero). The consumption row vector thus has Euclidean norm <= sqrt(4905)n/16 < (9/2)n. It increases x-count by at most one. Summing every nonconsuming path, including sources, through s coordinates gives a nonnegative product of P matrices of norm <=q^s. A consumed letter after exactly s crossings has summed absolute coefficient <=(9/2)n q^s; sum over s<r is <=(9/2)n min(r,H).

## 3. Positive-only words, including arbitrary interleaving

Let U(r,l) be the maximum absolute normalized moment delta^(-l) phi(W) over neutral words in y_i,u,v with at most r coordinates and exactly l positive letters. For l=0 neutrality permits only y_n. The terminal scalar recurrence from the pinned general proof yields 0<=phi(x_n^a)<=(4n)^a: induct on a, use 1-g_a>0 and n+(3/4)4n=4n to bound the binomial numerator by (1-g_a)(4n)^a. This is a trace-moment assertion, not an assertion of selfadjointness or a norm bound for x_n. Hence U(r,0)<=1.

For l>0 take the first positive letter, and cross it left through the initial tuple (length at most r). If it survives, rotate that letter to the end using KMS. The sum of absolute coefficients after rotation is <=||(t,t^2)||_2 q^s <=3/4, since t^2+t^4=3-4t<9/16 (t>39/64). The resulting words still belong to U(r,l). A consumed letter contributes delta and at most one additional coordinate, so after normalization the total contribution is at most (9/2)n min(r,H) U(r+1,l-1). The finite maximum therefore satisfies
    U(r,l) <= (3/4)U(r,l)+(9/2)n min(r,H) U(r+1,l-1).
Induction gives U(r,l)<=B(r,l). This avoids any costly global normal ordering or assumption of commutativity. Empty classes have maximum zero.

## 4. Adjoint elimination with no exponentially growing KMS rotation penalty

Let V(r,l,j) be the analogous maximum over arbitrary neutral interleavings with at most r y coordinates, l positive letters and j adjoints, normalized by delta^(-(l-j)). If j>0 and l>0, first seek a noncyclic consecutive adjoint/positive pair in the sequence with y coordinates deleted. If one exists, cross that positive left through the intervening coordinate tuple, without rotating the word. If none exists, all positives precede all adjoints. Rotate the prefix before the first adjoint to the end. Its degree is nonnegative: the complementary suffix has only adjoints and nonpositive-degree y coordinates, and the word is neutral. The KMS multiplier t^degree is <=1 in absolute value. This produces a noncyclic pair, without any growing rotation penalty. If l=0 and j>0, neutrality is impossible. Every branch decreases l and cancels at most one adjoint, so l<j implies zero (induct).

A surviving crossing letter meets the adjoint, reducing the pair by Cuntz cancellation or giving zero; the total surviving matching coefficient is <=1 by the matrix-product bound. A consumed letter reduces l only, carries delta, and increases r by at most one. Thus, for l>=j>0,
    V(r,l,j) <= V(r,l-1,j-1)+(9/2)n min(r,H) V(r+1,l-1,j),
with the second term zero for l=j. The case j=0 is Section 3. Induct on l using k=l-j and B(r,k)=18n min(r,H) B(r+1,k-1) for k>0. The first term is bounded by (4/3)^(j-1)B(r,k); the second by (1/4)(4/3)^j B(r,k). Their sum is (4/3)^j B(r,k). This proves Section 1 for every finite word, including interleavings, with no independence or traciality assumption beyond the given homogeneous KMS identity. All estimates are valid even at r=0 (B(0,k)=0 for k>0).

## 5. Consequences for defect hierarchy

For odd n=2m+1, the pinned first-wrap coefficient satisfies
    |K| <= w1 [t c_1 A_2 B(1,m)+c_2 A_3 B(1,m-1)]
where w1=t^(n-1)/sum_(i=0)^(n-1)t^i. In particular the first two B factors are (18n)^m m! and (18n)^(m-1)(m-1)!. This does not exclude superfactorial relative growth as n varies; the factor n^m matters.

More generally write the actual residual as the four terms
    r = -c_1 v x_2 u* - delta c_2 x_3 u*
        - delta a_2 x_2 v* + delta c_1 a_n x_2 x_n v*.
Index these by e=1,2,3,4; let beta_e be the absolute scalar coefficient excluding delta, let a_e=1 for e=1 and 0 otherwise, let I_e=(2),(3),(2),(2,n), respectively, and define r_e=|I_e|. For any q0>=1 and nonnegative p_1,...,p_q0 with sum s, the normalized anchored scalar
    Z = w1 delta^(-s) phi(r u^p_1 r u^p_2 ... r u^p_q0)
obeys
    |Z| <= w1 (4/3)^q0 sum_(e_1,...,e_q0) [ prod_h(beta_eh prod_(i in I_eh) A_i) ] B(R,k),
where R=sum_h r_eh, k=s+sum_h a_eh-q0, and summands with k<0 are zero. Indeed each residual term contains one adjoint, its first type contributes one positive, and every other type contributes exactly one external delta. The scaling cancels, and Section 1 bounds each term. This is explicit for every q0, including all first two-defect T_p (q0=2,s=n-1), independent of gap ordering, not an asymptotic sign or a lower bound on spectral radius.

For comparison the existing actual fixed-point ball gives the crude coefficient envelope prod_i(32n/d_i)(4096n^2)^k by evaluating at delta=(4096n^2)^(-1) and using the previously proved homogeneous scaling. The new bound has A_i fourfold smaller, and its per-charge cap 18nH is 144n^2 for n>=16, versus 4096n^2; the adjoint factor (4/3)^j must be retained (take the minimum with the old envelope). For small coordinate counts it also retains the rising factorial rather than imposing the n^2 scale at each step. This is an improvement of a trace upper envelope, not a new exponent. It does not by itself bound the mixed outer spectral radius or decide the exact logarithmic endpoint.

## 6. Reproduction and release boundaries

Run node check.js (no dependencies). It checks rational squared transfer inequalities, terminal PSD, consumption bounds, cap comparisons, and exact mixed-recursion identities using BigInt, with three deliberately weaker controls (A_n=7n, v linear n, KMS norm 2/3) rejected. These are finite supplemental scalar checks, not evidence of arbitrary-operator proof by enumeration. Universal inequalities are proved above. Local exact checks are same-agent; native full theorem and independent review not obtained.

A-route audit: C030 weighted TL=I-E, 32n invariant ball, 1040/4096 contraction and infinite-H norm transfer consistent. PR681 merged 2026-12-11; catalogue 2* remains, unstarred upper 4. PR803 (Röhrig, Dec14) open, exponent 1 via fixed K not O(log), independent replay reported; targeted Feng query returned zero (not exhaustive). No new same-scope universal exponent or NSF record. Current full native priority C100/C039 five targets and C048 strict controls; measured source-specific 26-import host, independent admission and included allowance remain unconfirmed; no dispatch, spend or Governor release. Next use quantitative recurrence to seek better n-dependent charge growth (not just constant tightening), or change operator geometry; do not interpret the upper envelope as lower obstruction.
