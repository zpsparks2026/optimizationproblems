# Exponential prefix depletion and the highest-grade defect-return obstruction

Zach Sparks (falsIF.ai), GPT-6.2 derivation and same-agent exact controls, 20 December 2026 UTC. Amendment C scoped analytical note. No new catalogue bound, novelty claim, independent verification, native receipt, kernel certification or Governor release. The underlying Cuntz word calculus is classical. This applies the exact concrete C030 lift and preceding defect-return analysis, not a new commutator witness.

## 1. Uniform joint quasinilpotence from prefix depletion

Let u,v be the prefix isometries on the Hilbert space with orthonormal basis of eventually constant infinite binary strings (with an extra integer grade if needed to implement the circle gauge). Denote by W_a the isometry for a finite binary word a, zero meaning u, one meaning v. Write Z(a) for its number of zeros. Let G be a family of operators A with norm-convergent decompositions A=sum_(l>=0) A_l, where A_l is a finite linear combination of monomials W_a W_b* satisfying

    |b|=l, |a|>=l, Z(b)-Z(a)>=d,

for a fixed integer d>=1. The lengths |a| need not be equal for different terms. Suppose for some t>1

    sup_(A in G) sum_l t^l ||A_l|| <= B < infinity.

Then for m=2^p, any ordered product of m family members has norm <= B^m t^(-d m(1+p/2)). In particular the joint spectral radius (in operator norm, even for an infinite alphabet with this uniform bound) is zero.

Proof: for a basis vector, a nonzero prefix monomial replaces the first l bits b by a, leaving the infinite tail unchanged. For any M>=l, the first M+|a|-l bits after replacement have exactly the previous number of zeros in the first M minus at least d. Because the output length is nondecreasing, truncating to M cannot add zeros. Hence every monomial maps the subspace with at most s zeros in its first M bits into the subspace with at most s-d; negative s means the zero subspace. The optional integer grade changes but does not affect this argument. Linear combinations obey the same subspace inclusion. A product of k layers of input depths <=M vanishes if M<dk, since it starts with at most M zeros.

In the absolutely convergent expansion of a product of m=2^p operators, a nonzero layer product must therefore have at least one depth >=d 2^s in each aligned dyadic block of length 2^s, for s=0,...,p. Thus at least m/2^s depths are >=d 2^s. Counting the disjoint depth intervals [1,d], [d+1,2d], ... gives

    sum_i l_i >= dm + sum_(s=1)^p (d 2^(s-1))(m/2^s)
              = dm(1+p/2).

For each surviving product factor out t^(-sum l_i), then sum the products of t^l ||A_l||; the uniform weighted sum gives the stated bound. Submultiplicativity of maximal word norms implies their root limit equals their infimum; the dyadic subsequence tends to zero. This is an operator-norm proof, not finite matrix spectral extrapolation. The dyadic depth bound is exact for the aligned-block constraints alone, using depths d*2^v2(i), i=1,...,2^p, where v2 is the exponent of 2 dividing i. Both sign conditions matter: u* decreases zeros but decreases length and has radius one; v increases length but has zero deficit and radius one.

## 2. Application to C030's actual highest-grade residual

Use the exact public C030 construction (https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md, blob a519ff3530de769d84485ccd122347beb81db779) and the concrete gauge representation in the defect-joint-radius note (https://github.com/zpsparks2026/optimizationproblems/tree/dea35b871b01f083c49e43a12048d6ac9db4497d/falsifai-research/c85a-exponent-two/defect-joint-radius/). Let n>=3, h=1/(4n), a_i=1/2+ih, c_i=1-a_(i+1), c_n=0, and script E=I-TL. For s_n=nI, s_i=0 otherwise, put y=sum_(k>=0) script E^k s. The row lift consists of two diagonal terms a_i v y_i v* and c_(i-1) u y_i u*, and two adjacent terms c_i v y_(i+1) u* and a_(i-1) u y_(i-1) v*. Starting at row n, every monomial in (script E^k s)_i has input and output length k and exactly n-i fewer zero bits on output: each step down one row removes one zero and adds one one, each step up reverses this, and staying preserves counts.

As established in the preceding gauge audit, the highest ordinary circle-gauge component of the residual r is r_0=-c_1 v y_2 u*. For clarity, Picard b has only grades <=-1 since R lowers grade one and N maps that class into itself; the grade -1 part is exactly Rs=Ly. The row-one grade-zero residual is [v,-c_1 y_2 u*]=-c_1 v y_2 u*. All delta terms are strictly negative grade. Norm convergence preserves Fourier support, and contractive Fourier projections identify these components. Expand

    r_0=sum_(k>=n-2) R_k,
    R_k=-c_1 v (script E^k s)_2 u*.

Each R_k is a finite linear combination of monomials of equal input/output depth k+1 and deficit n-1, and ||R_k||<=c_1 n q^k with q=sqrt(1-h)<1 by the exact weighted contraction, since d_2>=1. For any positive word w in u,v with fewer than n-1 occurrences of u, R_k W_w either vanishes or has prefix monomials with input depth k+1-|w|>=0, output depth k+1 and deficit n-1-Z(w)>=1. Indeed, if w is longer than the original input prefix and matches it, then w would contain at least n-1 zeros, impossible. Otherwise cancellation requires that w be a prefix of the input word; the remaining input prefix has precisely the stated reduced depth and deficit. For each fixed w the layer norm is bounded by c_1 n q^k because W_w is isometric. For any 1<t<1/q, their weighted sum is uniformly <= c_1 n t/(1-qt), even as the number of v letters in w varies. Apply section 1 with d=1 to obtain

    joint spectral radius {r_0 W_w : Z(w)<n-1} = 0.

In particular spr(r_0 u^j)=0 for 0<=j<n-1. This threshold is sharp along pure u powers: for j>=n-1 the direct descending row path gives -r_0 u^j entrywise >= n (prod_(i=1)^(n-1)c_i) v^(n-1) u^(j-n+1), an isometry multiplied by a positive scalar. Entrywise nonnegativity of -r_0 u^j and this comparison imply spr(r_0 u^j)>=n prod c_i by iteration on basis vectors. This is the same positive-entry mechanism as the earlier pure-D gate. These are fixed-n statements; B and t need not be uniform in n.

## 3. Consequence for mixed defect-return spectral tests

The top-grade D_0 part is delta^(-1)(J_u+V), and top-grade X_0 is J. In any base word containing at least one X, the coefficient at the maximum possible ordinary gauge degree of its (n,1) block uses only these top parts. Their paths move either down one outer row or stay; each X forces a down step, and each u letter also forces one down step. Any path reaching row n has exactly n-1 down steps. Thus its u-count is at most n-2. The top component of the corresponding residual return (r times that block) is a finite linear combination of r_0 W_w with Z(w)<=n-2, including the case where the designated maximum component vanishes. Any finite family of such combinations has the same type of uniform exponentially summable depth expansion (the finite scalar coefficient sums only enlarge B), so it too has joint spectral radius zero. Consequently no mixed return containing X gives a nonzero spectral lower bound by taking powers of its maximum-gauge component alone. This closes the complementary highest-grade route; it does NOT bound the spectral radius of the actual full returns, which contain lower-grade nonlinear and upper-shift contributions. In particular no lower bound on ||X'||, no universal norm-product lower, no exact logarithmic endpoint, and no additional catalogue or NSF record are inferred. The next useful target is genuinely lower-grade return dynamics or a different inner geometry, not more highest-grade coefficient isolation.

## 4. Assurance and reproduction

C030's row-dependent right inverse, 16n point-source invariant ball, 32n nonlinear ball and Lipschitz 1040/4096<1 were checked against the pinned proof. The all-column norm and residual scaling, nonseparable H transfer and epsilon choice are consistent. C030 2* was already publicly submitted and merged (PR681, 2026-12-11 08:57:06Z); current catalogue still lists it, with unstarred upper 4. PR803 remains open (Röhrig's December 14 preprint claims exponent 1 via fixed-K exponents 1+2/K, not the exact O(log) endpoint). Existing conditional near-log construction and quantitative exponent-two companions do not supply a new competitive catalogue exponent. No new A-eligible result in this sprint. The C100 source report is local compilation of three targets, not independently replayed complete native certification, nor the exact C039 five-target public quantitative statement. Source-specific admission, measured host and included allowance remain unconfirmed. Do not claim native execution from this note.

Run node check.js for exact finite prefix composition, depletion, dyadic counting, row-charge and negative controls. These are same-agent arithmetic/combinatorial controls; the universal conclusion rests on the proof. No third-party source code redistributed.
