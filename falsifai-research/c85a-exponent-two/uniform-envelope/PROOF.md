# An explicit uniform coefficient 965 for the exponent-two commutator bound

Zach Sparks (falsIF.ai), December 13, 2026 (Central time). Derivation and exact rational computation with GPT-6.2. Provisional analytical companion to catalogue 85a (PR #681, merged December 11); not an additional catalogue exponent, external independent verification, full native falsIF.ai validation, Lean certification or Governor release.

## Theorem
For every infinite-dimensional complex Hilbert space H, and every 0 < epsilon <= 1/2,

    m_H(epsilon) <= 965 ln^2(1/epsilon).

Here m_H is the infimum of the operator-norm product for commutators within epsilon of the identity, exactly as in https://teorth.github.io/optimizationproblems/constants/85a.html. This improves the prior uniform coefficient 23122 in [JOINT_ROW_BALL.md](https://github.com/zpsparks2026/optimizationproblems/blob/7ab6c6a3f28c40e4df4cb3155b0a9382ef0955b1/falsifai-research/c85a-exponent-two/JOINT_ROW_BALL.md). The sharper *asymptotic* coefficient below 110 from the [cubic note](https://github.com/zpsparks2026/optimizationproblems/blob/7672427f5efc2b0ab7f9063faf11e5415c5137cb/falsifai-research/c85a-exponent-two/VARIABLE_SLOPE.md) is unchanged. The exponent remains 2. This result also holds in any nonzero unital complex C*-algebra admitting a complete Cuntz pair; we do not assert the improved uniform coefficient 965 for all properly infinite unital C*-algebras without that extra hypothesis.

## 1. Explicit two-block witness for moderate error

Choose orthogonal isometries u,v with u*u=v*v=1, u*v=v*u=0, uu*+vv*=1. Such isometries exist on every infinite-dimensional complex Hilbert space, by partition of an orthonormal basis, including nonseparable H. For real q>1 put

    D = [[q v, -1], [q^2 u, q v]],
    X = [[0, -2 u*/q^2], [1, -2 v*/q]].

Direct multiplication gives DX_11=-1, XD_11=-2, DX_21=XD_21=qv, DX_22=-2(uu*+vv*)=-2, XD_22=-3; DX_12=(2/q)(v*-vu*) and XD_12=0. Thus

    [D,X]-I = [[0,(2/q)(v*-vu*)],[0,0]],
    ||[D,X]-I|| <= 2 sqrt(2)/q.

In fact (v*-vu*)(v-uv*)=1+vv* by the orthogonality relations. For D, the diagonal v and lower u shift have orthogonal output ranges, giving

    ||D|| <= q sqrt(q^2+1)+1 <= q^2+3/2.

For X, write input (x,y) with y=u y_u+v y_v. Its two components are -2y_u/q^2 and x-2y_v/q. Orthogonality of the input decomposition gives
    ||X|| <= max(2/q^2, sqrt(1+4/q^2)) = sqrt(1+4/q^2)
for q>=1. This constructs actual bounded operators, not scalar finite-dimensional commutators. It is an elementary two-block realization in the Popa/Brown–Pearcy tradition, not a new asymptotic exponent. Compare Tao's Proposition 0.2 (2019).

## 2. Exact zero-defect interior root for the joint-row construction

Use the pinned JOINT_ROW_BALL proof cited above, with n>=3, a_i=1/2+8i/(25n), c_i=1-a_(i+1) for i<n, c_n=0, M=11, K=35, delta=1/(Kn^2). The exact lift p_i=-a_i z_i v*-c_i z_(i+1)u*, source s_n=1, and map F_i=s_i+E_i+lambda[-(i/n)p_(i+1)-p_i u p_n] (terminal nonlinear term zero) obey the strict weighted ball estimate ||F(z)||_d <= (1-eta)M for ||z||_d<=M, eta=1/(5000n), lambda=1/(Kn), d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i). In that proof, the nonterminal Frobenius row estimate is 1-8/(25n) in squared norm, the joint nonlinear row envelope has positive margin 4603/2187500>1/5000, and the terminal PSD check yields 1+0.909 M<M with margin 1/1000. These are uniform operator-norm bounds with all rows included, not finite matrix samples. The d_i>=1 follow from a_i>=1/2 and c_i<1/2.

For clarity, the exact root used here needs no unproved Lipschitz contraction: set R=1+eta/2, P_0(t)=0, P_(l+1)(t)=t F(P_l(t)). On |t|<=R each polynomial is bounded by M by strict invariance. The difference P_(l+1)-P_l is divisible by t^(l+1), by the ordered product difference identity. For every norm-one complex linear functional, the maximum-modulus theorem applied to the quotient gives ||P_(l+1)(1)-P_l(1)||_d<=2M R^(-(l+1)), by Hahn–Banach. The geometric sum converges, hence P_l(1) converges in the complete finite tuple norm to z with F(z)=z by continuity and ||z||_d<=M. This is the exact root conclusion explicitly noted in the pinned proof. No finite truncation error needs to be included in the following estimate.

With b_i=n p_i, the pinned Tao matrix identity and diagonal similarity yield bounded D_q,X_q in M_n(B(H)) for any q>1 with residual supported only in corner (1,n):

    ||[D_q,X_q]-I|| <= 12n q^(-(n-1))/d_2,
    ||X_q|| <= 1+11/[35 n(q-1)],
    ||D_q|| <= 35q sqrt(q^2+1)n^2 + [1+11q^2/(q-1)]n.

The transfer follows directly from the row-one bound in that note, and vanishing of all rows 2,...,n by the actual fixed point. Replacing q sqrt(q^2+1) by q^2+1/2 increases the D bound (square nonnegative sides). The squared weight
    d_2^2=product_(i=2)^(n-1) a_i/(1-a_(i+1))
is rational, so the residual inequality is checked by squaring nonnegative quantities.

For H identify H^n with H unitarily via a basis partition. More generally in a unital algebra admitting complete u,v use t_j=u^(j-1)v (j<n), t_n=u^(n-1), with t_i*t_j=delta_ij 1, sum t_i t_i*=1. The map A↦sum t_i A_ij t_j* is an injective unital *-homomorphism, hence isometric, so it preserves error and both norms.

## 3. Exact interval certificate, including the infinite tail

Let L=ln(1/epsilon). For 2<=1/epsilon<=65536 divide into 240 closed intervals [l,h] with
    l=2^k (16+j)/16, h=2^k(17+j)/16,
    1<=k<=15, 0<=j<=15.
These intervals cover the entire range, with adjacent endpoints coincident. For every interval use the rational lower bound
    L >= L_0 = 693 k/1000 + 2 sum_(i=0)^2 (j/(32+j))^(2i+1)/(2i+1).
Indeed ln2>693/1000 follows from the first three terms at t=1/3, and the same positive-term atanh expansion bounds ln(1+j/16). No decimal logarithm is used.

The original exact checker searches n=2,...,k+12, q=t/64 (integer t), taking the smallest t>64 satisfying the following sufficient residual test:
    n=2: 8 h^2 <= q^2;
    n>=3: 144 n^2 h^2 <= d_2^2 q^(2(n-1)).
For each candidate it evaluates the rational squared upper norm product U^2 using section 1 or section 2:
    n=2: U^2=(q^2+3/2)^2(1+4/q^2);
    n>=3: U=[35 n^2(q^2+1/2)+n(1+11q^2/(q-1))][1+11/(35n(q-1))].
Choose the smallest computed ratio U^2/L_0^4 among this finite set. The table result.json records (k,j,n,t) for each interval. The largest ratio is at most 965^2, as certified by integer cross multiplication; the exact integer ceiling of its square root is 965. Thus the norm product is at most 965 L^2 for every real epsilon in the interval, while the residual is at most 1/h<=epsilon. The search is only a way of finding certificates; no optimality, or equivalence of the sufficient residual bound to the true operator norm, is needed.

For L>=16 ln2 use the pinned joint-row proof's q=2 construction: n=ceil(L/ln2)+6, residual <=epsilon, product <=172 n^2 for n>=7. Then n<= L/ln2+7 and ln2>69/100, so
    172 n^2/L^2 <=172(100/69+7/(16*69/100))^2=26875/36<750<965.
This covers the entire infinite tail analytically rather than extrapolating from the finite table.

## 4. Reproduction and status

Run node check.js (Node standard BigInt only). The first search bracket was too small for the largest two-block q; widened before the recorded successful run. The checker executes 4560 exact sufficient residual tests and 240 exact bin-product tests plus one tail test. The 4560 one-step negative controls reject q decreased by 1/64 in the *sufficient scalar envelope*, not actual operator counterexamples; two further controls reject a 900 coefficient for this frozen search and an undersized two-block q. The exact result is 965, not the looser 1000 guard. The derivation above supplies the universal operator and continuum transfer that a finite grid alone would not establish. All generated data and code here are original; no third-party code/data redistributed.

At intake December 13, catalogue 85a lists established upper 4 (Bilich), Jacob 3*, Sparks 2*, lower 1 (Popa). PR #681 merged December 11 at 08:57:06 UTC. A targeted Feng PR search returned no matching submission; not exhaustive. The catalogue quantity is the exponent, so this quantitative companion is not an additional record or a request to remove the verification asterisk. External independent review, full native falsIF.ai admission/execution, Lean and Governor release are not obtained; the primary C030/C039 certification remains separate. Prior work: Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131; Krishna–Johnson, https://arxiv.org/abs/2104.02035; Bilich and Jacob as cited in the catalogue. The inherited Sparks joint-row construction and cubic companion are pinned above. No priority or optimal-constant claim.
