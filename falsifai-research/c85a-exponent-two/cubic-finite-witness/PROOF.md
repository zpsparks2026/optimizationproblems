# Quadratic-degree rational witnesses for the variable-slope bound below 110

Zach Sparks (falsIF.ai), 13 December 2026; derivation and exact supplementary controls with GPT-6.2. Provisional analytical constructive companion; no additional catalogue exponent, independent external review, full native evaluation, Lean/kernel certification or Governor release. This extends the degree-marking method of the December 11 [C052 note](https://github.com/zpsparks2026/optimizationproblems/blob/6f82e9e92180a0947ec8a4a435b1c0ab0963af78/falsifai-research/c85a-exponent-two/POLYNOMIAL_DEGREE.md) to the substantially sharper [cubic construction](https://github.com/zpsparks2026/optimizationproblems/blob/7672427f5efc2b0ab7f9063faf11e5415c5137cb/falsifai-research/c85a-exponent-two/VARIABLE_SLOPE.md). It replaces exponentially growing naive Picard word-degree with quadratic word-degree; it does not improve the asymptotic norm-product coefficient.

## 1. Statement and precise dependencies

Fix n>=100000, a_i=A(i/n) with A(x)=(282+407x+18x²+37x³)/1000, c_i=1-a_(i+1) for i<n, c_n=0, M=197/25, K=352/25, q=23/8, lambda=1/(Kn), delta=1/(Kn²). Work in any nonzero unital complex C*-algebra with two orthogonal isometries u,v; their ranges need not sum to 1. Use the original cubic proof's finite tuple norm ||z||_d, d_n=1, d_i/d_(i+1)=sqrt(a_i/c_i) for 2<=i<n, d_i>=1, and z_1=z_(n+1)=0. The published proof's exact Bernstein and PSD inequalities give the universal strict ball estimate
    ||F(z)||_d <= (1-eta) M for ||z||_d<=M, eta=1/(100000 n),
where
    p_i(z)=-a_i z_i v* -c_i z_(i+1) u*,
    E_i(z)=a_i v z_i v* + c_i v z_(i+1) u* + a_(i-1) u z_(i-1) v* + (1-a_i) u z_i u*,
    F_i(z)=s_i+E_i(z)+lambda N_i(z),
    s_n=1, s_i=0 otherwise, N_i(z)=-(i/n)p_(i+1)(z)-p_i(z)u p_n(z) for i<n, N_n=0.
These are the same maps and actual operator bounds as the pinned cubic proof, not sampled finite-dimensional hypotheses. In particular ||E||_d<=1 and d_i||p_i(z)||<=||z||_d for i>=2. Adjacent ratios are <2: a_i<=93/125 and c_i>=32/125. Thus on the M-ball, the difference of ordered products and d_n=1 give
    ||N(z)-N(w)||_d <= (2+2M)||z-w||_d,
    ||F(z)-F(w)||_d <= [1+lambda(2+2M)]||z-w||_d <= 2||z-w||_d.
The final inequality uses n>=100000. This elementary local Lipschitz upper bound is NOT a contraction claim.

Let B=200000 n, L=ceil(log_2 B), J=B(2n+24+L), all integers. There are D_n,X_n in M_n(B0), entries rational *-polynomials in u,v of word degree <=2J, satisfying the full finite norm and residual inequalities of Section 3 of the cubic proof. Consequently the same limsup coefficient <=492884480/4481689<110 holds with quadratic-in-log(1/epsilon) word-degree witnesses, including the unital matrix collapse described below. B here is an integer budget parameter, not the algebra B0.

## 2. Exact finite coefficient recurrence

Put R=1+eta/2=1+1/B. Define finite Banach-valued polynomials P_0(t)=0, P_(r+1)(t)=tF(P_r(t)). The strict ball estimate implies ||P_r(t)||_d<=M for |t|<=R by induction because R(1-eta)<1. Also ||P_r(1)||_d<=(1-eta)M for r>=1. Subtracting the maps (including the difference identity for ordered products) proves P_(r+1)-P_r is divisible by t^(r+1).

Instead of expanding P_J, compute its stabilized coefficients directly:
    z_1=s; z_j=0 for j<=0;
    (z_j)_i= E_i(z_(j-1)) -lambda(i/n)p_(i+1)(z_(j-1))
       -lambda sum_(k+l=j-1; k,l>=1) p_i(z_k)u p_n(z_l), 2<=i<n, j>=2;
    (z_j)_n=E_n(z_(j-1)).
Here z_j denotes a whole tuple, and subscripts i denote coordinates; boundary coordinates are zero. This recurrence follows by coefficient extraction from tF and computes all coefficients through J of P_J; higher iterations have identical coefficients through J. It uses rational arithmetic, addition and ordered multiplication in the free *-polynomial algebra, followed by evaluation at u,v. Set z=sum_(j=1)^J z_j.

Every coefficient z_j has word degree <=2(j-1). The source has degree zero, E adds at most two letters, the linear p term at most one, and the quadratic term at most three beyond the degrees of its two inputs; for k+l=j-1 this is <=2(j-3)+3=2j-3. Thus z has degree <=2J-2, p_i(z) adds one and p_i(z)u adds at most two. No irrational weights enter the actual coefficients. The recurrence uses O(n J²) shared tuple-entry arithmetic operations without expanding words; no bound on expanded word count, bit size or practical runtime is claimed.

## 3. Finite discrete norm estimate (no fixed point, Hahn–Banach or maximum modulus needed)

For a polynomial Q(t)=sum q_j t^j of degree d and a complex normed vector space, choose an integer N>d and a primitive complex Nth root of unity omega. Finite geometric sums give
    q_j R^j=(1/N) sum_(k=0)^(N-1) omega^(-jk) Q(R omega^k).
Consequently ||q_j||<=C R^(-j) whenever ||Q(t)||<=C on |t|=R. This is just a finite algebraic identity and the triangle inequality; the roots of unity are used for the proof, not the rational witness. In particular the sum of coefficient norms beyond J at t=1 is <= C R^(-J)/(R-1).

Bernoulli gives R^B>=2. Therefore tau=M R^(-J)/(R-1) <= M B 2^(-(2n+24+L)) <= M 2^(-(2n+24)). Since 100000<=2^17 and n<=2^n, tau<=eta M. The exact truncated z satisfies ||z-P_J(1)||_d<=tau and ||z||_d<=M. For Q=P_(J+1)-P_J, the disk bound is 2M and all coefficients through J vanish, so ||F(P_J(1))-P_J(1)||_d<=2tau. The Lipschitz estimate of Section 1 yields
    ||F(z)-z||_d <= 2tau+2tau+tau=5tau <=2M 2^(-(2n+20)).
This is the same finite defect bound as the published cubic proof, with a finite rational recurrence of quadratic word degree rather than exponentially growing naive iteration. No numerical stability, analytic extension, or fixed-point existence premise is required.

## 4. Transfer to the actual commutator

Use b_i=n p_i(z), J0 the lower identity shift, J_u lower u shift, V diagonal v, U0 upper shift (U0)_(i,i+1)=i1, C_b last column b. The pinned cubic proof establishes
    X0=J0+delta C_b, D0=delta^(-1)(J_u+V)+U0+C_(bu),
    [D0,X0]=I+C_res,
    res_i=n(z_i-F_i(z)) for i>=2,
    ||res_1||<=21n/d_2.
The latter bound uses ||z||_d<=M only. For S=diag(q^(i-n)1), Dq=q S D0 S^(-1), Xq=q^(-1) S X0 S^(-1), the inherited exact operator norm estimates are
    ||Xq||<=1+M/(Kn(q-1)),
    ||Dq||<=K q sqrt(q²+1)n²+[1+Mq²/(q-1)]n,
    ||[Dq,Xq]-I||<=21n q^(-(n-1))/d_2+2Mn q/(q-1) 2^(-(2n+20)).
All coefficients in Dq,Xq are rational. Their matrix word-degree is <=2J. The pinned signed integral lower bound log d_2>=nG-2, beta=log q+G>2117/2000 and beta<log4 imply n~log(1/epsilon)/beta suffices (take the exact size choice in that proof). Thus the coefficient below 110 is preserved, with J=O(n²).

For exhaustive u,v, use t_j=u^(j-1)v (j<n), t_n=u^(n-1) to implement the unital isometric embedding A↦sum t_i A_ij t_j*, adding at most 2(n-1) letters. Every infinite-dimensional complex Hilbert space has such a pair by a basis partition. This gives degree <=2J+2(n-1) in the original isometries. For the general properly infinite case, use the pinned two-size unital corner embedding from [WEIGHTED_RESIDUAL.md](https://github.com/zpsparks2026/optimizationproblems/blob/f68c98ced99f26dba14157008b1897fa706f9cd1/falsifai-research/c85a-exponent-two/WEIGHTED_RESIDUAL.md). The C052 note details the word-degree accounting: corner unit degree <=4, corner isometries degree <=8, corner embedding partial isometries degree <=2n. Hence substitution and the embedding retain quadratic word degree, bounded for example by max(16J(n)+4n, 2J(n+1)+2(n+1)). No irrational balancing is necessary: take the maximum X bound at size n and maximum D bound at size n+1, which have the same leading asymptotic product. Both residuals are <=epsilon for sufficiently small epsilon by the pinned n,n+1 choice. The statement is asymptotic; the original uniform all-epsilon theorem is unchanged.

## 5. Reproduction, adversarial controls and scope

Run node check.js. The exact rational free-word recurrence is compared against independent expansion of the right-support formula for the truncated polynomial map through order six, n=3,4,5; this checks algebraic identities, NOT small-n validity of the cubic ball estimate. The reductions Uu=1 and Vu=0 are used without assuming exhaustive ranges. Synthetic noncommuting inputs at n>=4 reject reversal of the ordered product. The first exploratory negative control incorrectly required natural iterates to expose reversal at n=3, where the two coordinates coincide and convolution is symmetric; corrected to a genuinely noncommuting synthetic control. Exact integer checks cover the tail budget, and finite-field DFT orthogonality is a supplementary algebra control, not a substitute for the complex norm argument in Section 3. See result.json.

At intake December 13 the catalogue still lists Sparks 2*, Jacob 3*, established upper 4 (Bilich), lower 1 (Popa); upstream PR #681 merged December 11 at 08:57:06Z. A targeted kelvinfkr PR search found no matching competitor, not exhaustive. The present finite witness is a constructive refinement of the public cubic note, not a new catalogue record or improved exponent. The original full C039 theorem and C048 strict comparator controls remain primary for native certification; this follow-on must not expand the priority job without independent review. No native execution, independent admission, full kernel proof, new Governor decision or release is claimed.

Prior work: Tao, J. Operator Theory 82 (2019), 369–382, https://arxiv.org/abs/1805.11131; Krishna–Johnson, https://arxiv.org/abs/2104.02035; Bilich and Jacob as credited in https://teorth.github.io/optimizationproblems/constants/85a.html; C052 and variable-slope notes linked above. No third-party code or data redistributed; no novelty/priority assertion.
