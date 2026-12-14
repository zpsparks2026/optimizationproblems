# Two-arm circular labels for high-order commutator matching

Zach Sparks (falsIF.ai), GPT-6.2 analytical assistance, 14 December 2026. **Provisional analytical quantitative refinement of André Röhrig's exponent-one construction.** The underlying cycle method and the block commutator template are credited to Röhrig and Tao. This note independently derives the modified geometry, matching, and explicit estimates; no claim of independent priority for exponent one, a new catalogue record, peer review, native validation, or kernel certification. Source [Röhrig's written proof](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md) (blob 1b862a9114a18c672f626b02067d07b03bc0d61b), [PR803](https://github.com/teorth/optimizationproblems/pull/803) open at audit; [previous balancing note](https://github.com/zpsparks2026/optimizationproblems/tree/64bbf6fc4d1a9a4db26dd3521be1eb95c0517b87/falsifai-research/c85a-exponent-two/balanced-cycle). No source files redistributed.

## Theorem candidate

Write s=log_2(1/eps). For every infinite-dimensional complex Hilbert space H and s>=32768,

    m_H(eps) <= 3s * 2^(42 sqrt(log_2(3s) log_2(log_2(3s)))).

This is a quantitative strengthening of our earlier conditional 2/3-power subpower overhead. It still only gives catalogue exponent one, not the exact O(s) endpoint. The proof below uses bounded complex labels rather than the prior real opposite-sign labels. The two-arm geometry replaces exponentially many arms with exactly two, with a polynomial inverse-gap bound.

## 1. Infinite partitions with symmetric circular prefixes

Fix K>=1. Set M=2, d=2K+1, q_1=K+1, q_2=K+2, N=4K(K+2)+1. For r=1,...,K let m_r=ceil(r/2) if r is odd and -r/2 otherwise. The position (i,r) has offset q_i*m_r. All offsets and zero are distinct modulo N: within an arm this is immediate; between arms, coprimality of q_1,q_2 would force the nonzero multiplier of q_1 to be divisible by q_2, impossible as |m_r|<=K. All offsets have absolute value <=K(K+2), and all differences have magnitude <N/2.

Take the countable vertex set Z={0,1} x (Z/NZ) x N_0. With position index p=(i-1)K+r-1, assign the child of center (b,g,h) at position (i,r) to be (1-b,g+q_i*m_r mod N,2K*h+p). This is a bijection from center-position pairs of a fixed color to all vertices of the opposite color: division by 2K recovers h,p, then subtract the offset to recover g. Thus each color's centers and their 2K children form a disjoint partition of the same set; each vertex is center in one partition and noncenter in the other.

On E=ell^2(Z), use u diagonal with label a_(b,g,h)=exp(2 pi i g/N). In a block these labels are distinct, all have modulus one, diameter at most Q=2 and gaps at least 2 sin(pi/N)>=4/N (the chord lower bound follows from concavity of sin on [0,pi/2]). Use the weaker inverse-gap bound N. On each arm put weight one on every forward edge and a variable complex return from each noncenter to its center; all other entries zero. Edge matrices are B_xy with directed edge y->x.

For a simple cycle of length j+1 using the return at depth j, the labels are a rotated set of consecutive equally spaced circular nodes indexed from -floor(j/2) to ceil(j/2), with center at index zero. The modulus of the denominator P(y)=product_(x!=y in cycle)(a_y-a_x) at sorted position l is

    D_l = product_(r=1)^l f(r) * product_(r=1)^(j-l) f(r),
    f(r)=2 sin(pi q_i r/N).

Here f(r)>0 and increases for r<=j since q_i j<N/2. For l<floor(j/2), D_(l+1)/D_l=f(l+1)/f(j-l)<=1; symmetry gives the other half. Hence the center, at l=floor(j/2), minimizes |P| and

    |P(center)/P(y)|<=1.

This exact inequality needs no small-angle approximation. In particular the residue leakage divided between two arms is at most 1/2. The circular shift allows every vertex to be both a center and child without any unbounded label drift.

## 2. Formal diagonalization and matching

Fix n>=K+1, n>=2, tau=1/n. In formal power series modulo z^(n+1), let derivative operator Dcal=tau*z^3*d/dz. For a block A=diag(a_x) and edge matrix B, solve (A+zB)G-Dcal G=G Lambda with G_0=I, Lambda_0=A, diagonal Lambda and all G_m (m>0) zero on diagonal. Coefficient comparison gives

    Lambda_m=diag(B G_(m-1)),
    (a_y-a_x)(G_m)_xy =
      (B G_(m-1)-tau(m-2) G_(m-2)-sum_(r=1)^(m-1) G_(m-r)Lambda_r)_xy  (x!=y).

Negative indices are zero. The derivative diagonal is zero (for m=2 its multiplier is zero). Distinct labels give existence and uniqueness by induction. Every monomial in (G_m)_xy follows a walk from y to x of length at most m, and every monomial in Lambda_m(y) a closed walk at y of length at most m: multiplication by B appends an edge, the derivative costs two degrees, and a diagonal factor prepends a closed walk. A simple directed cycle of length m contributes its edge-weight product divided by P(y), exactly once: there can be no derivative or earlier closed subwalk in a simple cycle of full length. This is the cycle mechanism of Röhrig's proof.

Let the two partition operators be v and w, with corresponding common-basis diagonal series Lambda^v,Lambda^w. Match Delta=Lambda^v+z^2 I-Lambda^w through degree K+1. Degrees zero and one already agree. At stage j, with all returns at depths >=j zero, adding s_c P_ij(c)/2 to each of the two depth-j returns at center c increases the coefficient Lambda_(j+1) at c by s_c, and at a child y on that prefix by h_y s_c with h_y=P_ij(c)/(2P_ij(y)), otherwise zero. Indeed, a closed walk using the new return must have length >=j+1, and equality forces that simple cycle; all earlier coefficients are unchanged. By Section 1, |h_y|<=1/2.

Let e_y be the coefficient discrepancy at degree j+1 before this update, p(y) its unique parent in the other partition, and sigma_y=+1 for color zero, -1 for color one. The update makes the discrepancy e_y+sigma_y(s_y-h_y s_p(y)). On bounded complex vertex families use the map s -> (h_y s_p(y)-sigma_y e_y)_y. Its Lipschitz constant is <=1/2 in the supremum norm on the complete space ell^infinity(Z;C). A bounded e yields a unique fixed point with ||s||_infty<=2||e||_infty (Banach contraction or Neumann sum). This proves exact stage matching simultaneously over the infinite partitions. Real coefficients are not required; all algebra, gap estimates and the contraction are valid over C.

## 3. Uniform bounds and actual operator realization

Write g_m for the maximum absolute row-sum norm of G_m. For b>=1 bounding the row sum of B, the displayed recurrence gives ||Lambda_m||_row<=b g_(m-1) and

    g_m<=N (g_(m-2)+b sum_(i=0)^(m-1) g_i g_(m-1-i)).

The derivative factor has modulus <=1 through degree n. For C0=N(b+1), the Catalan sequence T_m with T_0=1, T_m=sum T_i T_(m-1-i), and T_m<=4^m bounds g_m<=C0^m T_m by induction: N/C0^2+Nb/C0<=1 and T_(m-2)<=T_m for m>=2. The bound (4C0)^m follows, and also bounds the diagonal coefficients (as b<=C0).

Set C=8Nd. At the start of stage j suppose earlier return weights at depth r are bounded by A^(r+1), A>=1. In each block conjugate by the constant diagonal with entry A^depth. Forward edges become A, previous returns have modulus <=A, and all row sums are <=dA. Because the similarity commutes with the label matrix and diagonal series and is constant in z, it preserves the entire diagonal series (uniqueness or direct substitution), while retaining the gauge G_0=I and zero-diagonal positive coefficients. Apply the recurrence bound: diagonal coefficients <=(CA)^m. Thus ||e||_infty<=3(CA)^(j+1), and the new return is at most (Q^j/2)*6(CA)^(j+1)<=(3QCA)^(j+1). With A'=3QCA the invariant continues. Start A=1; after K stages A=(6C)^K is uniform. In particular each e is bounded and every use of Banach contraction is justified.

Now permanently conjugate the two completed partitions separately by their own A^depth diagonal. These bounded invertible similarities (norm <=A^K, inverse <=1) commute with u. The matching is preserved and the new v,w themselves have row sums <=dA on every block. Construct G^v,G^w anew; their diagonal series have not changed. In finite blocks the operator norm is at most sqrt(d) times the row norm by Frobenius, so with L=C d A, for 1<=m<=n,

    ||G_m^v||, ||G_m^w||, ||Lambda_m^v||, ||Lambda_m^w|| <= L^m,
    ||u||, ||v||, ||w|| <= L.

These uniform direct sums are bounded operators on E; the norms of the two conjugating matrices do not enter the subsequent norm product because the construction uses the new v,w directly. From N<=13K^2, d<=3K, C<=312K^3 we get

    L <= 936 K^4 (1872 K^3)^K <= (2048 K^4)^(K+1).

## 4. Formal discrepancy removal and exact commutator transfer

Since Delta has zero coefficients up to degree K+1, define the diagonal P=n sum_(j=K+2)^n Delta_j z^(j-2)/(j-2) and R=exp P in the truncated series ring. Dcal P=Delta and Dcal R=Delta R (all diagonal coefficients commute). Put F=G^v R (G^w)^(-1). All constant terms are I and inverse/exponential are finite operations in the quotient. The product rule and the diagonalization equations give exactly

    (u+zv+z^2 I)F-Dcal F=F(u+zw).

Indeed first apply the left operator to G^v R to obtain G^v R Lambda^w, then cancel G^w on the right using its equation. There is no approximate equality in this step.

For ||Y||_rho=sum rho^m||Y_m|| take rho=(8L)^(-1)(n L^2)^(-1/K). This submultiplicative norm gives ||G^v-I||_rho,||G^w-I||_rho<=1/7 and ||P||_rho<=2nL^2(Lrho)^K/(1-Lrho)<=16/(7*8^K)<=1. Thus ||F||_rho<4 by geometric inversion and ||R||_rho<=exp(1). Write F=I-sum_(j=0)^(n-1)c_j z^(j+1), so ||c_j||<=4rho^(-j-1). Coefficient comparison gives w=v-[u,c_0] and for 0<=j<=n-2, c_-1=0,

    [u,c_(j+1)]+[v,c_j]+(1-j/n)c_(j-1)+c_j[u,c_0]=1_(j=0)I.

On E^n let J be the lower shift with identity blocks, J_u with u, V the diagonal v, U upper shift U_(i,i+1)=iI, and C_b the last-column matrix b_i=c_(n-i), C_(bu) last column b_i u. Set X0=J+C_b, D0=n(J_u+V)+U+n C_(bu). Expanding brackets gives [D0,X0]-I=C_r, where

    r_i=n([v,b_i]+[u,b_(i-1)]+(i/n)b_(i+1)+b_i[u,b_n]-1_(i=n)I),

with b_0=b_(n+1)=0. This follows since [U,J]=I-nE_nn and the penultimate column contributions from [J_u,C_b] and [C_(bu),J] cancel. The displayed coefficient identities cancel rows 2,...,n. Set q=2/rho and S_ii=q^(i-n)I, X=SX0S^(-1), D=SD0S^(-1). Last-column norm is at most sum_(j=0)^(n-1)q^(-j)||c_j||<=8/rho; the lower and upper shifts scale by q and q^(-1). Hence ||X||<=10/rho, ||D||<=12Ln/rho. The corner before similarity has ||r_1||<=44nL rho^(-n-1), using ||[a,b]||<=2||a||||b|| and the three surviving terms. After similarity it is at most 88nL rho^(-2)2^(-n). Consequently both the norm product and residual are bounded by

    B(n,K)=7680 L^(3+4/K) n^(1+2/K),

with an additional factor 2^(-n) for residual. These are actual bounded operator witnesses on E^n. For arbitrary infinite-dimensional complex H, amplify by I_H and use the unitary E^n tensor H isomorphic to H from infinite basis cardinality, preserving norms. No finite matrix limit is invoked.

## 5. Quantitative optimization

Let t=log_2 n>=16, x=sqrt(t/log_2 t), K=floor x>=2. Then x/2<=K<=x, K+1<=3K/2, log_2 K<= (log_2 t)/2, 3+4/K<=5. The bound on L gives

    log_2(B(n,K)/n)
      <=13+(3+4/K)(K+1)(11+4log_2 K)+2t/K
      <=13+(285/8) sqrt(t log_2 t)+4 sqrt(t log_2 t)
      <=42 sqrt(t log_2 t).

Here 11+2log_2 t <= (19/4) log_2 t as t>=16, and sqrt(t log_2 t)>=8. Also log_2 t<=t/4 on t>=16, hence t+42 sqrt(t log_2 t)<=22t<=2^(t-1), the last by monotonicity of 2^t/t and evaluation at 16. Thus the residual <=2^(-n/2). For s>=32768 choose n=ceil(2s), so n>=65536 and n<=3s; monotonicity of the overhead proves the claimed estimate. In particular taking limsup gives exponent one, already publicly claimed by Röhrig; no independent priority or new exponent is claimed here.

## Reproduction and boundaries

Run check.js with Node.js. The exact integer tests check the offset injection, finite sample parent inverse, the factor-index monotonic comparisons, polynomial constants and dyadic rounding. Modular field tests use exact primitive Nth roots in prime fields and the coefficient recurrence, verifying earlier-coefficient preservation, the full cycle update at every vertex and rejecting undiluted return controls. Field checks do not certify complex magnitudes; the universal sine/product proof above does that. This is a conventional analytical candidate with full scope stated, not a native/Lean or external referee certification. The prior method is explicitly credited; the new geometry and quantitative estimate require independent review and no new catalogue submission is sought.
