# Weighted-gauge trace moments and a similarity-invariant spectral gate for C030

Zach Sparks (falsIF.ai), GPT-6.2 mathematical derivation and same-agent exact controls, 20 December 2026. Amendment C scoped analytical note; not a new catalogue exponent, universal lower bound, independent verification, native receipt, kernel certification or Governor release. Weighted Cuntz gauge/KMS states, contraction dilation and Stirling numbers are classical; no novelty claim.

## 1. Setup and actual weighted degree

Use the C030 construction in [pinned proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) and the [two-charge coefficient proof](https://github.com/zpsparks2026/optimizationproblems/tree/e1519b160c8f6ddfb521b5a96ee6cd085eb5cb13/falsifai-research/c85a-exponent-two/two-charge/). Work in its concrete binary prefix Cuntz representation with integer pair grading (a countable Hilbert space), and on H^n. Write D=D0, X=X0, E=C_r=e_{1n}r, so [D,X]=I+E. These are bounded at every fixed n. Let t=(sqrt(5)-1)/2, so t+t^2=1, 0<t<1. Assign u weight 2, v weight 1 and matrix unit e_{ij} weight j-i. This is an isometric circle action alpha, implemented by the inner integer pair grade and outer diagonal phases. The previous proof gives b_{i,k} charges (i-n+k,n-i-1-2k), hence weighted inner degree i-n-1 for every k. The actual norm-convergent Taylor series gives this degree for b_i. Directly checking the diagonal, lower shift, upper shift and last column in D and X then gives alpha(D)=e^{i theta}D and alpha(X)=e^{-i theta}X. The residual has inner degree 1-n, so E is fixed. In particular XD and X^k D^k lie in the fixed C*-algebra.

## 2. State, trace and spectral transfer

There is a positive normalized state phi_H on the concrete Cuntz algebra with
phi_H(W_a W_b*)=0 if a!=b and t^{2 Z(a)+O(a)} if a=b.
One direct construction is to take the average of vector states on basis strings consisting of a random length-L Bernoulli prefix (probabilities t^2,t), a fixed constant tail and integer pair grade zero. For L at least both word lengths, the diagonal expectation of a monomial is the displayed value: unequal counts change the grade; equal counts imply equal lengths, and unequal prefixes have disjoint cylinders. These bounded positive states converge on the dense monomial span and thus on its C*-closure. No measure or source data needs redistribution.

For homogeneous a of weighted degree d and any b, phi_H(ab)=t^d phi_H(ba). To verify on monomials W_p W_q*, W_r W_s*: if q is a prefix of r=q c, the first product has nonzero expectation only when s=p c. The reversed product then reduces to W_r W_r*, so the ratio is t^{weight(p)-weight(q)}. If r is a prefix of q=r c, nonzero requires p=s c; reversed product is W_q W_q* and the ratio is again the same. If neither comparable, the product is zero; applying the same reasoning to the reverse shows that both expectations vanish. Extend by linearity and continuous Fourier projection to homogeneous elements.

Define phi on M_n by phi(Y)=sum_i w_i phi_H(Y_ii), w_i=t^{-i}/sum_{j=1}^n t^{-j}. This positive normalized state satisfies the same identity for the combined degree, since w_i/w_j=t^{j-i}. The fixed algebra therefore carries its restriction tau as a tracial state. In particular, for T in this algebra and R>rho(T), set P=sum_{k>=0}(T*)^k T^k/R^{2k}; the series converges in norm by the spectral radius formula. P>=I and T*PT=R^2(P-I), so S=P^{1/2} is invertible within the fixed algebra and ||STS^{-1}||<=R. The trace is invariant under this similarity. It follows that |tau(T^k)|<=rho(T)^k by letting R decrease to rho(T). Spectra agree in the unital C*-subalgebra and B(H^n) by inverse-closedness. Thus this is a genuine unrestricted whole-space similarity-invariant spectral gate, not a bound on a compression alone.

## 3. Exact moments before the first defect return

Every nonzero block of D or X moves the outer row upward in index by at most one; the defect goes from n to 1. A closed block path containing E requires at least n-1 other ordinary steps. Hence phi of any word with at least one E and fewer than n-1 ordinary letters vanishes (multiple E factors only strengthen the required upward displacement).

Set F_k=phi(X^k D^k), F_0=1. The exact commutator identity gives
(t-1) F_k = k F_{k-1} + sum_{j=0}^{k-1} phi(X^j E X^{k-1-j} D^{k-1}).
Indeed move the leading D across the state using the degree +1 relation. If 1<=k<=floor(n/2), the sum vanishes since 2k-2<n-1. Thus F_k=(-1)^k k!/(1-t)^k. Normal ordering (XD)^m with DX=XD+I+E gives the ordinary Stirling coefficients S(m,k) on X^k D^k and terms with an E and at most 2m-2 ordinary letters. One can induct by multiplying the ordinary normal forms by XD on the right, using D^k X=XD^k+kD^{k-1}+sum_{j=0}^{k-1}D^j E D^{k-1-j}; terms already containing E need not be reordered further. Consequently, for m<=floor(n/2),

tau((-XD)^m)=G_m=(1-t) sum_{j>=1} t^{j-1} j^m.

The scalar identity follows by exponential generating functions near zero: sum_m (sum_k S(m,k)F_k) z^m/m! = 1/(1+(e^z-1)/(1-t)) = (1-t)/(e^z-t). This is the generating function of (-1)^m G_m. In particular rho(XD)>=G_m^{1/m}. Choose m=floor(n/2) and j=ceil(m/(-log t)) in the positive sum to obtain liminf_{n->infty} rho(XD)/n >= 1/(2e log(1/t)). This is a linear obstruction, not a superlinear endpoint exclusion.

For odd n=2h+1 the very first factorial-moment defect correction is explicit:
(t-1)F_{h+1}=(h+1)F_h + w_1 delta^{-h} phi_H(r u^h) sum_{j=0}^h t^{-j}.
Move X^j cyclically with multiplier t^{-j}. Every contributing path from 1 to n now has exactly 2h steps, all lower; the h D steps contribute delta^{-h}u^h and the h X steps identity. The two-torus state kills all Taylor coefficients of r u^h except k=h by their two charges (k-h,2h-2k). Thus delta^{-h}phi_H(r u^h)=phi_H(r_h u^h), where r_h is the coefficient of z^h in the pinned residual series. This identifies one concrete surviving middle coefficient; its value is NOT evaluated here.

## 4. Finite Toeplitz necessary test beyond individual moments

For T=-XD and R>rho(T), the above similarity gives a contraction A=STS^{-1}/R in the fixed algebra. For a contraction A on a Hilbert space, the standard isometric dilation V on H direct sum H direct sum ... given by V(x0,x1,...)= (Ax0,(I-A*A)^{1/2}x0,x1,...) has P_H V^k|_H=A^k. Apply this in the GNS representation of the state and form the Gram matrix of V^i xi for its unit cyclic vector xi. Its scalar Toeplitz entries are c_k=G_k/R^k for k<=floor(n/2), with c_0=1 and real moments. Therefore the matrix for any indices 0<=i<=m is PSD also at R=rho(T) by continuity. In particular indices 0,1,m (m>=3) give the exact necessary inequality

R^{2m}-G_1^2 R^{2m-2}-G_{m-1}^2 R^2-G_m^2+2G_1 G_{m-1} G_m >= 0.

For any positive rational R with this expression negative, rho(XD)>R: if rho<=R, the contraction argument (or its boundary limit) forces PSD at R. All G_k are in Z[t] by G_0=1 and G_m=(1+t sum_{k=1}^{m-1} binom(m,k)G_k)/(1-t), since the geometric distribution renews after its first trial. Also (1-t)^(-1)=2+t. The exact checker finds strictly stronger rational lower bounds than rounding the individual moment root upward at resolution 1/10000 for every 3<=m<=48. E.g. for n>=16 (m=8) rho(XD)>8.0858, whereas G_8^(1/8)<8.0713. For n>=96 (m=48) rho(XD)>39.1901 versus G_48^(1/48)<39.1488. These are scoped numerical consequences of exact algebraic inequalities with universal operator transfer; no finite matrix is used as a physical commutator witness.

## 5. Boundaries and next obligation

The original exponent-two construction was reaudited: weighted inverse, point-source invariant ball, nonlinear contraction 1040/4096<1, and norm/error transfer are consistent. PR681 merged 11 Dec 2026; catalogue 2* still listed, established 4. PR803 (14 Dec) claims exact exponent 1 via fixed K, not the exact O(log) endpoint. No new A-eligible competitive bound. This note tests actual balanced return/moment dynamics, but does not compute the first neutral return, all mixed radii, a superlinear lower bound, or a new constructive upper exponent. Neither the finite moment checks nor the trace argument replace the actual C100/C039 five-target native certification; full source-specific independent admission, measured full-project host and included allowance remain unconfirmed. No independent review or Governor release. Next: evaluate phi_H(r_h u^h) by an exact scalar recursion for the actual nonlinear b coefficient; use it to extend the Toeplitz obstruction past the first wrap, or prove a stronger joint mixed-return bound. Do not infer universal lower bounds from this specific geometry.

## 6. First-wrap ordinary-moment correction (same-day supplement)

For odd n=2h+1 let m=h+1 and K=w_1 phi_H(r_h u^h), the scalar identified in section 3. The first ordinary moment beyond the no-defect window also has a closed exact correction:
    tau((-XD)^m)=G_m+(-1)^{m+1} m K/(1-t).
To derive it, normal-order (XD)^m. Terms with a defect and any additional letter-pair reduction vanish under phi by the path gate. The surviving terms with precisely one E originate in the full-length bubble-sort normal ordering: moving the j-th X across the earlier D's creates an E at the interchange with D_k for 1<=k<j<=m. At this swap the prefix has j-1 X and k-1 D letters, so the KMS cyclic factor is t^{k-j}. After cyclic movement every remaining step is lower and the trace equals K times that factor. Thus the defect terms from normal ordering contribute K sum_{d=1}^{m-1}(m-d)t^{-d}. The ordinary Stirling term with k=m has the additional factorial moment correction K sum_{j=0}^{m-1}t^{-j}/(t-1); all smaller factorial moments are unchanged. With q=1/t,
    sum_{d=1}^{m-1}(m-d)q^d - q/(q-1) sum_{j=0}^{m-1}q^j = -m q/(q-1) = -m/(1-t).
This is elementary geometric summation, verified exactly for m=2,...,128 by the extended checker, including a wrong-modular-factor control. Multiplying by (-1)^m gives the asserted correction. In particular any upper bound rho(XD)<=R implies the necessary disk constraint
    |G_m+(-1)^{m+1} m K/(1-t)|<=R^m.
This reduces the first surviving mixed return to one explicitly named scalar coefficient. Its value, and later wraps with more path freedom, remain open; no new exponent or endpoint closure is claimed.
