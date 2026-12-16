# Fixed noncommuting matrix couplings with scalar overlap: a resolvent obstruction

Zach Sparks (falsIF.ai), 15 December 2026 (Central); developed with GPT-6.2. Scoped analytical research note, amendment C; no new catalogue bound, independent review, kernel proof, native execution or Governor release. No claim of novelty. This extends our preceding scalar/triangular resolvent screen to arbitrary fixed finite matrix coefficients. It is not a universal lower bound for Tao's problem.

## Statement

Let E be a nonzero complex Hilbert space, U,V isometries on E, and V*U = gamma I with |gamma|<1. Fix d<infinity and matrices A,B in M_d(C), not required to commute. Put X=A tensor U+B tensor V*. If X is nonzero, there exist C>0, an integer p>=2 and t0>0, depending on the fixed operator, and a maximal-modulus spectral point z0 with outward unit direction omega, such that

||((z0+t omega)I-X)^(-1)|| <= C t^(-p) (0<t<t0).

Consequently, if ||[D,X]-I||<=epsilon, then as epsilon tends to zero with X fixed, ||D||||X||=Omega(epsilon^(-1/(p-1))). In particular no such fixed X admits polylogarithmic cost. The result does not assert uniformity in varying coefficients or dimensions, nor cover |gamma|=1.

## 1. Two states for coefficient extraction

Let W=(U-gamma V)/sqrt(1-|gamma|^2). Then W,V are isometries with orthogonal ranges. For unit xi0, let xi_N=W V^N xi0. For 1<=k<=N, U^k expands into words in W,V of length k; every word applied to xi_N has W at position k+1 whereas xi_N has V there. Orthogonal prefixes give <xi_N,U^k xi_N>=0. Also V*xi_N=0. Any weak-star cluster point phi of these vector states on C*(I,U,V) has phi(U^k)=0 for k>=1 and phi(VV*)=0. In the GNS representation write xi for its cyclic unit vector; V*xi=0, and U^k xi (k>=0) are orthonormal by isometry and the vanishing moments. By swapping U,V we obtain another state psi with U* annihilating its cyclic vector and V^k producing orthonormal vectors. We use the same letters for represented operators. GNS representations are contractive. This construction uses no gauge automorphism, purity assumption or missing vacuum in a Cuntz representation.

## 2. Matrix stable factorization

Write z for a point of the unbounded component Omega of the resolvent set of X. For large |z| there is a solution H(z)~z^(-1)I to

(zI-gamma B H A) H=I.

Indeed w=1/z gives H=wI+gamma w B H A H; the analytic implicit function theorem at w=0,H=0 supplies a unique small germ. Set M=H^(-1), T=HA and Q=BH. Direct ordered multiplication gives

zI-X=(I-Q tensor V*) (M tensor I) (I-T tensor U),

since the cross term is gamma B H A, not gamma A H B. For large |z|, ||T||,||Q||<1, and therefore the inverse R(z) is

R(z)=(I-T tensor U)^(-1)(H tensor I)(I-Q tensor V*)^(-1).

All products and matrix orders are as displayed. On the first GNS cyclic vector the right inverse factor acts as identity and R(z)(v tensor xi)=sum_{k>=0} T^k H v tensor U^k xi. Taking k=0 shows H=(id tensor phi)(R) near infinity. The latter defines an analytic matrix H on all of Omega because R belongs to M_d(C*(I,U,V)) by inverse closedness of unital C*-algebras. The polynomial equation above extends by the analytic identity theorem on the connected open Omega. In particular H is invertible everywhere in Omega.

For each fixed k>=0 the bounded slice (id tensor phi)((I tensor U*^k)R) equals (HA)^k H near infinity and therefore throughout Omega. Bessel's inequality applied to R(v tensor xi) gives

sum_{k>=0} ||(HA)^k H v||^2 <= ||R||^2 ||v||^2.

Since H is invertible, an eigenvector of HA with eigenvalue of modulus >=1 would contradict this inequality. Thus r(HA)<1. Apply the same argument to R* with psi, using the reversed adjoint factorization near infinity; analytic continuation (or conjugation of the antiholomorphic identity) gives sum ||(H* B*)^k H* v||^2 <= ||R||^2||v||^2. Thus r(BH)<1. This is the crucial stability extension; a formal solution of the quadratic equation alone would not suffice.

Conversely if a matrix H satisfies (zI-gamma BHA)H=I and both r(HA),r(BH)<1, the ordered factors give a genuine bounded inverse by summable finite-matrix powers, and slicing its expansion with phi recovers H. Hence such a stable H is unique, at every z for which it exists. No assertion is made about unstable roots.

## 3. Polynomial resolvent bound, not merely a formal series

For a stable finite matrix T let L_T=sum_{k>=0}(T*)^k T^k. It is the unique positive-definite solution of L_T=I+T*L_T T. Conversely any such positive-definite solution implies stability by applying the equation to an eigenvector. The equation also yields L_T>=I and, with ell=||L_T||,

||T^k|| <= sqrt(ell)(1-1/ell)^(k/2),   sum_{k>=0}||T^k|| <= 2 ell^(3/2).

For ell=1 this follows directly as T=0. For ell>1 use similarity by L_T^(1/2) and 1-sqrt(1-1/ell)>=1/(2ell). Identical bounds hold for Q. Thus the actual infinite-dimensional inverse satisfies

||R|| <= 4 ||H||_F (tr L_T tr L_Q)^(3/2).

Take a maximal-modulus point z0 of the compact nonempty spectrum of X. If z0!=0 take omega=z0/|z0|; otherwise take omega=1. For t>0, z=z0+t omega lies outside the spectral disk and belongs to Omega. With A,B,gamma,z0,omega fixed, the graph of (H,L_T,L_Q) as a function of t>0 is semialgebraic in real and imaginary matrix entries: use the displayed quadratic equation, T=HA,Q=BH, the two Lyapunov equations, Hermitian symmetry and positive definiteness (principal minors). Existence and uniqueness were established above, not assumed by quantifier elimination. In particular the positive scalar upper bound 4||H||_F(tr L_T tr L_Q)^(3/2) is semialgebraic by the projection theorem. The elementary one-variable semialgebraic growth theorem at zero (e.g. Puiseux expansion or the polynomial root bound after replacing t by 1/t) bounds it by C t^(-p) for sufficiently small t and some integer p>=2. For background see Basu, Pollack and Roy, Algorithms in Real Algebraic Geometry (2nd ed., 2006), section 3.3; also Fichou, Real Algebraic Geometry lecture notes, Proposition 2.11, https://perso.univ-rennes1.fr/goulwen.fichou/RAG1.pdf. No uniform exponent or constant is claimed.

## 4. Transfer to the commutator

For R(t)=(zI-X)^(-1), [D,R]=R[D,X]R. Write [D,X]=I+E0, ||E0||<=epsilon. The norm of R'(t) is ||R(t)^2|| <=2||D||||R||+epsilon||R||^2. Therefore the reciprocal g=1/||R|| is locally Lipschitz with g'<=2||D||g+epsilon almost everywhere; g(0+)=0 since z0 is spectral. Integrating gives g(t)<=epsilon t exp(2||D||t), and at t=min(t0/2,1/(2||D||)) the sharper integrated exponential gives g(t)<=2 epsilon t (also when D=0). But g(t)>=C^(-1)t^p. Hence t^(p-1)<=2C epsilon. For small enough epsilon the choice t0/2 is impossible, so 2||D||>=(2C epsilon)^(-1/(p-1)). Multiply by the fixed positive ||X||. If X=0 there is no feasible epsilon<1. This is a fixed-operator obstruction; it neither improves nor contradicts the universal upper constructions with varying X.

## 5. Reproduction and next obligation

Run node check.js, an independently written prime-field formal-series control. It compares the ordered factor expansion against the direct powers of X using V*U=gamma, with noncommuting 2x2 and 3x3 matrices, through degree eight. Wrong factor order and wrong quadratic sign are negative controls. Finite controls do not establish GNS, stability, semialgebraic growth or the infinite-dimensional transfer. The proof above provides those analytical steps. Source background: Tao, Commutators close to the identity (2019), https://arxiv.org/abs/1805.11131; preceding scoped resolvent gate https://github.com/zpsparks2026/optimizationproblems/tree/9c2844b76d36a5f0f5e39c9f8f48a8e2806a868b/falsifai-research/c85a-exponent-two/resolvent-gate; Röhrig's exponent-one submission https://github.com/teorth/optimizationproblems/pull/803 (open Dec 15; exact logarithmic endpoint not claimed there). No third-party source data copied.

Next: determine whether stability can yield parameter-uniform semialgebraic growth across bounded finite d coefficient families. Compactness alone does not imply this, since the spectral radius need not be lower semicontinuous in arbitrary operator families. Also test operator-valued overlap or variable geometry. Prioritize actual C030/full native proof review; this note is not a new record.
