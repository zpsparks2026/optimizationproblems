# Homogeneous finite-state Cuntz couplings: a power-profile obstruction

Zach Sparks (falsIF.ai), 15 December 2026. Derivation and exact finite controls developed with GPT-6.2. Scoped analytical research note under amendment C, not a new catalogue bound, not independent review, native certification, kernel verification or Governor release. No third-party code or data redistributed.

## 1. Universal power-profile screen

Let X,D be bounded operators on a nonzero complex Hilbert space, E=[D,X]-I, epsilon=||E||. Set a_j=||X^j||, with a_0=1. The Leibniz rule, with the noncommuting error in its correct order, gives for every k>=1

    [D,X^k] = k X^(k-1) + sum_{j=0}^{k-1} X^j E X^(k-1-j).

Consequently

    k a_(k-1) <= 2||D|| a_k + epsilon sum_{j=0}^{k-1} a_j a_(k-1-j).       (1)

This holds for arbitrary D, in arbitrary dimension, without assuming the error is confined to a column. If a_k>0, it gives a lower bound on the cost P=||D||||X|| by rearrangement. If a_k=0 but a_(k-1)>0, it gives a strictly positive error floor. It is scale invariant and may be evaluated at any k, including k depending on epsilon. This is an elementary derivative-of-powers argument related to Wintner's and Popa's classical power/commutator arguments; no novelty claim for (1).

Suppose r>0 and constants A,B>0, p>=0 satisfy A(j+1)^p r^j <= a_j <= B(j+1)^p r^j for all j>=0. Then

    A k <= 2||D|| B r ((k+1)/k)^p + epsilon B^2 k^(p+1).

Indeed the main lower term is A k^(p+1) r^(k-1); each of the k error terms is at most B^2 k^(2p) r^(k-1), since both j+1 and k-j are <=k. If p=0 and epsilon<A/B^2, letting k tend to infinity is impossible. If p>0, for sufficiently small epsilon take k=floor((A/(2B^2 epsilon))^(1/p)), so epsilon B^2 k^p<=A/2 and k>=half of the unrounded quantity. Using (k+1)/k<=2,

    P >= (A/(4 B 2^p)) (||X||/r) k = Omega(epsilon^(-1/p)).              (2)

Constants depend on the fixed power profile. No uniform conclusion for coefficient families whose profile constants vary with epsilon follows automatically.

## 2. Homogeneous finite-state coupling

Let S_1,...,S_m be isometries with S_i^* S_j = delta_ij I on any nonzero Hilbert space; completeness is not needed. Let A_i be complex d-by-d matrices and X=sum_i A_i tensor S_i on C^d tensor H. This covers fixed-length creation words, and prefix-free creation words of differing lengths, whenever they form such an orthogonal isometry family. Set Phi(G)=sum_i A_i^* G A_i, a completely positive map on M_d.

For words w of length k in the isometry alphabet, products S_w are again mutually orthogonal isometries. Expansion gives

    (X^k)^* X^k = Phi^k(I_d) tensor I_H,
    ||X^k||^2 = ||Phi^k(I_d)|| = ||Phi^k||.                             (3)

The last norm identity follows from positivity (Russo-Dye); alternatively for this completely positive map apply positivity to the block matrix [[I,Z],[Z*,I]] for ||Z||<=1 and bound its off-diagonal block after applying Phi^k. Equality is attained at I. This works in every representation; no finite-dimensional surrogate for X is used.

If rho(Phi)=0 then Phi is nilpotent, hence X is nilpotent by (3), and (1) gives a positive error floor (X=0 directly gives epsilon=1). Otherwise let h be the maximal Jordan-block size among eigenvalues of modulus rho(Phi). Standard finite-dimensional Jordan power bounds give constants c,C>0 such that

    c(k+1)^(h-1) rho(Phi)^k <= ||Phi^k|| <= C(k+1)^(h-1) rho(Phi)^k.

For the lower bound use the top-right entry in one maximal Jordan block, binomial(k,h-1) times lambda^(k-h+1), and norm equivalence under the fixed similarity; finitely many small k are absorbed into c. Smaller spectral-radius blocks are exponentially subordinate, and all maximal-radius blocks have degree <=h-1. Thus (1)-(3) apply with p=(h-1)/2 and r=sqrt(rho(Phi))=r(X). For h=1 there is a positive error floor; for h>1 the cost of this fixed X is Omega(epsilon^(-2/(h-1))). In particular no fixed homogeneous finite-state coupling of this type achieves any polylogarithmic cost. For d fixed but A_i varying, or d growing, constants are not uniform; the finite power profile (1) remains the applicable exact test. Mixed creation and annihilation terms, non-prefix-free variable-length words and general operators are not covered by (3).

Example: A_1=I_2 and A_2=E_12. Then Phi^k(I)=diag(1,k+1), since Phi(G)=G+E_21 G E_12. Hence a_k=sqrt(k+1), r=1. For 0<epsilon<=1/4 take k=floor(1/(4epsilon^2)). Every term a_j a_(k-1-j) is <=k (for k>=1, by AM-GM). The error in (1) is <=epsilon k^2, whereas the main term is k sqrt(k). Since epsilon sqrt(k)<=1/2, (1) implies P>=k/4>=1/(32epsilon^2). This exhibits a nontrivial Jordan-growth case, not a universal bound or a claim that the lower bound is attained.

## 3. Approximate positive-definite metric screen, including varying coefficients

Let G>0 on C^d, kappa=sqrt(||G||||G^-1||), r>0 and 0<=delta<1, and suppose

    (1-delta)r^2 G <= Phi(G) <= (1+delta)r^2 G.

Set T=G^(1/2) tensor I, Y=T X T^-1, D'=T D T^-1. Orthogonality gives (1-delta)r^2 I <= Y*Y <= (1+delta)r^2 I. The polar isometry V=Y(Y*Y)^(-1/2) is defined on the whole space, and ||Y-rV||<=r delta (since both |sqrt(1+delta)-1| and |sqrt(1-delta)-1| are <=delta). An isometry has ||V^k||=1, so (1) for rV proves ||[D',rV]-I||>=1, for every D'. Therefore

    1 <= kappa epsilon + 2 kappa ||D|| r delta
      <= kappa (epsilon + 2P delta/sqrt(1-delta)).                       (4)

For the last inequality use ||Y^j||>=r^j(1-delta)^(j/2) and ||X^j||>=||Y^j||/kappa; take j-th roots to infer ||X||>=r sqrt(1-delta). At delta=0, error>=1/kappa regardless of D. For varying designs P=O(n), epsilon exponentially small in n, any polynomially conditioned exact metric excludes the design; more generally if kappa epsilon and kappa n delta tend to zero, (4) rules it out. This is a checkable finite-matrix LMI screen with a rigorous operator transfer, not an SDP feasibility or infeasibility assertion about an untested design.

## 4. Reproducibility and next obligation

Run node check.js (standard JavaScript BigInt, no dependencies). It enumerates independent word products and compares their Gram sum with the positive-map recurrence, checks quadratic forms and the correctly ordered Leibniz identity, and includes wrong-adjoint, wrong-order and false-metric controls. The explicit linear Gram-growth example is checked through k=256. These finite tests check supporting identities, not the infinite-dimensional theorem or a native validation receipt.

The public catalogue on 15 December still lists Sparks's historical 2*; Roehrig's PR #803 (14 December 2026) claims exponent 1 using a family with exponent 1+2/K, leaving the exact O(log(1/epsilon)) endpoint open. No new upper bound is established here. Next: use (1) and (4) as cheap screens for genuinely mixed-grade Cuntz couplings or growing-state geometries, with no assumption of fixed power-profile constants. Require an all-column commutator and norm budget before treating any such design as a witness. Do not duplicate the independently reserved projection-shift lane.

References: T. Tao, Commutators close to the identity, J. Operator Theory 82 (2019), 369-382, https://arxiv.org/abs/1805.11131; S. Popa, On commutators in properly infinite W*-algebras (1982), cited therein; Russo-Dye positive-map norm identity, e.g. J. Tropp, Matrix Analysis lecture notes, §12.6, https://tropp.caltech.edu/notes/Tro22-Matrix-Analysis-LN.pdf; public comparator https://teorth.github.io/optimizationproblems/constants/85a.html and https://github.com/teorth/optimizationproblems/pull/803. No literature priority claim for this synthesis.
