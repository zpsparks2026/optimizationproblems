# Uniform bounded-state obstruction via multivalent growth

Zach Sparks (falsIF.ai), 15 December 2026 (Central); developed with GPT-6.2. Amendment C scoped analytical note, not a new catalogue bound, independent review, native execution, Lean certification or Governor release. This strengthens NOTE.md at pinned commit 249c06e8fd38be7a7592f2f9fe108a9e5a033014. Unlike that fixed-X result, the constants below are uniform over varying coefficients, overlaps and representations for fixed matrix dimension. No novelty claim.

## Theorem

For each integer d>=1, there exist constants c_d>0, epsilon_d>0 and an explicit positive exponent

  a_d=1/(9*6^(d*d)+2)

such that the following holds. On any nonzero complex Hilbert space E let U,V be isometries with V*U=gamma I, |gamma|<1; let A,B in M_d(C) be arbitrary. Put X=A tensor U+B tensor V*. For every bounded D with ||[D,X]-I||<=epsilon, 0<epsilon<epsilon_d, we have

  ||D||||X|| >= c_d epsilon^(-a_d).

In particular, a uniformly bounded finite matrix dimension in this mixed scalar-overlap class is incompatible with polylogarithmic cost even if A,B,U,V and gamma change with epsilon. The strict overlap hypothesis is pointwise; no separation of |gamma| from 1 is required. There is no assertion at |gamma|=1 or when d grows. This is not a universal lower bound for C85.

## 1. Coefficient normalization

Use the two states constructed in NOTE.md, section 1. In their GNS representations, V*xi=0, U^k xi orthonormal, and U*eta=0, V^k eta orthonormal, respectively. Applying X to v tensor xi extracts A v in the U xi coordinate. Applying X* to v tensor eta extracts B* v in the V eta coordinate. Thus max(||A||,||B||)<=||X||, uniformly even as |gamma| approaches 1. For epsilon<1 necessarily X!=0. Rescale X to norm 1 and D by the reciprocal compensating factor, keeping commutator and product unchanged. Now ||A||,||B||<=1 and the spectral radius r of X lies in [0,1].

## 2. Bounded algebraic valency on the whole exterior disk

Use w=1/z and set H(w)=H(z) of NOTE.md, with H(0)=0. It is holomorphic for |w|<1/r (entire if r=0), and satisfies

  H=wI+gamma w B H A H.

Moreover r(HA),r(BH)<1 for every nonzero w in this disk, by the coefficient extraction and Bessel argument in NOTE.md, and also at w=0. For unit complex lambda, mu, define matrix functions

  K_lambda=(I-lambda HA)^(-1),   J_mu=(I-mu BH)^(-1).

They are holomorphic on the same disk. The algebraic systems for (H,K_lambda) and (H,J_mu), each in 2d^2 scalar complex unknowns plus w, have d^2 equations of degree at most 3 for H and d^2 of degree at most 2 for the inverse, respectively. For example (I-lambda HA)K_lambda=I. At w=0 the point (0,I) is nonsingular with respect to the matrix unknowns: the Jacobian is block triangular with identity diagonal blocks. The analytic germ is therefore in a unique one-dimensional irreducible algebraic component through this point. By the analytic identity theorem the entire graph on the connected disk lies in this same component.

The affine Bezout degree bound gives degree at most p=3^(d^2)2^(d^2)=6^(d^2) for this component (use the sum of degrees of all irreducible components, bounded by the product of the defining degrees). Each nonconstant scalar coordinate f of H,K_lambda,J_mu is consequently at most p-valent: intersect the component with the hyperplane f=c; because f is nonconstant on the component, this is a finite intersection of cardinality at most p. If valency is counted with multiplicity, perturb c to nearby generic values and apply local Rouche on disjoint disks about the original roots. Constant coordinates are handled separately. This degree argument is independent of lambda,mu,A,B,gamma and of the Hilbert space. It does not assume the absence of other unstable components.

References: standard affine Bezout inequality for degree (e.g. Heintz, Definability and fast quantifier elimination in algebraically closed fields, Theoretical Computer Science 24, 1983); also the degree formulation in https://citeseerx.ist.psu.edu/document?doi=f3015ae0cbf3e6fbc22f9bdb9c10639a8a02055f . No source data redistributed.

## 3. Uniform growth even when the spectral radius moves

The Biernacki multivalent coefficient theorem (1936; reproduced as Theorem 2.2 in O. Friedland and Y. Yomdin, (s,p)-Valent Functions, arXiv:1503.00325, https://arxiv.org/abs/1503.00325) implies that if f is at most p-valent and holomorphic on the unit disk, then for 0<beta<alpha<1,

  max_|u|<=alpha |f(u)| <= C_p beta^(-p) (1-alpha)^(-(2p+1)) max_|u|<=beta |f(u)|.

For clarity, this follows by applying the theorem to f-f(0), bounding the first p Taylor coefficients by the inner-circle Cauchy estimate, and summing the bound proportional to k^(2p) alpha^k, which is at most (2p)!/(1-alpha)^(2p+1). Include the constant coefficient and first p terms by increasing C_p. The same displayed inequality holds for constant f after increasing C_p to at least 1.

From the resolvent slice formula in NOTE.md, ||H(w)||<=|w|/(1-|w|) for |w|<1 (using ||X||=1), so for |w|<=1/4 we have ||H||<=1/3 and ||K_lambda||,||J_mu||<=3/2. Every coordinate is bounded by 3/2 there.

Fix any 0<t<=1, set R=1/(r+t/2), and consider any z with |z|=r+t. The disk |w|<R lies strictly inside |w|<1/r, even if r=0. Under rescaling w=Ru use

  alpha=(r+t/2)/(r+t),   beta=(r+t/2)/4.

Here 1/2<=alpha<1, 0<beta<=3/8<alpha, beta R=1/4, beta>=t/8, and 1-alpha=t/(2(r+t))>=t/4. Applying the growth bound to the rescaled coordinates gives

  |f(1/z)| <= C'_p t^(-(3p+1)).

It holds uniformly over all unit lambda,mu and all parameters. Passing from individual entries to matrix norms costs at most d. No continuity of spectral radius as parameters vary has been assumed.

## 4. Actual infinite-dimensional inverse

For stable finite matrix T and isometry U, its matrix-valued power series gives

  ||(I-T tensor U)^(-1)|| <= max_|lambda|=1 ||(I-lambda T)^(-1)||.

Indeed an isometry has a unitary extension on a larger Hilbert space, and the compressed powers agree; apply the spectral theorem to that unitary and use summability of ||T^k||. The same inequality for V* follows by taking adjoints and using an isometric extension of V. Thus the stable factorization in NOTE.md yields, for all |z|=r+t,

  ||(zI-X)^(-1)|| <= ||H|| max_|lambda|=1||K_lambda|| max_|mu|=1||J_mu||
                   <= C_d t^(-P_d),     P_d=9p+3.

The constant depends only on d. This use of matrix-valued dilation is important; replacing it by a geometric series in ||HA|| is invalid when the spectral radius is below 1 but its norm exceeds 1.

Choose a maximal-modulus spectral point z0 and the corresponding outward ray, including r=0. Apply the reciprocal-resolvent differential inequality of NOTE.md with t0=1 and this uniform C_d,P_d. For small enough epsilon depending only on d, evaluating at min(1/2,1/(2||D||)) forces 2||D|| >= (2C_d epsilon)^(-1/(P_d-1)). Undo normalization to get the theorem with a_d=1/(P_d-1). No polylogarithmic-cost sequence exists in this class with a bounded d; if d ranges over finitely many dimensions take the weakest exponent and smallest applicable constants.

## 5. Evidence and remaining scope

The accompanying uniform_check.js reproduces ordered inverse-series algebra independently of the direct geometric expansion and tests exact rational inequalities used in the disk rescaling. The preceding check.js separately compares the full mixed normal-ordering factorization against direct operator-symbol powers. Finite tests do not prove Bezout, Biernacki, GNS, unitary dilation or the universal inequalities; those are the analytical dependencies spelled out above. Independent review and native source-specific admission/execution remain pending.

Next: investigate growing matrix dimension (the current exponent deteriorates exponentially in d^2), operator-valued overlap, or a geometry with more than two mixed terms. This result eliminates fixed-size mixed scalar-overlap matrices with arbitrary varying coefficients; do not repeat those searches. It provides no improved universal upper bound and does not resolve the exact logarithmic endpoint.
