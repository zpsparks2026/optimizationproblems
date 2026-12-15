# Transfer-invariant obstructions for fixed companion redesigns

Zach Sparks (falsIF.ai), with GPT-6.2, 15 December 2026. Scoped amendment-C research note, not a new catalogue bound or an independently/native-certified result. Uses the preceding [arbitrary-D obstruction](https://github.com/zpsparks2026/optimizationproblems/blob/d739dedf7e21e32465c051afb16f8514c6760e05/falsifai-research/c85a-exponent-two/arbitrary-D/NOTE.md), conditional on that note's inherited exterior-analytic argument. The transfer lemmas below are independent of the companion formula. Standard background: Arveson extension, Stinespring dilation and the multiplicative domain theorem. See e.g. https://openmaths.org/courses/OA-APPROX/completely-positive-finite-models.html for Arveson extension. No third-party code or data reproduced.

## 1. Exact C*-quotient monotonicity for fixed X

For any nonzero bounded operator A on a nonzero complex Hilbert space define
    k_A(e) = inf { ||D|| ||A|| : ||[D,A]-I|| <= e },
with empty infimum +infinity. If B is another nonzero operator and there is a unital *-homomorphism pi:C*(I,A)->B(H_B) with pi(A)=B, then k_B(e)<=k_A(e) for every e>=0. In particular this holds if ||p(B,B*)||<=||p(A,A*)|| for every noncommutative *-polynomial p (including constants).

Proof: polynomial domination defines a well-defined contractive unital *-hom on the polynomial algebra, extending by completion. By Arveson extension pi extends to a unital completely positive map Phi:B(H_A)->B(H_B). Because Phi agrees with a *-hom on C*(I,A), A and A* lie in its multiplicative domain: Phi(DA)=Phi(D)B and Phi(AD)=B Phi(D). This follows directly from Stinespring Phi(T)=V* rho(T)V, V isometric, and the zero Schwarz defects for A and A*. Therefore [Phi(D),B]-I=Phi([D,A]-I), so the residual does not increase. Also ||Phi(D)||<=||D|| and ||B||<=||A||. Taking infima proves the assertion. No normality of the extension or separability is needed.

Consequences: an arbitrary direct sum retaining B as a reducing summand cannot improve its fixed-operator cost. Infinite amplification B⊗I on H_B⊗ell² has exactly the same k_B (both inequalities via compression and amplification). More strongly, if A=B⊗I+K with arbitrary compact K, then k_B(e)<=k_A(e) even when ||K|| is arbitrarily large: the Calkin quotient restricted to the amplified C*-algebra is isometric. Indeed each amplified T has essential norm ||T||, since on orthogonal copies of a unit input vector compact operators tend to zero; approximate the norm of T by such vectors. Hence q(A)=q(B⊗I) generates an isomorphic copy of C*(I,B), and its inverse composed with q gives pi. One can equally use direct compression along escaping orthogonal copies: for any D the copy compressions have bounded norm and the compact cross errors vanish; a WOT subnet gives a limiting D_B with residual at most e. This is a genuine large-displacement obstruction, not an o(1/n) perturbation assertion.

## 2. Quantitative approximate multiplicative-domain transfer

Let Phi:B(H_A)->B(H_B) be UCP, C=Phi(A), B arbitrary target, delta=||B-C||. Define
    d_plus = ||Phi(A*A)-C*C||^(1/2),
    d_minus = ||Phi(AA*)-CC*||^(1/2).
Then for every D with eta=||[D,A]-I||,
    ||[Phi(D),B]-I|| <= eta + ||D||(d_plus+d_minus+2 delta).
Proof: write Phi(T)=V* rho(T)V and P=VV*. The two ordered multiplicativity errors are V*rho(D)(I-P)rho(A)V and V*rho(A)(I-P)rho(D)V. The norm of (I-P)rho(A)V is exactly d_plus, and that of V*rho(A)(I-P) is d_minus, by multiplying by the adjoint. Contractivity gives the two bounds; replacing C with B costs at most 2||D||delta. Both defects are necessary in general: in a block compression onto the first summand, the exact difference is D01 A10 - A01 D10. In particular triangularity on only one side does not imply multiplicativity.

Apply to the preceding fixed-companion B_n with ||B_n|| bounded below and above and compact q_n interval as in the prior note. If A_n has a candidate D_n with ||D_n||||A_n||=O(n), eta_n->0, and some UCP Phi_n has d_plus+d_minus+2delta=o(1/n), then ||A_n||>=||Phi_n(A_n)||>=||B_n||-delta is bounded below. Thus ||D_n||=O(n) and the transferred commutator on B_n has error ->0 and cost O(n), contradicting the inherited arbitrary-D obstruction. Exact quotient maps require no asymptotic estimates. In particular all compact modifications of infinite amplifications, direct sums retaining a forbidden summand, and redesigns retaining the old representation as a C*-quotient fail, regardless of the displacement norm.

## 3. Exact rational and bounded analytic changes of variable

Let B be an operator, Q=cB+dI invertible, A=(aB+bI)Q^{-1}, with scalar ad-bc !=0. Put P=aI-cA. Then PQ=(ad-bc)I and
    [D,A] Q = P [D,B].
The equality follows from AQ=aB+bI and the derivation rule. As P,Q commute with B, the actual operator D_B=P D Q^{-1} obeys
    [D_B,B]=[D,A]
exactly, without any commuting hypothesis on D. Hence its norm-product is at most ||P|| ||Q^{-1}|| (||B||/||A||) times the original cost, provided A!=0. If this factor is uniformly bounded, a Möbius redesign cannot evade the fixed-B obstruction. For example A=B(I+cB)^{-1}, with fixed c and uniformly bounded inverse, yields D_B=(I+cB)^{-1}D(I+cB)^{-1}; the factor is bounded since ||B||/||A||<=||I+cB||. Large norm displacement is not sufficient.

More generally suppose B=g(A)=sum_{k>=0} a_k A^k with scalar coefficients, ||A||<=R, R>0, and L=sum_{k>=1} k |a_k| R^(k-1)<infinity. If g'(A) is invertible, let E=[D,A]-I and
    W=sum_{k>=1} a_k sum_{j=0}^{k-1} A^j E A^(k-1-j).
Absolute norm convergence and the derivation rule imply [D,g(A)]=g'(A)+W, ||W||<=L||E||. As g'(A)^{-1} commutes with B,
    [g'(A)^{-1}D,B]-I=g'(A)^{-1}W.
Thus whenever L, ||g'(A)^{-1}|| and ||B||/||A|| are uniformly bounded, such an analytic reparametrization cannot give a bounded-linear-cost vanishing-error redesign of the forbidden companion. The coefficient hypotheses are explicit; arbitrary nonlinear changes, unbounded inverse derivative, and non-analytic changes are NOT excluded.

## 4. Reproduction and scope

Run node check.js. Deterministic prime-field matrix tests check the block compression and Gram identities, Möbius formula, and ordered polynomial derivative/residual identity, with deliberately incorrect multiplication orders and dropped leakage controls. These are exact algebra checks, not a finite-dimensional witness to an infinite-dimensional small commutator, not positivity tests over a finite field, and not native/kernel certification. The UCP and analytic arguments above are conventional proofs; their application to the particular companion remains conditional on the inherited obstruction. No novelty claim: standard operator-algebra tools applied to this construction.

Publication-first audit: C030's original weighted contraction, point-source invariant ball, and norm transfer were read at 8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9, no new gap located; already listed 2*. Catalogue as of Dec 15 lists 1 lower, 4 unstarred upper, 3* and 2*. PR803 remains open for exponent one, explicitly not the O(log) endpoint; targeted Feng commutator PR query returned no result (not exhaustive). No new A-eligible competitive exponent. Preserve independent projection-shift work, C048/C039/C047 native priorities. Next pursue a changed X with neither a bounded analytic inverse transfer nor a near-reducing copy of the old companion. Do not merely amplify, compactly perturb, or analytically reparametrize it. No spend, protected-branch changes, or new Governor decision.
