# Nonquadratic defect-return spectral criterion

Zach Sparks (falsIF.ai), GPT-6.2 derivation and same-agent exact controls, 20 December 2026 UTC. Amendment C scoped analytical research note, not a new catalogue bound, independent review, full native receipt, kernel certificate or Governor release. No novelty claim: joint spectral radii and equivalent norms are classical (G.-C. Rota and G. Strang, A note on the joint spectral radius, Indag. Math. 63 (1960), 379–381, DOI 10.1016/S1385-7258(60)50046-1; R. Jungers, The Joint Spectral Radius, 2009). This is a return-word reduction for the defect-inclusive search in Tao's commutator geometry, distinct from the sum-of-squares CP reduction in our preceding note at https://github.com/zpsparks2026/optimizationproblems/tree/5afdc25d87bc0919be95ac8ed61c25a915185682/falsifai-research/c85a-exponent-two/defect-return-map/.

## 1. Exact strict joint-radius equivalence
Let H,K be complex Hilbert spaces, B,C in B(H), U:K→H an isometry and V:H→K bounded; F=UV. For any bounded family G of operators on one space write M_j(G)=sup of the norms of all ordered j-factor words (M_0=1), and r(G)=lim M_j^(1/j)=inf M_j^(1/j) by submultiplicativity (zero allowed). If r(G)<theta<1, then M_j<=A theta^j for some finite A>=1: take L with M_L<theta^L and use division with remainder, A=max_{0<=i<L} M_i theta^(-i). This needs no finite-dimensional spectral-radius theorem.

Let G={B,C}, T={B,C,F}. If r(G)<1 define the bounded countable return alphabet
    R={V W U : W any ordered word in B,C, including I}.
Then
    r(T)<1  iff  r(G)<1 and r(R)<1.
In particular the criterion is for strict joint spectral radius, not the stricter sum-of-squares condition r(L)<1 from the previous CP note.

Necessity: r(G)<=r(T). Choose q in (r(T),1) and A with M_j(T)<=A q^j. For k>=1 and base words W_i of total length s,
    (V W_1 U)...(V W_k U)=V W_1 F W_2 ... F W_k U.
Thus the product norm is <=||V|| A q^(s+k-1)<=||V|| A q^(k-1), so r(R)<=q<1. If V=0 the conclusion is immediate.

Sufficiency: choose theta,beta strictly between the respective radii and 1. Set M_j(G)<=A theta^j, M_k(R)<=B0 beta^k with A,B0>=1. Put J=max(1,||V|| A). For any k return factors of total base length s,
    ||product|| <= min(B0 beta^k, J^k theta^s).
For 0<t<1, min(x,y)<=x^(1-t)y^t; choose t sufficiently small that eta=beta^(1-t) J^t<1 (continuity at t=0). Then
    ||product|| <= B0^(1-t) eta^k theta^(t s).
A full word with m>=1 F letters uniquely factors as W_0 U (V W_1 U)...(V W_(m-1) U) V W_m, with outer lengths l0,lm and inner length sum s. Its norm is <= A² ||V|| B0^(1-t) theta^(l0+lm) eta^(m-1) theta^(t s). With gamma=max(theta,eta,theta^t)<1, this is <= A² ||V|| B0^(1-t) gamma^(length-1). Words without F obey the base estimate. Hence r(T)<=gamma<1. Empty middle product at m=1 uses the same bound. This proof is uniform over all words, including the countably many long return operators.

For arbitrary lambda>0 apply this to B/lambda,C/lambda,F/lambda, factoring F/lambda=U(V/lambda). Equivalently r(T)<lambda iff r(G)<lambda and the joint radius of
    R_lambda={lambda^(-(|W|+1)) V W U : W in G*}
is <1. Thus the infimum of the positive lambda satisfying these two strict tests is exactly r(T). At lambda=1 with r(T)=1 no strict certificate is possible.

## 2. Complete finite certificate with a rigorous long-return tail
Fix a base word length L>=1 and a number theta in (0,1) such that M_L(G)<=theta^L; choose A=max_{0<=i<L} M_i(G) theta^(-i). Then every return of length l has norm <= A||V|| theta^l. Let J=max(1,A||V||). Choose N,k>=1. Suppose every ordered k-product of returns whose base lengths are <N has norm <=q0<1, and
    A||V|| theta^N J^(k-1)<1.
Any other k-product contains a return with base length >=N; its norm is at most the left side of the displayed inequality by submultiplicativity. Hence M_k(R)<1 and r(T)<1. This is a finite collection of exact operator-norm inequalities on the actual Hilbert spaces, together with an explicit tail bound. It is NOT a finite-dimensional compression or numerical spectral witness.

Conversely, if r(T)<1 then the base length test exists, and there is k with M_k(R)<1. For those fixed parameters choose N sufficiently large to satisfy the tail inequality. The restricted finite products are then strictly bounded. Thus the certificate is complete for strict joint-radius stability, although its finite operator norm checks may themselves be difficult. In the single-corner n-row commutator template all returns of base length <n-1 vanish, reducing the nonzero list. It is invalid to discard the remaining tail without the bound, or replace products of returns by individual spectral radii.

## 3. Separation from quadratic certificates; rank-one special case
Example B=C=(3/4)I on C², F=(1/8)e_12. F²=0 and F commutes with B,C, so r(T)=3/4. But the CP map A(P)=B*PB+C*PC=(9/8)P has r(A)>1. The preceding CP criterion fails even though the present exact JSR criterion succeeds. The example is abstract, NOT a commutator witness.

For dim K=1, all returns are scalars. The formula specializes to
    r(T)=max(r(G), sup_W |V W U|^(1/(|W|+1))).
Indeed for lambda strictly larger than that maximum all normalized returns have absolute value at most maximum/lambda<1. Conversely lambda>r(T) bounds each normalized return strictly below one. Take infima. The formula is not justified for arbitrary K by replacing the absolute value with ordinary spectral radius: e_12 and e_21 are individually nilpotent but their product has radius one. They can occur as returns by taking H=K⊕K, B,C strictly lower-block matrices with lower-left blocks e_12,e_21, F the upper-right identity. The base has radius zero, while the return family has joint radius one. A delayed-return control is the n-row scalar shift B=bJ and F=f e_(1,n); the first nonzero return occurs at n-1. For positive b,f, r(T)=(f b^(n-1))^(1/n). Indeed every nonzero word of length n follows a single complete cycle and has induced infinity norm f b^(n-1), and repeating the cycle gives the matching lower bound. The nilpotent base alone cannot certify stability.

## 4. Application and limits
For C030 take B=D/a,C=X/b,F=([D,X]-I)/e with a,b,e positive. If the two strict joint radii are certified at ab=O(n), e<=exp(-c n), the earlier defect-spacing Hilbert-Gram similarity transfer gives the exact logarithmic endpoint with bounded multiplicative overhead. The nonquadratic certificate avoids requiring CP stability at the original scales; it does not assert the scales are achievable. The C030 mixed spectral-word obstruction in the preceding defect-joint-radius note still forces a >= (n prod c_i/e)^(1/(n-1))/delta in the concrete gauge realization (strict > if the radius is strictly <1). Thus at a*b=O(n) in that realization b must be O(1/n) for fixed exponential residual rate, and a complementary X estimate is still absent. The prior attempt to isolate the lowest linear coefficient of X by gauge grading is not accepted: nonlinear corrections and outer shift paths can contribute to the same coefficient. Do not infer a lower product gate from that attempt.

The current exact C030 proof at https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md (blob a519ff3530de769d84485ccd122347beb81db779) was reread: row-dependent weighted lift bound, special source invariant ball, nonlinear Lipschitz 1040/4096, and all-column norm/residual transfer are consistent. The catalogue still lists 2*, PR681 merged December 11, 2026; Röhrig's PR803 (December 14 preprint) claims exact exponent one via fixed-K bounds 1+2/K, not exact O(log). No new A-eligible competitive universal improvement. C100 source report records local compilation of three targets, not independent full native certification or the exact C039 public quantitative constants. Primary assurance remains C100/C039 five targets and C048 strict controls with independent source-specific admission, qualified measured host and included allowance. No new dispatch or receipt.

Run node check.js. Exact integer/rational controls cover word factorization, delayed return cycles, positive and negative stability cases, and examples separating the CP and JSR tests. Finite matrix tests use an induced infinity norm (equivalent to the Euclidean norm in finite dimensions); they are abstract controls only. No external source code redistributed or claimed as ours. The universal result follows from the proof above; no formal kernel, independent replay, or actual native validation asserted.
