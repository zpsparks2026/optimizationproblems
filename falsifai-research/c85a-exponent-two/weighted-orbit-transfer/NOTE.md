# Weighted orbit duals and representation transfer for distributed feedback

Zach Sparks, falsIF.ai; derivation and exact finite regressions by GPT-6.2, 2026-12-16. Amendment C scoped analytical research note; not a new catalogue exponent, independent review, full native execution, kernel certification or Governor release. Inherits the [graded finite dual](https://github.com/zpsparks2026/optimizationproblems/tree/c681f66589500c45deb40bd0aa6efac436fd67ba/falsifai-research/c85a-exponent-two/graded-feedback) and [trace projection](https://github.com/zpsparks2026/optimizationproblems/tree/dfbfa2c5be7b4910b9022b82f668bb2ce99f77c5/falsifai-research/c85a-exponent-two/full-trace-projection). Classical trace duality; no novelty claim.

Let n>=3, V e_j=a_j e_1 U_j+s_j e_(j+1) for j<n, V e_n=0, with scalar nonnegative a_j,s_j, a_j²+s_j²=1 and orthogonal isometries U_j. Let F denote this same V on full word Fock space, with root o=(1,empty). Write a_min=min a_j, b_j²=1-product_(i=j)^(n-1)s_i². The vertices (j,w) have grade j-1+sum of letters in w. The two children of a nonterminal vertex are (1,jw) and (j+1,w); they have unique parent. The norm of V is 1.

## 1. Exact universal transfer of finite Fock trace duals

For ANY finite matrix A supported on the Fock grades 0,...,m, with complex entries (no positivity or diagonal restriction), there exists a finite-rank copy A' of A in every orthogonal-isometry representation, with Tr A'=Tr A, ||A'||_1=||A||_1 and

||[V,A']||_1 = Tr sqrt(C C* + a_min² |A o><A o|),   C=[F,A].       (1)

Here the right side is on the grades 0,...,m+1. In particular, for grade-block-diagonal A,
||[V,A']||_1 = ||[F,A]||_1 + a_min |A_oo|.                       (2)

Proof: choose a letter l minimizing a_l and a different letter k (n>=3). Set N=m+1, take a unit h and marker vector v=U_l U_k^(N+1) h. Embed grades <=N by J(j,w)=e_j U_w v. Words have length <=N. If w' is a strict extension w z, comparison after cancelling w is of marker l k^(N+1) with z l k^(N+1), which disagree at position |z|+1 (k versus l); incomparable words are orthogonal immediately. Thus J is isometric. V Jx=J F x for support grades <=m, and V* Jx=J F* x on these grades except at o. The missing root parent is g=e_l U_k^(N+1)h, a unit vector orthogonal to all embedded grades: in state l, a word w appended to the marker has letter l at position |w|+1<=N+1, whereas g has k. Hence V* Jx=J F*x + a_min g <o,x> there. Extend A by zero and take A'=J A J*. Exact expansion yields [V,A']=J C J* - a_min |J A o><g|. The initial spaces of the two summands are orthogonal, so the product with its adjoint equals J(CC*+a_min²|Ao><Ao|)J*. This proves (1); when A is grade diagonal, C raises grade and Ao is a scalar multiple of the grade-zero root, so the final spaces are also orthogonal, proving (2). No assumption that the isometries exhaust H.

For ||D||<=P, ||[D,V]-I||<=eps, trace cyclicity gives the universal necessary inequality
Re Tr A <= eps ||A||_1 + P (||[F,A]||_1+a_min |A_oo|)           (3)
for every grade-block-diagonal finite A, with (1) available for general A. The grade-diagonal restriction loses no Fock dual strength: average A under e^(it grade) conjugation; trace is unchanged, nuclear norm does not increase, and the Fock commutator transforms with a unimodular factor, so its nuclear norm also does not increase. Finite-support A suffice by trace-norm approximation with finite-grade projections. The Fock fixed-budget minimum residual e_F(P)=inf_{||D||<=P}||[D,F]-I|| equals the supremum of Re Tr A - P||[F,A]||_1 over trace-class A of nuclear norm <=1: the norm ball of D is ultraweakly compact, its commutator image is ultraweakly compact and convex, and separation from I plus the closed residual ball uses the trace-class predual. The equality also follows from the previously established finite-horizon dual and compactness. Consequently in any representation
||[D,V]-I|| >= e_F(P)-a_min P.                                  (4)
For the fast profile a_(n-1)<=4^(-(n-1)), at P<=Cn this additive loss is o(2^-n). This means ANY finite Fock dual obstruction with a verified separation margin transfers uniformly, not only the special positive projections from the previous note. A feasible finite Fock truncation alone is still not a universal witness. No new Fock dual numerical optimum is claimed.

## 2. Exact weighted single-orbit trace formula

Work in Fock space. Start from any vertex f of state j<n; assume all a_i>0 and s_i>0. Write q_k=||F^k f||>0, u_k=F^k f/q_k and w_k=q_(k+1)/q_k. They occupy different grades, hence are orthonormal. Since F is a partial isometry and u_(k+1) belongs to its final space, ||F* u_(k+1)||=1 and <u_k,F* u_(k+1)>=w_k. Thus F* u_(k+1)=w_k u_k+g_k with g_k perpendicular to u_k and ||g_k||²=1-w_k².

For any finite sequence of real nonnegative weights alpha_0,...,alpha_L, set alpha_(L+1)=0, A=sum alpha_k |u_k><u_k|. By expanding rank-one terms, grade by grade the commutator is a rank-one row with final vector u_(k+1) and initial vector w_k(alpha_k-alpha_(k+1))u_k-alpha_(k+1)g_k, plus the incoming row -alpha_0 |u_0><F* f|. Different rows have orthogonal grade domains and ranges. Therefore
||[F,A]||_1 = alpha_0 ||F*f|| + sum_(k=0)^L d_k,
d_k = sqrt(w_k²(alpha_k-alpha_(k+1))²+(1-w_k²)alpha_(k+1)²).      (5)
For a terminal vertex state n only alpha_0 is present, and the norm is alpha_0 s_(n-1). Formula (5) permits arbitrary long nonorthogonal-to-the-rest-of-the-tree chains, with the actual adjoint leakage included. Omitting this leakage gives a false formula.

## 3. Weighted single-orbit duals cannot force superlinear cost for the fast profile

Let S_j(k)=||F^k f||² at state j. First-death time from j is ell=n-j+1. For k<ell, S_j(k)=1; at ell, S_j(ell)=b_j². For root state 1, write p_i=a_i² product_(h<i)s_h², i<n. Unique tree paths yield the renewal identity S_1(k)=sum_(i=1)^(n-1) p_i S_1(k-i) for k>=n. Its nonnegative coefficients and the initial flat segment prove by induction S_1(k+1)>=b_1² S_1(k) for every k. For state j<n and k>=ell, the same first-feedback decomposition with times i-j+1 and weights a_i² product_(h=j)^(i-1)s_h² yields S_j(k+1)>=b_1² S_j(k). Thus root-state w_k>=b_1 at every step. The full operator norm ||F^n||=b_1: F^{*n}F^n is diagonal by disjoint descendants at each starting grade and orthogonality between grades, and S_j(n)<=S_j(ell)=b_j²<=b_1², with equality at j=1. In particular every product of n consecutive w's is at most b_1.

Let B=||[F,A]||_1. From (5), d_k²-(w_k alpha_k-alpha_(k+1))² = 2w_k(1-w_k)alpha_k alpha_(k+1)>=0. Iterating alpha_(k+1)<=w_k alpha_k+d_k and grouping products in blocks of n yields
Tr A=sum alpha_k <= n/(1-b_1) (alpha_0+sum d_k).
For j=1, d_k>=b_1 |alpha_k-alpha_(k+1)|; telescoping to alpha_(L+1)=0 gives B>=b_1 alpha_0. For j>1, ||F*f||=s_(j-1), so B>=s_(j-1) alpha_0. Therefore
Tr A/B <= n/(1-b_1) (1+1/min(b_1,s_1,...,s_(n-1)))             (6)
for nonzero positive orbit duals. Terminal vertices satisfy the same bound directly.

For fast Pythagorean weights t_i=1/(2*4^i), a_i=2t_i/(1+t_i²), s_i=(1-t_i²)/(1+t_i²), b_1>=a_1=16/65, s_i>=63/65 and b_1<=1/sqrt(15)<4/15 (geometric sum of a_i²). Consequently
Tr A/||[F,A]||_1 <= (1215/176)n < 7n.                           (7)
This bounds the strength of EVERY positive single-orbit weighted trace dual, irrespective of chain length or weighting, not a bound on the actual minimum cost. The prior full tree projection gives a lower bound near 6.778n but is not itself a single-orbit certificate. To force superlinear cost one needs multi-orbit interference or genuinely different duals, rather than longer individual weighted orbits. Formula (1) allows any such future certificate to transfer from Fock to arbitrary orthogonal isometries. No exclusion of all linear budgets, no universal upper improvement.

## Reproduction and assurance

Run node check.js. It checks actual sparse noncommutative matrices over F1009 for the marker transfer and rank-one correction for general and grade-diagonal A, checks exact integer survival recurrence and ratios for the rational profile, and checks the weighted quadratic identities and negative controls. These regressions are same-agent finite arithmetic, not independent theorem verification. C030's pinned proof blob a519ff3530de769d84485ccd122347beb81db779 was reread: weighted right inverse and point-source ball, 1040/4096 contraction, last-column cancellation, norm-product estimate and arbitrary-cardinal Hilbert transfer coherent. Catalogue 2* is already listed (PR681 merged Dec 11); Röhrig PR803 remains open as of Dec 16 and claims exponent one, not the exact O(log) endpoint. Targeted Feng commutator PR search found no result (not exhaustive). No new amendment A bound. Claim-specific native admission and actual execution remain pending; preserve C048/C039/C047/C030 source-matched priority.
