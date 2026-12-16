# Full selfadjoint trace-dual cap and explicit terminal-column witness for distributed feedback

Zach Sparks, falsIF.ai. Derivation and exact finite algebra regressions generated with GPT-6.2, 2026-12-16. Owner amendment C scoped analytical note; not a new catalogue bound or full native/kernel/independent certification. Uses the distributed-feedback operator and ordinary trace duality from the previous [graded feedback](https://github.com/zpsparks2026/optimizationproblems/tree/c681f66589500c45deb40bd0aa6efac436fd67ba/falsifai-research/c85a-exponent-two/graded-feedback) and [sibling locality](https://github.com/zpsparks2026/optimizationproblems/tree/82fa87df9e06e39f107fd2f12eb5282be1e381d3/falsifai-research/c85a-exponent-two/sibling-dual-locality) notes. No novelty claim.

## 1. Model and theorem

Let H0 be any complex Hilbert space carrying n-1 mutually orthogonal isometries U_j, n>=3, with no completeness assumption. Work on H0^n. F has block entries F_(1,j)=a_j U_j and F_(j+1,j)=s_j I for 1<=j<n, zero last column. Here q_j=2*4^j, a_j=2q_j/(q_j^2+1), s_j=(q_j^2-1)/(q_j^2+1). Let Q=P_n, P=I-Q, R=FF*, where P_j projects onto block j. F*F=P, so F is a norm-one partial isometry. For these weights,
sum a_j <=1/3, sum a_j^2<=1/15, s_j>=63/65,
p=product s_j >=sqrt(14/15)>24/25.
The product estimate follows from product(1-x_j)>=1-sum x_j for x_j in [0,1].

For every complex trace-class A on H0^n put B=||[F,A]||_1 and T=||QAP||_1. We prove
|Tr A| <=110 n B+44 n max(T-B,0).                         (1)
Moreover
|Tr A| <=110 n B+44 n max(||Q A R P||_1-B,0)+a_(n-1)||A||_1. (2)

Consequently EVERY selfadjoint trace-class A, with arbitrary ancestral width and arbitrary off-grade entries, satisfies
|Tr A| <=110 n ||[F,A]||_1.                               (3)
In particular there is D on H0^n, ||D||<=110n, with Re([D,F])=I exactly. This is the full Hermitian part, not the full commutator.

## 2. Uniform band control; no locality assumption

Write C=[F,A]. For i,j<n,
s_i A_ij = C_(i+1,j)+s_j A_(i+1,j+1)+a_j A_(i+1,1) U_j.  (4)
Since C Q=F A Q and F*F=P, ||P A Q||_1<=B. The opposite terminal row has trace norm T, not controlled by B for arbitrary A.

Let L=max(T,B), M1=max_(i>1)||A_(i,1)||_1. Iterate (4) along any fixed offdiagonal band until one index is n. Every coefficient multiplying a terminal block, C block, or feedback term after factoring out its a_j is <=1/p: it is a product of some s_j divided by a consecutive subproduct of the s_i. The sum of trace norms of the C blocks on one band is <=B, since their row and column supports are disjoint (test against the direct sum of their individual trace-norm polar duals, which has norm <=1). The terminal block norm is <=L. For first-column bands this gives p M1<=L+B+M1/3, including the endpoint i=n. For any other offdiagonal band the same unrolling gives
||A_ij||_1 <= (L+B+M1/3)/p <= M,
M=(75/47)(L+B), i!=j,
because p-1/3>=47/75.

Along the main diagonal, (4) gives
sum_(j=1)^(n-1)||A_jj-A_(j+1,j+1)||_1
 <= (65/63)(B+M/3)=V.                                   (5)
Here the C terms again have disjoint row and column supports; the sum of the a_j is <=1/3. Thus ||A_jj-A_11||_1<=V simultaneously.

For l=1,2 the top row of C gives
a_l[U_l,A_11]=C_(1,l)-sum_(i!=l,i<n) a_i U_i A_il+s_l A_(1,l+1)-a_l U_l(A_ll-A_11).
Therefore ||[U_l,A_11]||_1 <= (B+4M/3)/a_l+||A_ll-A_11||_1. For any trace-class W and two orthogonal isometries, ||W||_1<=||[U_1,W]||_1+||[U_2,W]||_1: put R_l=U_l U_l*, note R_l[U_l,W]U_l*=U_l W U_l*-R_l W R_l, sum the two separate norm inequalities and use sum ||R_l W R_l||_1<=||W||_1. This works for nonselfadjoint W and nonexhaustive ranges. Since a_1=16/65, a_2=64/1025,
||A_11||_1 <= (1285/64)(B+4M/3)+V.
By (5),
|Tr A|/n <= (1285/64+130/63) B + (1285/48+130/189) M.
Substitute M=(75/47)(2B+max(T-B,0)). Exact rational comparisons give (1).

For (2), subtract K=Q A(I-R). F K=K F=0, so A'=A-K has unchanged commutator and Q A'P=Q A R P. The trace of K is bounded by a_(n-1)||A||_1, since ||(I-R)Q||^2=||Q(I-R)Q||=a_(n-1)^2 (only the last successor contributes to QRQ). Apply (1) to A'. This removes exactly commuting terminal-to-cokernel pieces without claiming all terminal row leakage is removable.

For A=A*, T=||PAQ||_1<=B, giving (3). The same cap holds for complex duals satisfying T<=B. For any finite or infinite Fock horizon and budget >=110n, a selfadjoint dual cannot separate, even at zero target error. Real weak-star separation of I from the compact convex image {Re([D,F]): ||D||<=110n} would give a selfadjoint trace-class A with Re Tr A>110n||[F,A]||_1, impossible by (3). The support function identity is ordinary trace cyclicity and operator/nuclear duality. This proves the asserted exact Hermitian-part feasibility in full dimension.

Important negative control: in the full Fock tree choose y=e_(n,empty), and x=s_1 f-a_1 g where f,g are the feedback and successor children of the state-1 vertex with word 1 repeated n-2 times. Both children are nonterminal and have the same grade n-1 as y. Then x is unit, F*y need not vanish but F y=0 and F* x=0. The rank-one A=|y><x| commutes with F, T=1, B=0. Thus a blanket extension T<=B to complex A is false even for grade-diagonal A. This particular piece has trace zero and is removed by (2); no general control of the remaining Q A R P term is established.

## 3. Explicit exact nonterminal-column construction

This is a separate witness, not the D from Hermitian-part separation.

Put p_1=1, p_j=product_(h<j)s_h, S=diag(p_j I). G=S^(-1) F S is the companion shift with successor weights 1 and first-row feedback c_j U_j, c_j=a_j p_j, c_n=0. Its similarity condition is <=25/24. Here c_j<=4^(-j), c_1=16/65>1/5 and c_2=4032/66625>1/17. Let V_j denote the embedding into block j. On B(H0) set M(X)=(U_1 X U_1*+U_2 X U_2*)/2, a positive contraction of norm <=1/2 by orthogonality. Z=sum_(h>=0) M^h(I) has ||Z||<=2 and (I-M)Z=I. Choose
b_1=(n/(2c_1)) Z U_1*, b_2=(n/(2c_2)) Z U_2*, b_i=0 (i>=3),
so ||b_1||<=5n, ||b_2||<=17n and sum c_i[b_i,U_i]=nI. Let B0 be the column of the b_i, and define the columns of D0 recursively by
D0 V_1=B0,
D0 V_(j+1)=G D0 V_j+V_j-c_j B0 U_j, 1<=j<n.             (6)
Since G V_j=V_(j+1)+c_j V_1 U_j, this gives [D0,G]V_j=V_j on every nonterminal column.

Write x_l=(D0)_(1,l), y_l=x_l-c_l b_2 U_l (interpret the zero c_n term as zero). The rows i>=2 of (6) give exactly
(D0)_ij = y_(j-i+1)+(i-1)1_(j=i+1)I for j>=i,
(D0)_ij = b_2 1_(i=j+1) for j<i.
The top row j=1 of (6) and the commutator sum give y_2=I-sum c_i[b_i,U_i]=-(n-1)I. Hence (D0)_(n-1,n)=-I and the terminal diagonal of [D0,G] is exactly I. Also y_1=b_1 since U_2*U_1=0.

For 1<=j<n the top row recurrence is exactly
y_(j+1)=sum_(k=1)^j c_k U_k y_(j-k+1)+f_j,
f_j=1_(j=1)I-c_j b_1 U_j+c_1 c_j U_1 b_2 U_j
       +c_(j+1)[U_(j+1),b_2]+1_(j>=3)(j-2)c_(j-1)U_(j-1),
with zero convention for c_n. This identity follows by substituting the explicit lower and upper bands into the top row of (6).

Let Y=sum_(l=1)^n||y_l||. The convolution has sum bound Y/3. The forcing sum is bounded by
1+5n/3+17n/12+17n/6+1/9 = (71/12)n+10/9.
The last term uses sum_(k>=2)(k-1)/4^k=1/9. Thus Y<= (131/8)n+5/3 <=17n for n>=3.
The upper triangular Toeplitz part has norm <=Y by decomposing into shifts; the increasing superdiagonal term has norm <=n, the first lower diagonal <=17n, and the top-row correction has norm <=17n sqrt(sum c_j^2)<5n. Consequently ||D0||<=40n. For D=S D0 S^(-1), ||D||<42n.

We have an explicit bounded D satisfying
([D,F]-I)P=0, Q([D,F]-I)Q=0, ||D||<=42n.                 (7)
This is exact on ALL nonterminal columns and the terminal diagonal, not just the sibling-block projection; the only residual maps Q to P. No bound of order 2^(-n) on its full norm follows.

There is additional tail control. With r=3/2, set Y_r=sum r^(l-1)||y_l||. The weighted convolution has norm coefficient <=sum (r/4)^k=3/5. Weighted forcing sum <=(213/20)n+51/25 (the five terms contribute r, 3n, (51/20)n, (51/10)n, 27/50 respectively). Hence
Y_r <= (313/8)n+51/10 <=41n.
For 2<=i<=n-1 the terminal residual of [D0,G]-I in row i is -y_(n-i+2), including row 2 since x_n=y_n. Thus
||([D0,G]-I)_(i,n)|| <=41n (3/2)^(-(n-i+1)).
The top row is bounded by (123/5)n (3/2)^(-n)+c_(n-1), from the weighted convolution and (D0)_(n-1,n)=-I. Returning to F multiplies each row bound by at most 25/24. The uncontrolled near-terminal upper rows remain the real obstacle. Neither (3) nor (7) authorizes a full witness: they give different D, and their exact requirements cannot hold simultaneously (that would give an exact identity commutator, contradicting Wintner).

## 4. Reproducibility, comparator and next obligation

Run node check.js. Deterministic finite-field arithmetic on noncommuting arbitrary block matrices checks (4), its full band unrolling, (6), the Toeplitz formula, terminal diagonal identity before imposing the infinite-dimensional Cuntz source equation, the weighted coefficient recurrence, and rational constants. The graph control verifies the unit sibling-perpendicular vector and its exact cancellation; it is not a finite-dimensional identity commutator. The first checker attempt had an incorrect cross-multiplied rational comparison for the unweighted series constant; the final checker fixes that arithmetic-test error. Same-agent finite checks do not verify the analytic trace-norm proof independently.

C030 pinned proof blob a519ff3530de769d84485ccd122347beb81db779 was re-read: weighted TL, invariant point-source ball, 1040/4096 contraction, last-column cancellation, norm-product and arbitrary-cardinal transfer coherent. The live catalogue still lists 2*; PR681 merged Dec 11. Roehrig PR803 (Dec 14 preprint and open Dec 16) claims C85=1 via every fixed K, explicitly not uniform O(log). No new amendment A record; a targeted Feng search yielded no same-scope PR (not exhaustive). Claim-specific native admission/execution and independent verification pending. No Governor or kernel release claimed.

Next: use (2) to isolate complex terminal-range row duals, or vary the operator first-column coefficients in (6) to cancel the remaining y_3,y_4,... near-terminal residual at uniform O(n) norm. Full residual, not a fixed set of rows, is required. Keep the separate C048/C039/C047/C030 source-matched certification obligations.
