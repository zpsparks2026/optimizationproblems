# A Gram-matrix exclusion criterion for 18 antipodal pairs in dimension five

**Zach Sparks — falsIF.ai, 10 December 2026.** Research and derivation assisted by GPT-6.2; earlier independent Claude review and simplification of the weighted harmonic slack, and prior GPT cyclic/aggregate/joint-slack derivations, are acknowledged. This is a scoped mathematical research note, not a claim of novelty, an unrestricted kissing-number bound, a catalogue submission, or a peer-reviewed article. Conventional proof below is self-contained; external review, full Lean certification and full native falsIF.ai validation remain pending. Earlier native observations in the campaign covered finite arithmetic only. No Governor release of this theorem is claimed.

## Theorem
Let x_1,...,x_18 and r_0,...,r_4 be unit vectors in R^5 with |x_i·x_k| <= 1/2 for distinct i,k and |x_i·r_j| <= 1/2. No assumption on residual-residual coherence or rank is needed. Set X=[x_i], R=[r_j], G=R^T R, S=RR^T, F=(5/3)XX^T+S, V=R^T X. Let G0 be the regular pentagon Gram matrix with cyclic first row (1,a,b,b,a), a=(sqrt(5)-1)/4, b=-(sqrt(5)+1)/4. Put Q=(2/5)G0, P=I-Q. Since the regular planar pentagon is a tight frame, Q is an orthogonal rank-two projector (also follows directly by multiplying its entries).

Define f(t)=t^4-t²/4, g=-f,
E=2 sum_{j<k} f(G_jk)-5/2, T=tr(PG), U=tr(G²).
For every W>=0 with W²>=U-5, necessarily E>=0 and
 B <= C²/80,
where B=21-(3/5)U-(1218/5)T-48E and C=(174/5)T+(3/5)W.
Consequently any residual Gram matrix with E<0 or with B>C²/80 for such W is impossible in this signed geometry.

## 1. Exact polynomial positivity (no unproved zonal premise)
For a unit vector u in R^5, let A(u)=uu^T-I/5. Then <A(u),A(v)>=(u·v)²-1/5.
For indices i,j,k,l from 1 to 5, define the symmetric tensor
 H(u)_ijkl=u_i u_j u_k u_l -(1/9) sym6(delta_ij u_k u_l)+(1/63) sym3(delta_ij delta_kl).
Here sym6 sums all six choices of an unordered pair of positions for delta; sym3 sums the three pair partitions. Contracting any two indices, the first term gives u_k u_l; the six-term sum gives 9 u_k u_l+delta_kl; the three-term sum gives 7 delta_kl. Thus H is traceless. By symmetry the correction terms in H(v) are orthogonal to H(u). Contracting H(u) against v^tensor4 gives (u·v)^4-(2/3)(u·v)²+1/21. Therefore the degree-two and degree-four kernels k2,k4 just displayed have nonnegative weighted sums for arbitrary real weights (squared tensor norms). This is the required universal polynomial positivity, not a sampled test.

The exact identity f(t)-1/28=(5/12)k2(t)+k4(t) holds. Apply it to the 23 representatives with weights 5/3 on x and 1 on r. Total weight is 35, and sum of squared weights is 55. Diagonal contribution to the f sum is (3/4)*55, and subtracting 35²/28 gives -5/2. Expanding all terms gives
 E=(5/12)||F-7I||_F²+||sum weighted H||_F²+2(5/3)² sum_{i<k}g(x_i·x_k)+(10/3)sum_{i,j}g(V_ji).
All terms on the right are nonnegative by the stated hypotheses. In particular E>=0.

## 2. Quantization and ternary leakage
Let Z be obtained entrywise by replacing V with a nearest member of {0,±1/2}. Set d=||F-7I||_F, e=||V-Z||_F. For u=|v|<=1/4 the squared error u² is at most (16/3)u²(1/4-u²). For 1/4<=u<=1/2, the error (1/2-u)² satisfies the same bound: after factoring 1/2-u, use 1/2-u<=1/4<=(16/3)u²(1/2+u). Hence the preceding weighted identity yields the joint budget
 (5/12)d²+(5/8)e² <= E.

For k in {-1,0,1}^5 and z=k/2, write N=sum k_j², A=sum k_j k_(j+1), D=sum k_j k_(j+2), cyclic indices. Direct multiplication gives
 ||Pz||²=(3N+A+D+sqrt(5)(D-A))/20.
For every nonzero k the ratio ||Pz||²/||z||² is at least 1/20. This is a finite exhaustive exact certificate: the accompanying replay enumerates all 243 ternary words, uses 2236/1000<sqrt(5)<2237/1000 with the appropriate sign, and checks the integer/rational inequality for each nonzero word. Zero is immediate. Therefore ||QZ||<=sqrt(19)||PZ|| in Frobenius norm.

Let a0=||QV||, b0=||PV||, u0=||Q(V-Z)||, w0=||P(V-Z)||, c=sqrt(19), all Frobenius norms. By triangle inequality a0<=c b0+c w0+u0. The exact identity
 57 b0²+30 w0²+30 u0²-(c b0+c w0+u0)²
 = (2c b0-c w0-u0)²/2+3(w0-c u0)²/2
implies m=||V||²=a0²+b0²<=58 b0²+30e².

## 3. Frame trace and contradiction
F <= (7+d)I because operator norm is bounded by Frobenius norm, and (5/3)XX^T<=F since S is PSD. Thus b0²=tr(P R^T XX^T R P)<= (3/5)(7+d)tr(PG)=(3/5)(7+d)T. Combining with the joint budget,
 m <= (174/5)(7+d)T+48E-20d².
Also tr F=35, tr S=5, tr S²=U; ||S-I||²=U-5. Frobenius Cauchy–Schwarz gives tr(FS)>=35-dW, so
 m=(3/5)(tr(FS)-U)>=(3/5)(35-U-dW).
Rearranging gives B<=Cd-20d²<=C²/80, the last step following from (40d-C)²>=0. This proves the criterion for all vectors satisfying the theorem.

## 4. Frozen radius corollary
Let q_0,...,q_4 be any regular planar pentagon unit vectors in R^5 with Gram G0. If each ||r_j-q_j||<=rho=43/1000, the theorem excludes the configuration. This is the frozen signed L27 scope: it excludes 41-point configurations consisting of 18 antipodal pairs plus five residuals near that labelled pentagon. It is not a statement about all 41- or 43-point configurations.

Here are the details of the uniform estimates; no residual rank condition is hidden. Write L=[q_j], H=R-L, Delta=G-G0. Then T=||RP||²<=||H||²<=5rho². Since ||L||op=sqrt(5/2),
 ||Delta||_F<=2||L||op||H||_F+||H||_F²<=5sqrt(2)rho+5rho²<315/1000.
As tr(G0 Delta)=-(5/2)T, tr(G²)<=25/2+1/10=63/5. Choose W=69/25; W²>63/5-5.

It remains to verify E<=1/8. The matrix of f'(G0_jk) equals (3/2)G0+(5/2)I-(1/2)J, J all ones. This follows by substitution at 1,a,b using 4a²+2a-1=0 and b=-a-1/2. Since tr Delta=0 and G0 1=0, its inner product with Delta is -(15/4)T-(1/2)||R1||²<=0. Also f(a)+f(b)=1/4, giving E=0 at G0.

Choose a common right-angle rotation in the template plane, t_j its image of q_j. Write h_j=t_j·(r_j-q_j), |h_j|<=rho. For each pair the exact decomposition Delta_jk=L_jk+B_jk is
 L_jk=(t_j·q_k)(h_j-h_k),
 B_jk=-(G0_jk/2)(||r_j-q_j||²+||r_k-q_k||²)+(r_j-q_j)·(r_k-q_k).
Thus |B_jk|<=2rho². This follows by decomposing the perturbation in the q_j,t_j plane and its orthogonal complement; q_j·(r_j-q_j)=-||r_j-q_j||²/2. No planar condition on r is used.

For pairs of type a, |Delta|<=2rho by unit norms; for type b, |Delta|<=2rho sqrt(1-b²)+2rho². The exact quartic remainder is Delta²(6t²+4t Delta+Delta²-1/4), bounded above by c Delta² with c_a=7/10 and c_b=17/4: use a<31/100, |b|<81/100, sqrt(1-b²)<59/100. Also 1-a²<905/1000 and 1-b²<346/1000, by the displayed rational enclosure of sqrt(5).

The weighted sum of L_jk² is bounded by sum over the two complementary five-cycles of w_type(h_j-h_k)², with w_a=1267/2000, w_b=2941/2000. This convex quadratic attains its box maximum at a sign vertex. Each cut size is even and at most four; total cut size is at most six. Hence the weighted cut is at most 2w_a+4w_b=7149/1000. Thus sum c L²<=4rho²*(7149/1000)<(231/1000)². Similarly sum c B²<=5(c_a+c_b)(2rho²)²<(19/1000)². By weighted triangle inequality sum c Delta²<=1/16. With the nonpositive first variation, E<=2*(1/16)=1/8.

These bounds give T<=1849/200000, E<=1/8, U<=63/5 and W=69/25. Because T,W are nonnegative, the conservative endpoint gap is
 B-C²/80 >= 102780509967231/20000000000000 > 5.
This contradicts the theorem, proving the frozen radius corollary without an unproved harmonic-positivity assumption.

## Reproducibility and scope
Run the accompanying replay.js with Node.js (standard BigInt, no packages). It exhaustively checks the finite ternary inequality and the 32 cut vertices, checks exact rational endpoint margins, and tests the harmonic tensor identity and trace on 15 exact unit vectors, including a corrupted-coefficient negative control. The tensor contraction proof, not sampling, establishes the universal identity. The code also rejects the stronger leakage ratio 1/16. No third-party certificate data are redistributed.

The general kissing problem is A(5,1/2). The known D5 construction gives 40, and the historical upper bound 44 is in Mittelmann–Vallentin (2010), https://arxiv.org/abs/0902.1105. Tomar (first posted 27 October 2026) reports an exact rational upper bound 43, https://www.mefyi.com/papers/kissing-numbers-five-seven/ (preprint, not independently replayed here). The Tao catalogue https://teorth.github.io/optimizationproblems/constants/29a.html still lists 40–44 as of this note. The criterion above is a restricted exclusion, does not improve either global endpoint and is not a competing catalogue number. Standard spherical-code harmonic methods are described by Bachoc–Vallentin (2008), https://doi.org/10.1090/S0894-0347-07-00589-9. No priority claim is made. The exact comparison to all other scoped exclusion theorems has not been exhaustively established.

Native validation disclosure: previous actual campaign S191 reviewed-Lean observations tested finite arithmetic only (including L23), and the S192 Mathlib route was qualified separately. The full theorem and this self-contained alternative have not been executed in native falsIF.ai or compiled as a complete Lean project. No native receipt, independent admission or Governor disposition for this theorem is asserted. The release is an owner-authorized human research note, not an automatic platform release.
