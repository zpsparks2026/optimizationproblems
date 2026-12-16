# Sharp K_{3,4} threshold in five-dimensional kissing configurations

Zach Sparks, falsIF.ai. Mathematical derivation and exact arithmetic checks by GPT-6.2, 2026-12-16 UTC. Scoped local theorem, not an unrestricted kissing-number bound or a catalogue record. Native admission/execution and independent external verification pending; no Governor release or novelty claim.

**Theorem.** Suppose seven distinct unit vectors x_1,x_2,x_3,y_1,...,y_4 in R^5 have all distinct inner products <=1/2. Then at least one cross inner product x_i·y_j is >= -1/sqrt(3). More strongly, if all twelve cross products are <= -1/sqrt(3), they all equal -1/sqrt(3), the x-block off-diagonal products all equal 1/2, and the y-block, up to relabeling, has cyclic adjacent products 1/2 and opposite products 0. Thus the sharp configuration consists of an equilateral triangle and a square in two orthogonal planes, with opposite components on their common normal axis. In particular the graph of inner products strictly below -1/sqrt(3) is K_{3,4}-free.

## Proof

Write a=1/sqrt(3). Assume all cross products <=-a. Put G=(x_i·x_j), T=sum_{i<j}G_ij, and X=sum x_i, Y=sum y_j. Then -X·Y>=12a, ||Y||^2<=10, and ||X||^2=3+2T<=6. Cauchy gives ||X||^2>=48/10, T>=9/10. Each anchor off-diagonal lies in [-1/10,1/2] since the other two are at most 1/2.

For G with three off-diagonals s,t,c, det G=1+2stc-s^2-t^2-c^2. It is concave separately in each variable, so its minimum on the indicated box occurs among the eight corners. The minimum is 11/25. Its leading minors are positive; hence G is positive definite and the anchor span has dimension 3. Set H=adj(G).

For any two distinct y-vectors let b,d be their positive cross-magnitude triples, b_i=-x_i·y, d_i=-x_i·y'. Write b=a1+e,d=a1+f with e,f>=0, E=sum e_i,F=sum f_i. The total excess of all twelve cross magnitudes above a is at most S=sqrt(10(3+2T))-12a by Cauchy, so E+F<=S. The mutual dot of their orthogonal projections onto span(x_i) is b^T G^{-1}d. We prove it is >=1/2, and is >1/2 unless G has all off-diagonals 1/2 and e=f=0.

For the uniform part, Cauchy in the G inner product gives a^2 1^T G^{-1}1 >= 3/(3+2T) >=1/2. The excess numerator, after multiplying by det G, is a r^T(e+f)+e^T H f, where r=H1. In a row i let c be the dot of the *other* two anchors and let s,t be the two dots incident to i. The adjugate row has entries 1-c^2, tc-s, sc-t (with appropriate column order). Thus r_i=(1-c)(1+c-s-t).

### Case L: some anchor dot is <1/20

Then 3+2T<=51/10, S<=sqrt(51)-sqrt(48)<11/50, a<3/5. Since c>=-1/10 and s+t<=1, all r_i>=-11/100. All entries of H are >=-11/20: diagonal entries are positive, and each off-diagonal is a product of two numbers in [-1/10,1/2] minus a third, hence >=-1/20-1/2. Therefore the excess numerator is >= -a(11/100)S-(11/20)S^2/4, using EF<=S^2/4. Dividing by det G>=11/25, the loss is at most 77/1600. The full projected dot is >=10/17-77/1600=1/2+1091/27200>1/2. The bound S<11/50 follows by squaring sqrt(48)+11/50, using sqrt(48)>69/10.

### Case H: every anchor dot is >=1/20

For every row's c, S<=sqrt(50+20c)-12a<8ac. Indeed, (12+8c)^2/3-(50+20c)=-2+44c+(64/3)c^2>0 for c>=1/20. Put D=1-s-t>=0. The magnitude of any negative off-diagonal entry in this row is bounded by M_i=(1-c)/2+cD, since max(s-ct,t-cs)<= (1+c)/2-c(s+t). Also r_i=(1-c)(c+D)>0. Consequently

a r_i - M_i S/4 >= a D(1-c-2c^2)>=0

because c<=1/2. The inequality against any positive negative-entry magnitude is strict, since S<8ac and M_i>0.

If E,F>0, expand the excess as a convex combination indexed by i,j, with weights (e_i/E)(f_j/F), of a E r_i+a F r_j+EF H_ij. Each term is positive: for H_ij>=0 use r_i,r_j>0; for H_ij=-m<0 use both a r_i>mS/4 and a r_j>mS/4 and EF<=S(E+F)/4. If exactly one of E,F is positive, positivity follows directly from r_i>0. If E=F=0 the excess vanishes. This proves the projected-dot claim, including strictness when T<3/2 or either excess is nonzero.

### Rank-five conclusion and equality

The residuals after projection lie in R^2. Because actual y-pair dots <=1/2, residual mutual dots are nonpositive. If G is not the all-1/2-off-diagonal matrix, every residual pair dot is strictly negative. Four vectors with pairwise strictly negative dots cannot exist in R^2: an affine dependence with coefficients summing to zero would partition them into two nonempty sets with equal positive-weighted vector sums whose mutual dot is negative, contradicting its squared norm.

Thus G must have all off-diagonals 1/2. If any y has nonzero excess, its residual has strictly negative dot with each of the other three. The components of those three along this nonzero residual all have the same strict sign, so their orthogonal components in the one-dimensional perpendicular line have pairwise strictly negative dots (their original residual mutual dots were nonpositive). Three such scalars cannot exist. Hence every cross magnitude equals a.

Now all y projections equal -aX/2, of squared norm 1/2. Their four residuals have squared norm 1/2 and pairwise nonpositive dots. Ordering the four residual directions around the circle, each successive gap must be at least pi/2 (otherwise the corresponding dot is positive); their gaps sum to 2pi. They are precisely a square. This gives the asserted Gram matrix.

For existence, choose a unit axis w and two mutually orthogonal planes perpendicular to it. Let u_i be the three unit regular-triangle vectors in one plane and v_j the four unit square vectors in the other. Set x_i=sqrt(2/3)w+sqrt(1/3)u_i, y_j=-sqrt(1/2)w+sqrt(1/2)v_j. These satisfy every dot condition, attain all cross products -1/sqrt(3), and span R^5. This also verifies sharpness and classifies equality up to isometry.

## Consequence and scope

The dimension-free sum estimate alone permits cross magnitude up to sqrt(5/12), approximately .6455. The exact dimension-five threshold is 1/sqrt(3), approximately .57735. In particular at the existing optimizer threshold -.60, every triple of anchors has at most three common negative neighbors. This is a seven-point structural constraint; it does not follow just from the earlier two-anchor projection cap or four-point threshold-category coverage. For the strict threshold graph, for every vertex x, writing d_x for its degree and c_xy for its common-neighbor count with y, the K_{3,4} exclusion gives

sum_{y != x} binom(c_xy,4) <= binom(d_x,4).

Proof: each four-subset of N(x) can have at most one additional common anchor, or those two anchors with x give a forbidden biclique. This identity is a higher-moment constraint; a valid reduction/extension of the current four-point optimizer must be constructed before numerical use. No global bound or negative dual score claimed.

## Exact replay and provenance

Run node verify.js. The checker verifies rational constants and the low/high-branch polynomial identities/checks, every principal minor of the equality Gram after rational diagonal congruence, and a rank-six counterexample with cross -3/5 to ensure dimension specificity. An independent Python Fraction replay also checked the same two Gram matrices, 26,364 rational-grid adjugate identities and all 780 pairs of the standard D5 construction. These finite tests support the conventional proof, not a replacement for its universal inequalities. No external data required. The classical ingredients are Cauchy-Schwarz, Gram projection, and the Rankin simplex/orthoplex observation (R.A. Rankin, 1955, The closest packing of spherical caps in n dimensions); the preceding campaign's common-neighbor projection work is inherited. Targeted same-scope searches did not establish prior priority for this exact seven-point statement; no novelty claim. Current Tao catalogue 40–44, Tomar's preprint first posted 2026-10-27 reports upper 43 (https://doi.org/10.5281/zenodo.23638108). Recent Dec 12 aiXiv small-kernel Lasserre lower-floor study is a distinct relaxation result. No unrestricted improvement, catalogue submission, kernel certification, or external independent verification.
