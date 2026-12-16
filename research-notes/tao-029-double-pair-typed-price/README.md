# Sharp joint conditional pricing for two near-antipodal pairs
Zach Sparks / falsIF.ai; GPT-6.2 research assistance; December 16, 2026.
Scoped theorem, not an unrestricted kissing-number bound. Independent/native validation pending.

Let G be the Gram matrix of four unit vectors x0,x1,x2,x3 with all distinct inner products at most 1/2. Fix g01=d-1 and g23=h-1, 0<=d,h<=13/100. Any two near edges (inner product <=-.87) sharing a vertex force the other inner product >=2(.87)^2-1>1/2: the angle between the two vectors measured from the negative of their common neighbor is at most 2 arccos(.87). Thus the two fixed edges form the entire near matching. Type 0 is unmatched; types 1 through 6 use intervals (-a_next,-a_current], where a=(870,900,950,970,990,995,1000)/1000; type 7 is exactly -1.

Define R_k=binom(43,k)/binom(4,k). Let c=e0, u=e_type(g01), v=e_type(g23) in R^8, a=u-c, b=v-c. For i!=p put h_ip=e_type(g_ip)-c if near, else zero. For I={i,j}, define M_ij by

 R_|I| cc^T + sum_(p!=i) R_|I union {p}| h_ip c^T
 + sum_(q!=j) R_|I union {q}| c h_jq^T
 + sum_(p!=i,q!=j) R_|I union {p,q}| h_ip h_jq^T.

The unnormalized lifted degree-one typed harmonic is H(G)=sum_(i,j) g_ij M_ij. This is the explicit S48 typed lift, not an assumption of PSD of H(G) per atom. Expanding diagonal, within-pair, and cross-pair terms gives H=C+S D, where S=g02+g03+g12+g13 and

 C=4R1 cc^T + 2R2 sum_(e,delta,t) [c delta^T+delta c^T+delta delta^T+t ee^T],

with the sum over (u,a,d-1) and (v,b,h-1). Set K=R2 cc^T + R3(a c^T+c b^T)+R4 a b^T, D=K+K^T. Since S=(x0+x1) dot (x2+x3), |S|<=2 sqrt(dh). For any real symmetric Y the sharp maximum of <Y,H> is <Y,C>+2 sqrt(dh)|<Y,D>|.

For the prior u_cap row (S46, prior sharp/joint pricing notes), define p=g02+g12, q=g03+g13, and kappa the cap parameter. Its unnormalized contribution for anchor 01 is

 L=-(301/200)d(2-d)^2 V,
 V=100d^3-1720d^2+7396d-80 kappa d+(2050d-16605)(p^2+q^2)+82000(h-1)pq.

Writing p+q=S and T=p-q, the coefficient of S^2 is 1025d-57605/2+20500h<0, and that of T^2 is 1025d-16605/2+20500(1-h)>0 throughout the domain. Since S^2<=4dh, dropping T^2 and substituting 4dh in the negative term gives

 F_kappa(d,h)=(301/200)d^2(2-d)^2[80 kappa-7396+1720d-100d^2+115210h-4100dh-82000h^2]

as an upper bound for L. For d=0 both are zero. Interchange d,h for anchor 23.

**Joint theorem.** For any finite nonnegative weights lambda_j on threshold rows with thresholds D_j (row active for a near pair iff its deficit <=D_j) and cap parameters kappa_j, and any real symmetric Y, the exact conditional maximum at fixed d,h is

 sum_j lambda_j [1_(d<=D_j) F_kappa_j(d,h)+1_(h<=D_j)F_kappa_j(h,d)]
 + <Y,C>+2 sqrt(dh)|<Y,D>|.

Proof of sharpness: take x0,x1=sqrt(d/2)e0 +/- sqrt(1-d/2)e1, x2,x3=sigma sqrt(h/2)e0 +/- sqrt(1-h/2)e2 in R^5, choosing sigma in {-1,1} to maximize the Y term. All cross correlations are sigma sqrt(dh)/2, at most .065 in absolute value. Then S=sigma 2 sqrt(dh) and T=0 for both anchors. All constituent inequalities attain equality simultaneously, including at zero deficits. This proves feasibility in dimension five with rank at most three. Nonnegative lambda is essential for upper-bound aggregation. QED.

Diagnostic motivation: physical rank-three atom (-.9,.05,.05,.05,.05,-.9) exposes severe pricing violations in old fixed directions on the original 4933-atom model, not the latest augmented model. Its nonzero H entries at types 0,2 are 46397, -481299/10 (symmetric), 247121/5. Exact u_cap kappa=4 contribution per anchor is 81604411/400000. This is not a separator or certification of the complete cone. Other PSD blocks and remaining continuous deficit ranges still require certification.

Attribution: inherited S48 typed lift and S46 u_cap formula; prior public notes at commits 4dcd4639e5143bd3115365181f140931293c5ef6 and 40ec8a5ceacf355e11a380fdf0ba439317190722 in zpsparks2026/optimizationproblems. No novelty priority asserted. The standalone checker uses generated mathematical data, not redistributed source data. Run node check.cjs. Exact tests complement the universal proof, not replace it.
