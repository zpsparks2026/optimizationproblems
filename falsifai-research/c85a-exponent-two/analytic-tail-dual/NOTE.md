# Analytic-tail dual and actual norm-product obstruction for the fixed-block companion construction

Zach Sparks (falsIF.ai), with GPT-6.2, 2026-12-15. Amendment C scoped analytical and computational note, not a new universal bound or catalogue record. Uses our fixed-block-series (91ae66fa9ad1ad3551462ceaec6d293bd9e1041f), two-sided-hankel (69c2da374bf027abfbada993bebd0c419556fedf), and combined-residual (d084de8e088aeb0f963bee60c8fc8ca6c1d18a66) notes. Credits Tao (arXiv:1805.11131) for the companion template and Röhrig (PR803) for cycle matching. No third-party source redistributed; no novelty claim for standard duality or coefficient algebra.

## 1. Uniform radius strengthened

Use the same rooted-walk majorant Phi <= S/(1-2(E+S)) and signed difference L as the fixed-block-series note, with radius r=1/30, source-ball radius b=4r^2, root-ball radius 2b, and d=1-26r^2=437/450. Its self-map bound b/d<2b, Lipschitz bounds Lw=2b/d^2<1, Lt=1/d^2, Lt/(1-Lw)<2, and remainder Lipschitz bound R=Lt-1+4b/d^2 satisfy 4R<1/2 (exact rational checks). Thus the signed source map has Lipschitz <1/2 since ||L^-1||<=2; its value at zero is at most 2r^2=b/2. All finite coefficient spaces remain complete and the derivative bound ||(z^3/n)d/dz||<=r^2 is unchanged. This gives actual matched truncated sources at the larger radius, without any change in their coefficients (triangular uniqueness). For each block the perturbation norm is bounded by (sqrt(2)+4sqrt(3/2))r <= (13/2)r=13/60. On the normalized off-diagonal U ball of radius 1/2, the same fixed-block map has self-map bound (13/60)(9/4)+r^2/2<1/2 and Lipschitz <=3(13/60)+r^2<1. Hence ||G^v||_r<=3/2, ||(G^w)^-1||_r<=2, and ||F||_r<=3, uniformly in n. These are coefficient l1 operator norms, not pointwise entry norms. This radius upgrade inherits the pinned rooted-walk majorant and its operator realization, not merely the scalar checks.

## 2. Tail dual for all corrections, not just bounded degree

Write z=t/q with q>=60, F(z)=sum F_p z^p in the unscaled notation, and write H_r for the normalized t-variable correction coefficients. H_0=H_1=0; only r<=n-1 affect the transfer, and set h_r=q^-r H_r. Define K0=max_(2<=r<=n-1)||H_r||. For each k>R, the coefficient of z^k in CF-FB due to r<=R is exactly the forward-shift range from the pinned combined-residual note. The entire r>R tail, without assuming convergence of H as an infinite function or any cancellation, has norm at most

  2 K0 sum_(r>R) q^-r sum_(a=0)^(k-1) ||F_a|| ||F_(k+r-a)||
  <= 18 K0 30^k (30/q)^(R+1)/(1-30/q).

The first inequality uses the ordered two-product formula; the second uses the uniform weighted coefficient l1 norm <=3 and a geometric series. All discarded F coefficients are zero in the finite transfer. This applies to arbitrary bounded operator coefficients, including degree growing with n.

Fix R=2 or R=32, and the finite odd k set and static coefficient matrix A_R from the pinned combined-residual construction. Let b_R be the backward-shift diagonal target. The static augmented matrix [A_R b_R] has full column rank (26+1 for R=2, 281+1 for R=32), hence there exists a complex bilinear dual ell with ell^T A_R=0, ell^T b_R=1. For R=2 the accompanying checker explicitly constructs it over Q(omega), not just modulo a prime; it verifies every column pairing and target pairing. Define B_R=sum_k |ell_k|30^k (or use any upper bound). R=2 has B_R<=10^79 by exact rational arithmetic and |a+b omega|<=|a|+|b|. R=32 retains an existential finite B_R from the earlier exact modular augmented minor; no numerical value is asserted. The R=2 row set is k=3,5,...,61; R=32 is k=33,35,...,601.

For finite n, the actual coefficients converge at each fixed index, and the finite-n target b_(n,k)=(1-(k-1)/n)F_(k-1)(y0,y0) converges as well. The augmented matrices retain full column rank for all sufficiently large n. There exist duals ell_n converging to ell (e.g. add the continuous right-inverse correction to the static dual for the transposed augmented matrix), with ell_n^T A_n=0, ell_n^T b_n=1 and B_(R,n)<=2B_R. All support and parity conditions are exactly the same as in the pinned note. No estimate for the threshold n_0 is asserted.

Let eta=||[D,X]-I|| in the actual division-free companion transfer. The coefficient E_(k+1) in the unscaled residual obeys ||E_(k+1)||<=eta q^(k-1)/n, since it is exactly the block in the last residual column after multiplication by -n q^(1-k). Applying ell_n to the y0 diagonal entries annihilates all low-degree correction terms and the linear pencil terms, and leaves the normalized target 1. Writing kmax for the largest selected k, we obtain

  1 <= B_(R,n) [ eta/(nq) (q/30)^kmax
                 + 18 K0 (30/q)^(R+1)/(1-30/q) ].             (A)

No separate matching assumption is used. The inequality controls the actual combined residual, including cancellation between left and right Hankel discrepancies. It is stronger in scope than excluding fixed-degree H.

## 3. Actual norm-product tradeoff

In the division-free transfer X=qY has ||X||>=q by a nonlast column of the lower shift. For every r=2,...,n-1, D_(n,n-r)=n H_r: the weighted upper shift, the Y A0 term and diagonal A1 term vanish at these last-row positions. Thus K0<=||D||/n<=P/(nq), where P=||D||||X||. This uses actual matrix entries, not an upper bound on ||N|| or a presumed analytic norm. Substitution in (A) yields

  1 <= 2 B_R [ eta/(nq) (q/30)^kmax
              + 18 P/(nq) (30/q)^(R+1)/(1-30/q) ].

If the first term including 2B_R is <=1/2, necessarily

  P >= n q (1-30/q)(q/30)^(R+1)/(72 B_R).                 (B)

In particular, for R=32 and exponentially small eta with q growing subexponentially in n (log q=o(n)), P=Omega(n q^34) with a strictly positive construction-dependent constant. This excludes using a growing similarity scale to obtain a cheap correction in this particular transfer, even with unrestricted polynomial degree and no prior bound on H. It does not exclude a bounded scale q with a sufficiently large fixed K0, and it is not a universal commutator lower bound. For R=2 the explicit B_2<=10^79 is extremely conservative. No fixed-q impossibility, exact logarithmic endpoint, or additional exponent is claimed.

## 4. Reproducibility and decision

Run python3 check.py 2 (stdlib only). Exact arithmetic in Q(omega) regenerates the actual local static source and row/column series, verifies the root equations, source match, eigenmatrices, inverse, dual and controls. Use --full after 2 to print the complete exact dual coefficients (canonical compact dual JSON SHA256 604c6bbf6439bfd5961fd41d948ab0f1cea2b87719c2f1584a7cd8393372c922). The raw local checker SHA256 is 273026dbc746f75473be9f17c456b1fbad2415d263ffc8a1989e5f73e7d9625d and result SHA256 e5438786f8bec7d0c20bdea57b85c3a075670db9e75521fd2e328bc4bc8f79eb. Numerical SDP solving is not used. Finite checks do not independently certify the inherited majorant, finite-n convergence, or universal theorem.

C030 (8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9) reread at intake: weighted right inverse, point-source invariant ball, nonlinear contraction, actual norm-product and arbitrary infinite-dimensional H transfer are internally consistent. Its historical PR681 merged Dec 11; catalogue 2* remains, unstarred upper 4 and lower 1. PR803, dated Dec 14, is open claiming exponent exactly 1, with the exact O(log(1/epsilon)) endpoint explicitly open. Targeted Feng same-scope PR search returned zero, not exhaustive. Previous provisional O(s(log s)^2/log log s) unchanged; no new A-eligible universal bound. Next prioritize a fixed-scale analytic range obstruction/constructive correction or a redesigned transfer, not expanding fixed-degree ranks or increasing q. Independent native admission and authorized host execution are outstanding, no new native receipt, Governor release, external verification or kernel certification claimed.
