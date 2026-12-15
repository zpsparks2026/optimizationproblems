# Exact range obstruction and constructive compensation by genuine vertex-gap changes

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, 15 December 2026. Scoped research note under publication-first amendment C; not a new universal bound or record. Independent external review, substantive native execution and Lean certification pending. Credit Tao's block template and André Röhrig's cycle matching ([PR803](https://github.com/teorth/optimizationproblems/pull/803)), and the pinned [normalized-gauge note](https://github.com/zpsparks2026/optimizationproblems/blob/ec7683ab184b9ce5bd005e25a541550e96c11c49/falsifai-research/c85a-exponent-two/normalized-gauge/NOTE.md). Barycentric interpolation and discrete Fourier analysis are standard; no novelty claim or third-party source redistribution.

## 1. Change the actual input, not the gauge

Fix N>=2 distinct complex labels a_y on a directed simple cycle, with visits j_k(y), k=1,...,N-1, in cyclic order starting at y. Let P(z) have diagonal a_y + b_y z^2, and each edge have factor z e_j(0)(1+eta_j z^2), with nonzero leading edge. More generally these are additional second-order changes to fixed lower-order data. In the normalized differential recurrence tau z^3 G'=PG-G Lambda, write the diagonal correction beyond the input diagonal as w_y(z)=w_y z^2+O(z^3). In this paragraph w_y denotes the second coefficient, not the whole series. Changing b or eta does not change w_y at degree two: the only possible contribution there is the two-edge return using leading edges and scalar leading gaps. For a simple cycle of length greater than two isolated from other edges this coefficient is zero; in a coupled graph it may be nonzero. The following result concerns the individual cycle contribution with the actual fixed w_y.

The relative coefficient at degree N+2, after subtracting any other fixed positive-degree baseline contributions, is

    residual_y = E - (L b)_y - F_y,
    E = sum_j eta_j,
    (L b)_y = sum_(x != y) (b_y-b_x)/(a_y-a_x),
    F_y = sum_(k=1)^(N-1) (w_y+tau*k)/(a_y-a_(j_k(y))).

Indeed the added gap is (b_y-b_x)z^2, the ordered derivative acts on degree k, and the new edge factors contribute one of the eta_j. At relative degree two there can be at most one insertion. The constant leading cycle coefficient is product of leading edges divided by P'(a_y), where here P(t)=prod_x(t-a_x) denotes the scalar interpolation polynomial (not the matrix P(z)). This is the exact ordered recurrence, not a static replacement. No assumption that w_y is the same at every root is made.

## 2. Complete range characterization for arbitrary distinct labels

Set c_y=1/P'(a_y). Then sum_y c_y=0 by the coefficient of t^(N-1) in Lagrange interpolation of 1. Under infinitesimal label changes a_y -> a_y+t b_y, c_y'(0)=-c_y (L b)_y; differentiating the zero sum gives sum_y c_y (Lb)_y=0.

The rank is exactly N-1. Write b_y=f(a_y) using the unique polynomial of degree at most N-1. For f(t)=t^d, 1<=d<=N-1, Lb evaluates the polynomial

    sum_(l=0)^(d-1) p_l t^(d-1-l) - d t^(d-1),
    p_l=sum_x a_x^l.

Its leading coefficient is N-d, nonzero. Thus the images of the N-1 nonconstant monomials form a triangular basis of polynomials of degree at most N-2, evaluated at the N distinct labels. The kernel is exactly the constants. The range is precisely the hyperplane sum c_y v_y=0; allowing E does not enlarge it because constants already lie in the range. This proves the necessary and sufficient condition for exact compensation at all roots:

    sum_y c_y F_y = 0.

More sharply, among all b and eta the minimum maximum absolute relative residual is exactly

    |sum_y c_y F_y| / sum_y |c_y|.

The lower bound is the triangle inequality applied to the annihilating linear functional. For equality choose a residual vector with entries -h conj(c_y)/|c_y|, where h=(sum c_y F_y)/(sum |c_y|). Then F+residual is in the range, so choose b with Lb=-(F+residual), E=0. This construction achieves the bound. No restriction on the magnitude of b is asserted in this arbitrary-label statement.

## 3. Regular polygon: sharp mode-by-mode compensation

For the Nth roots of unity, c_y=a_y/N, and a_y L(a^d)_y=(N-d)a_y^d for 1<=d<=N-1, with constants killed. Let V_y=a_y F_y and define discrete Fourier coefficients Vhat_d=N^(-1)sum_y V_y a_y^(-d). Multiplying the residual by a_y (which preserves absolute norm) gives E a_y - a_y(Lb)_y - V_y. The optimal residual norm is |Vhat_0|. Choose b with zero mean, coefficients bhat_d=-Vhat_d/(N-d) for d=1,...,N-1, and E=0. The residual is exactly -Vhat_0/a_y. Parseval plus Cauchy-Schwarz gives

    ||b||_infty <= (sum_(k=1)^(N-1) 1/k^2)^(1/2) ||V||_infty < sqrt(2) ||F||_infty.

The last inequality follows from 1+sum_(k>=2)1/k^2 < 1+integral_1^infty x^(-2)dx=2. This is a constructive absolute bound for arbitrary target F on the polygon, even with nonuniform cyclic order. Free E can eliminate mode 1 of V; choose E=Vhat_1, bhat_1=0. It cannot affect any mode d>=2 or the mean.

For regular cyclic order with the same relative permutation at every root, let q=sum_k k/(1-a_(j_k)/a_y), which is independent of y. Then V_y=(N-1)w_y/2+tau q, with Re q=N(N-1)/4. Hence the exact mean condition is mean(w)=-2 tau q/(N-1). The full high-frequency mode obstruction remains even when the mean is tuned: for N>=3 take w_y=w_0+u a_y^(N-1), w_0=-2 tau q/(N-1). Exact compensation requires bhat_(N-1)=-(N-1)u/2, irrespective of E. Therefore ||b||_infty >= (N-1)|u|/2. Constant scalar shifts of b do not affect this Fourier mode. The bound is sharp with just this mode. This quantifies an independent conditioning cost for actual vertex-gap changes rather than gauges.

For two full cycles on the SAME regular N-gon (not necessarily the same order) and root data w^v_y-w^w_y=-1 at every vertex, the real parts of the two mean V values differ by -(N-1)/2: Re(a_y/(a_y-a_x))=1/2 for every distinct unit-circle pair and sum k=N(N-1)/2. Thus at least one partition has optimum residual >=(N-1)/4, even allowing independently chosen b and edge modifications in each. This last assertion requires a common complete vertex set and a pointwise difference of root second coefficients there; it is NOT inferred for distinct prefix polygons or general multi-cycle sums. The calculation does not preclude cancellations between distinct cycles, new leading source data, other shapes, or a different transfer.

## 4. Evidence and scope

Run node check.js. Exact arithmetic over F_1009 checks arbitrary-label range identities, triangular monomial action, direct ordered coefficient recurrence versus the predicted residual (including negative controls omitting the derivative), and root-of-unity Fourier diagonalization. The finite-field tests are algebraic controls, not proofs of complex norm inequalities; those inequalities are derived above. The historical [C030 exponent-two proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) was reread: weighted right inverse, point-source ball, nonlinear contraction with Lipschitz 1040/4096, residual and full operator norm estimates remain internally consistent. This is same-agent review, not external certification. C030 is already catalogue-listed at 2* (PR681 merged); Röhrig PR803 is open claiming exponent 1, and the O(log(1/epsilon)) endpoint remains open. Prior provisional quantitative bound O(s(log s)^2/log log s) unchanged. No additional catalogue submission, NSF record, full native receipt, Governor release, or kernel certification. Next: solve simultaneous multi-cycle range constraints with the actual prefix graph and ordered insertion map, taking the Fourier high-mode norm cost into account. Do not confuse exact individual-cycle correction with an actual nonlinear all-root solution.
