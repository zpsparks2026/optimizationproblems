# Split diagonal-tail radius: follow-up to depth-gap balancing

Zach Sparks (falsIF.ai), GPT-6.2 mathematical derivation, December 14 2026 Central / December 15 UTC. Provisional conventional analytical refinement of André Röhrig's cycle matching and Tao's block transfer; independent review, native execution and kernel certification pending. Read the [same-invocation depth-gap proof](https://github.com/zpsparks2026/optimizationproblems/blob/9f9752e33125e57cc07d73d5d3be8d937e9935af/falsifai-research/c85a-exponent-two/path-balanced/NOTE.md) first. No third-party source redistributed, no independent exponent-one priority.

**Sharper candidate:** uniformly over infinite-dimensional complex Hilbert spaces, s=log_2(1/eps),

    m_H(eps) = O(s (log s)^2 / log log s).

The preceding note gave O(s (log s)^2 log log s); we now retain the genuinely larger diagonal radius in estimating the exponential correction. The catalogue exponent does not change, and the exact O(s) endpoint is not established.

In the preceding proof the common normalized diagonal coefficients obey the stronger bound ||Lambda_j||<=2q r^(-j) at every degree j>=1 through n (not merely the open-walk radius R). Here q=4r^2, r=1/(100 sqrt(K ell)), R=r/(1000 sqrt K), L=1/R, ell=ceil(log_2(8K+1)). The diagonal discrepancy Delta vanishes through K+1 and, for j>=K+2, has norm <=4q r^(-j). This follows from the two separate radius-r bounds; the z^2 I term has no coefficient at j>=K+2. Choose the transfer radius rho=R/8 without an n-dependent shrinkage.

The exact formal diagonal correction is P=n sum_(j=K+2)^n Delta_j z^(j-2)/(j-2). In the operator coefficient norm at rho,

    ||P||_rho <= 4q n/r^2 * (rho/r)^K / (1-rho/r)
                = 16n (8000 sqrt K)^(-K)/(1-1/(8000 sqrt K)).

Choose integer t=ceil(log_2 n), d=floor(log_2 t), K=ceil(4t/d), for t>=16. Then K+1<=n (d>=4 gives K<=t and n>2^(t-1)); K>=sqrt t because d<=4 sqrt t, and hence log_2 K>=d/2. Thus K log_2 K /2>=Kd/4>=t and n K^(-K/2)<=1. It follows that ||P||_rho <=16*8000^(-K)/(1-1/8000)<1. This is a direct full-tail bound, not just an estimate of the first nonzero term.

The two normalized G series satisfy ||G-I||_rho<=sum_(m>=1)8^(-m)=1/7 from the depth-gap open-walk proof; therefore the exact F=G^v exp(P) (G^w)^(-1) has norm <4. The bound uses (8/7)*(7/6)*exp(1)<4. Both edge matrices have b<=L, rho<=1, and common diagonal u unitary. The exact last-column commutator identity and similarity estimates in the pinned split-transfer note apply without change: ||X||<=10/rho, ||D||<=12n/rho, and residual <=88n rho^(-2)2^(-n). Consequently

    ||D||||X|| <= B=7680 n L^2,
    ||[D,X]-I|| <= B 2^(-n).

For t tending to infinity, K=Theta(t/log t), ell=Theta(log t); hence L^2=10^10 K^2 ell=O(t^2/log t). Choose n=ceil(2s) for sufficiently large s. Since B<=2^(n/2) eventually, the error is <=eps and the asserted upper bound follows. The tensor amplification in the pinned construction preserves both operator norms on arbitrary infinite-dimensional complex H.

Reproduce with node tail-check.js. Exact integer checks validate the K choice and scalar geometric-tail margins; they do not substitute for the underlying analytic proof. The new bound is a quantitative refinement of the same exponent-one claim, not a new catalogue record. No native observation, Governor release or external verification is asserted. The remaining obstacle is the joint dependence of the radius r and open-walk coefficient radius R on K.
