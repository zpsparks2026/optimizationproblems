# Terminal evaluation of the highest token sector: sharp attenuation and orthogonal separation

Zach Sparks (falsIF.ai); derivation and same-agent exact arithmetic by GPT-6.2, December 20, 2026. Amendment C scoped analytical companion, not a new catalogue/NSF record, native receipt, Lean proof, independent verification or Governor release. Inherits the [actual C030 fixed point](../PROOF.md), [terminal law](../kms-first-wrap/PROOF.md), [fixed-radius transfer](../kms-fixed-radius/PROOF.md), and [top-token sector](../kms-top-token-sector/PROOF.md) at pinned parent 5d5e02c99e10536b3a00b8ab3b2f4338ec12e4d1. Classical self-similar measures, beta integrals, Chebyshev extremality and Markov inequalities are used; no novelty claim for these methods.

## 1. Sharp terminal attenuation

Write t=(sqrt(5)-1)/2, a=3/4, alpha=log(t)/log(a). The normalized terminal z law mu on [0,1] is the invariant law for f(z)=z/4 with weight t^2 and g(z)=(1+3z)/4 with weight t. This follows from the pinned triangular terminal equation, not from a self-adjointness assumption about x_n. The two maps partition the interval; any point has at most two addresses, each address has zero probability since the maximum cylinder mass is t^r at length r. Thus no endpoint atoms.

Let Z have this law. Count R initial g symbols before the first f. R has P(R=r)=(1-t)t^r for integers r>=0. Independently choose Z' with law mu; then the deficit Y=1-Z has distribution a^R U with U=1-Z'/4 in [a,1]. In particular F(x)=P(Y<=x) satisfies, for 0<x<=1,

    t x^alpha <= F(x) <= t^(-1) x^alpha,
    F(a^r)=t^r (r>=0).

Indeed ceil(log x/log a)=r0; R>=r0 suffices, and R>=r0-1 is necessary (truncate at zero). Equality at a^r uses absence of atoms at U=a. The exponent is strictly between 5/3 and 7/4, since t^3<a^5 and t^4>a^7.

For M_m=integral z^m dmu, m>=1, integration of the distribution function gives
    M_m=m integral_0^1 (1-x)^(m-1) F(x) dx.
Consequently, with B the beta function,
    t m B(alpha+1,m) <= M_m <= t^(-1) m B(alpha+1,m),
so M_m is Theta(m^(-alpha)) by the standard gamma ratio asymptotic. In particular the terminal evaluation of the highest monomial in the pre-evaluation K polynomial loses only polynomial mass, not an exponential factor. This holds uniformly in n because the normalized terminal law is independent of n and delta.

Integration by parts of x(1-x)^m gives, for m>=1,
    M_m-M_(m+1) = integral_0^1 [m x(1-x)^(m-1)-(1-x)^m] F(x) dx
                   <= t^(-1) m B(alpha+2,m).
Thus
    0 <= 1-M_(m+1)/M_m <= t^(-2)(alpha+1)/(m+alpha+1).
For j=o(m), multiplying the successive ratio estimates gives M_(m-j)/M_m=1+O(j/m), uniformly for 0<=j<=m/2 as j/m tends to zero. To justify this, for m-j sufficiently large each ratio M_(r+1)/M_r>=1-C/r>=1/2; taking negative logarithms costs at most 2C/r, and summing yields O(j/m). Near-top degrees therefore cannot be separated exponentially by terminal moments alone.

A more precise subsequence law is available. For any sequence of integers m tending to infinity, with N=floor(log_(1/a) m), s=m a^N in [1,1/a), if s tends to s0 in [1,1/a], then
    m^alpha M_m -> G(s0),
    G(s)=(1-t) s^alpha sum_(j in Z) t^j E[exp(-s a^j U)].
Indeed use the exact geometric mixture M_m=(1-t) sum_(r>=0)t^r E[(1-a^r U)^m], substitute r=N+j, and use m^alpha t^N=s^alpha. For positive j dominate by t^j; for negative j dominate by t^j exp(-a^(j+1)), summable by exponential decay in a^j. The elementary exponential limit and dominated convergence apply, including the moving lower cutoff -N. G is positive, continuous and G(s/a)=G(s) by index shift; no claim of nonconstancy. This formula gives the exact possible multiplicative-periodic profile rather than assuming an ordinary limit.

## 2. Lower-degree cancellation can be removed by a terminal polynomial probe

For any interval J of length ell in [0,1], take the cylinder containing its midpoint, stopping when its length first becomes <=ell/2. Its length is >ell/8 (smallest contraction is 1/4) and it lies in J. Each symbol probability is at least the square of its interval contraction (t>=9/16, t^2>=1/16). Hence mu(J)>=(ell/8)^2. This uniform interval-mass bound uses the genuine cylinder partition; it is not a claim of a Lebesgue density.

Let p_m be the real monic degree-m orthogonal polynomial for mu, m>=1, and H_m=integral p_m^2 dmu. Full support ensures positive definite polynomial Gram matrices and existence/uniqueness. The shifted monic Chebyshev polynomial has sup norm 2*4^(-m) and minimizes the sup norm among monic polynomials on [0,1]. Orthogonality minimizes the L2 norm among monic polynomials, so H_m<=4*16^(-m).

Conversely for a real degree-m polynomial P with sup norm S, Markov's inequality on [0,1] gives ||P'||_infty<=2m^2 S. There is an interval of length 1/(4m^2) adjacent to a maximizer of |P| on which |P|>=S/2. By the interval-mass lower bound,
    ||P||_L2(mu) >= S/(64m^2).
Combining this with monic Chebyshev extremality proves
    16^(-m)/(1024 m^4) <= H_m <= 4*16^(-m),
    lim_(m->infty) H_m^(1/(2m))=1/4.
This establishes the sharp exponential rate of the terminal Hankel pivots with explicit polynomial error. All roots of p_m lie in (0,1) and are simple: otherwise the product over its interior sign-change roots would be a polynomial of degree <m with nonzero constant-sign product against p_m, contradicting orthogonality and full support. Thus the coefficient l1 norm of p_m is <=2^m.

For any complex polynomial P(z)=A z^m+Q(z), deg Q<m,
    integral P p_m dmu = A H_m,
    inf_(deg Q<m) ||A z^m+Q||_L2(mu) = |A| sqrt(H_m).
The equality follows by decomposing P=A p_m+lower and using orthogonality. Therefore
    max_(0<=j<=m) |integral z^j P dmu| >= |A| H_m/2^m
                                           >= |A|/(1024 m^4 32^m).
This isolates the top-token coefficient from all lower-degree contributions at once. Degree m is necessary in general: P=p_m has all lower probes zero, including the unweighted expectation, despite being monic.

For the previous first-wrap formal polynomial P_K of degree m=(n+1)/2 with nonzero top coefficient A, the result shows that the top contribution A M_m is of magnitude Theta(|A| m^(-alpha)); if the actual K=integral P_K dmu is much smaller, this requires cancellation by lower token sectors, not attenuation of the highest monomial by the terminal law. The orthogonal probe can expose A despite arbitrary lower sectors. It is a statement about the formal terminal polynomial and its integrals, NOT an identity for an actual outer trace with an extra inserted x_n or z. Such an insertion changes the KMS recursion. No universal operator norm, spectral radius, or actual K growth inference follows without a new exact operator-to-probe bridge.

## 3. Exact reproduction and scope

Run node check.js in this directory (BigInt exact Q(t), t^2=1-t). inputs.json contains only the four inherited exact top/full triples from the pinned own result files (blob identities included), not third-party data. The recurrence for M_m is
    (4^m-t*3^m-t^2) M_m=t sum_(j=0)^(m-1) binom(m,j) 3^j M_j.
The checker independently recomputes the affine recurrence, compares rational beta products at 5/3 and 7/4, tests the ratio bound, constructs monic orthogonal polynomials through degree 8, and checks exact pivot bounds and lower-degree separation. It reports actual top and aggregate lower-token contributions for n=3,5,7,9 with rigorous millionth brackets. These are supplemental same-agent exact controls, not the universal analytical proof or independent replay. The negative controls include monic orthogonal polynomials with zero scalar expectation and the false Lebesgue cylinder mass assertion.

Catalogue 2* remains listed (PR681 merged Dec 11); unstarred upper 4. PR803 open, claims exponent one using fixed K, not O(log) endpoint. Targeted Feng query empty, nonexhaustive. C030 conventional proof re-read; weighted TL=I-E, invariant ball and Lipschitz 1040/4096, all-H transfer consistent. No new A-eligible universal result. Native priority: independently admit and replay actual C100/C039 five targets and C048 controls on a measured authorized full-project host with confirmed included allowance. Existing S192 qualification and prior repair successful, no new connector dispatch. No new native execution, receipt, Governor release or spend. Next: develop an actual source-matched operator-to-terminal-probe bridge or quantify A and lower-sector cancellation directly; cannot use the formal polynomial as an outer spectral witness.
