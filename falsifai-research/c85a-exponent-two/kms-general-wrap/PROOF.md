# Finite exact mixed KMS recursion and all odd first wraps for C030

Zach Sparks (falsIF.ai), 20 December 2026. Derivation and local exact arithmetic: GPT-6.2. Scoped amendment-C analytical companion, not a new catalogue exponent or universal record. Full native validation, independent external review and Governor release not obtained. Inherits Tao (2019) and the C030 construction, see [pinned original proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md), [n=3](https://github.com/zpsparks2026/optimizationproblems/tree/e56b6e14e005f6b48b2115e754f0ba374dd98fd1/falsifai-research/c85a-exponent-two/kms-first-wrap/) and [n=5](https://github.com/zpsparks2026/optimizationproblems/tree/d8423f1b247d95cb4a35dcaacff96f608c3cba91/falsifai-research/c85a-exponent-two/kms-second-wrap/). No novelty asserted for the KMS or finite linear-system methods.

## 1. General finite closure theorem

Let n>=3, h=1/(4n), a_i=1/2+ih, c_i=1-a_(i+1) for i<n, c_n=0, delta=1/(4096 n^2), t=(sqrt(5)-1)/2. Adopt the actual C030 fixed point x=(I-E)^(-1)(s+delta N(Lx)), b=Lx, x_1=x_(n+1)=0. Its existence follows from the weighted contraction in the pinned proof; equivalently iterate the x-ball of radius 32n using ||L||<=1 and ||(I-E)^(-1)||<=8n. Degrees are deg(v)=1, deg(u)=2, deg(x_i)=i-n. Equivariance and uniqueness give these grades. The Cuntz KMS state phi has phi(vY)=t phi(Yv), phi(uY)=t^2 phi(Yu); neutral products are tracial.

The exact row rules (omit terms at missing indices, s_i=nI at i=n and zero otherwise) are:
    x_i v = v a_i x_i + u a_(i-1) x_(i-1) + s_i v
            + delta [i a_(i+1)x_(i+1) - c_i a_n x_(i+1)x_n],
    x_i u = v c_i x_(i+1) + u c_(i-1) x_i + s_i u
            + delta i c_(i+1)x_(i+2).
The delta terms are zero at i=n. These follow by multiplying the exact nonlinear equation on the right by v or u, using b_n u=0 and b_n=-a_n x_n v*. No Taylor approximation.

For a tuple I=(i_1,...,i_r) of indices 2..n and a positive word w in v,u of length l, let M(I,w)=phi(x_(i_1)...x_(i_r) w). It vanishes unless sum(n-i_j)=deg(w). For fixed r,l this gives a finite state set. For l=0 all neutral coordinates are x_n^r. Their moments obey the known terminal scalar recurrence
    T_0=1, (1-g_r)T_r=sum_(j<r) binom(r,j)n^(r-j)g_j T_j,
    g_j=t a_n^j+t^2 c_(n-1)^j.
Since g_r<1 for r>0 this has a unique exact solution.

For l>0, move the first letter of w left through the x tuple by the two row rules, preserving the order of all other factors. When the letter reaches the left end rotate it back to the end using KMS, multiplying by t or t^2. Terms that use s_i remove an x; terms that use delta consume a letter and either preserve r or increase it by one. Thus all inhomogeneous terms have smaller lexicographic (l,r); no term increases l+r. The linear terms preserving (l,r) have nonnegative coefficients. The total coefficient of these terms in any row is at most 3/4: for a single crossing the matrix of output-letter versus input-letter coefficients is
    A_i=[[a_i,c_i],[a_(i-1),c_(i-1)]],
with missing entries omitted. Every entry is <=3/4 and every row sum is <=1-h (last row boundary c_n=0 and a_n=3/4 also obey this). During a crossing sequence the unprocessed x indices are the original fixed indices, so summing all same-size paths is bounded by the corresponding product of these nonnegative 2x2 matrices. Each entry of a product of r>=1 such matrices is <=(3/4)(1-h)^(r-1), by the rightmost column bound and left row sums. The final KMS weights sum to t+t^2=1, giving the stated row bound. For r=0,l>0 there are no neutral states.

Consequently every same-size block is M=P M+f with ||P||_infty<=3/4 and inverse sum_(j>=0) P^j, norm <=4. This proves exact closure, not merely observed invertibility. Induction in (l,r) shows all these neutral moments lie in Q(sqrt(5)) and are exactly delta^l times a coefficient independent of delta whenever the fixed point exists. Finite termination follows also from the nonincreasing total token count. No assumption that the x_i commute, and no truncation of the fixed point, is used.

## 2. First nonlinear return for all odd n

For n=2k+1 let m=k+1 and w_1=t^(n-1)/(sum_(j=0)^(n-1)t^j). The actual residual r=[v,b_1]+delta b_2+delta b_1[u,b_n], together with b_1 v=0 and [u,b_n]u=0, gives
    K=w_1 delta^(-k) phi(r u^k)
     =w_1 delta^(-k) [-t c_1 M((2),u^(k-1)v)-delta c_2 M((3),u^(k-1))].
Section 1 determines this scalar for every odd n>=3.

Use the prior outer KMS trace tau, deg(D0)=1, deg(X0)=-1, [D0,X0]=I+F where F is supported in (1,n). Each ordinary factor advances the row index by at most one. Thus every trace word with a defect needs at least n-1=2k ordinary factors per defect; at length 2m the only contributing defect terms have one F, precisely 2k ordinary factors, and every ordinary factor must be its lower shift. With F first, all orders of k X and k D then have the same trace K. Rotation of an initial word of gauge degree d multiplies by t^d.

Let H_j=tau(X0^j D0^j). For j<m no defect contributes; H_j=j!/(t-1)^j. At j=m, commute D0 past X0^m and rotate D0 by KMS to obtain
    (t-1) H_m=m H_(m-1)+K sum_(j=0)^(m-1)t^(-j).
Normal ordering (X0 D0)^m gives the defect-free Stirling baseline B_m=sum_(j=1)^m S(m,j) j!/(t-1)^j. A single F with no identity contraction is generated by swapping D_i past X_j (1<=i<j<=m) while moving each successive X to the left. At that swap its preceding prefix has j-1 X and i-1 D; the KMS factor is t^(i-j). Any further defect or identity contraction in this term leaves too few ordinary factors and has zero trace. Thus the total additional coefficient (including H_m) is
    sum_(h=1)^(m-1)(m-h)t^(-h)+(sum_(j=0)^(m-1)t^(-j))/(t-1)
    =m/(t-1).
It follows that
    tau((X0 D0)^m)= B_m + m K/(t-1)
for all odd n. This is a first-wrap identity, not a formula for later wraps.

For A=X0 D0, the neutral fixed-point algebra is a unital C*-algebra and tau is tracial on it. If R>rho(A), the norm-convergent P=sum_(j>=0)R^(-2j)(A*)^j A^j is positive invertible and A* P A<=R^2 P. The similarity P^(1/2) A P^(-1/2) has norm <=R and the same trace moments, proving |tau(A^m)|<=rho(A)^m by R down to rho(A). Spectral radius is invariant under arbitrary bounded invertible similarity. Therefore these exact moment roots are lower bounds on the norm product of every such similarity of this particular construction.

## 3. Reproduction

Run check.py with Python/SymPy (exact Q(sqrt(5)) Gaussian elimination, rational sign tests; no finite-matrix model). Local run for n=3,5,7,9:
|n|systems|rows|maximum dimension|K (display rounded)|tau((XD)^m) (display rounded)|strict rational root bracket|
|---|---:|---:|---:|---:|---:|---|
|3|1|1|1|-0.3724575374602105|13.04038292862331|3.611,3.612|
|5|3|10|5|-0.2971853632449502|-66.82492950544395|4.058,4.059|
|7|6|43|16|-0.3067586865414902|578.0471537795626|4.903,4.904|
|9|10|158|44|-0.3665380649009484|-5967.970738390563|5.690,5.691|

In all, 20 linear systems, 212 exact row identities, 212 nonzero pivots and row-sum inequalities; exact reproduction of both earlier algebraic K values and four finite sign and root brackets. These checks are same-agent local work, not a native receipt. The exact algebraic values for n=7,9 are generated by the checker. K<0 was tested only for these four n. The correction increases the absolute moment when m is even and decreases it when m is odd in these cases; no sign or growth law as n tends to infinity is claimed. No upper bound on rho(A) follows. Initial implementation hit an empty-sum algebraic-field conversion error; corrected with field-valued zero, rerun succeeded. The proof bounds a block of moment equations uniformly, not the universal commutator exponent.

## 4. Publication and assurance status

C030 exponent-two analytical proof rechecked: all weighted right-inverse, invariant ball, 1040/4096 Lipschitz and norm-transfer hypotheses close. Public catalogue PR681 merged 11 Dec 2026, 2* still listed on 20 Dec; unstarred upper 4. PR803 open, submitted 14 Dec 2026, claims C85=1 with fixed K, not an exact O(log) estimate. No additional same-scope competitive universal exponent from this note; no NSF record increment. The full C100/C039 five targets and C048 strict controls remain the priority for native assurance; exact source admission, measured 26-import host and included allowance not confirmed. No dispatch or Governor release. Next: exploit uniform moment recursion to obtain a quantitative growth estimate or pivot to a genuinely different operator geometry; no inference from finite n alone.
