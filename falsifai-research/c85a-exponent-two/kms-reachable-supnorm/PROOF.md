# Signed reachable-pair sup-norm correction for the actual C030 n=3 terminal probe

Zach Sparks (falsIF.ai), derivation and same-agent exact controls by GPT-6.2, December 21, 2026. Amendment C scoped analytical companion, not a universal exponent improvement, independent review, native execution, kernel certificate or Governor release. Inherits the exact coupled identities in [natural terminal coordinates](../kms-terminal-power-growth/PROOF.md) and [interval calculus](../kms-interval-calculus/PROOF.md), pinned parent ebb570ae3d6902ae1f2294889aac484629668ebd. No novelty assertion.

## Signed transfer on an invariant compact set
Use n=3, t=(sqrt(5)-1)/2, a=2/3,c=1/3,d=1/4, U(z)=1/4+3z/4, V(z)=z/4. For a bivariate polynomial R(y,z), write A(y,z)=(z,U(z)), B(y,z)=(z,V(y)), D(y,z)=U(z)-V(y). The earlier tensor formulas, by the polynomial divided-difference identity, give
    E R(y,z)=alpha(y,z) R(A(y,z))+(ct-alpha(y,z)) R(B(y,z)),
    alpha=dta (z+1/2)/D(y,z).
On the zero set of D use the polynomial continuation; below D is bounded away from zero. The signed combination is essential; separately taking absolute values of the two original terms loses it.

Let Omega be the union of {(x,U(x)):0<=x<=1}, {(U(x),V(x)):0<=x<=1}, and [0,1/4]^2. A maps Omega into its first curve. B maps the first curve to the second, maps the second to the square, and preserves the square. On the first curve D=(7+5x)/16 and (z+1/2)/D=(12+12x)/(7+5x)<=2. On the second D=3/16 and the ratio=(8+4x)/3<=4. On the square D>=3/16 and z+1/2<=3/4, so ratio<=4. Hence D>=3/16 everywhere on Omega, and 0<=alpha<=2t/3. Since ct=t/3,
    |alpha|+|ct-alpha| <= t <1.
Thus E is contractive for the restriction sup seminorm on Omega (no claim on the entire square [0,1]^2). In particular every E^k has restriction norm at most t^k.

Define S P(y,z)=(P(U(z))-P(V(y)))/D(y,z), K R(z)=(z+1/2)R(z,U(z)), C P=P composed with U. Then ||S P||_Omega<=32/3 ||P||_[0,1], ||K R||_[0,1]<=3/2 ||R||_Omega, ||C P||<=||P||. On each finite total-degree polynomial space the previous natural-coordinate coefficient proof gives ||E||_1<=2t/3<1; thus its actual polynomial inverse is the Neumann series, and the restriction seminorm estimates are valid for that same inverse (finite-dimensional convergence and continuity of restriction). No assumption that the functional g is bounded on the restriction seminorm is needed.

## Actual interval-sup correction
The inherited identity f=h J with J=I-at C-a^2 d t^2 K(I-E)^(-1)S and Qcorr=J/(1-at) therefore gives
    ||J-I||_sup <= at+16 a^2 d t^2/(1-t),
    ||Qcorr||_sup <= (1+at+16 a^2 d t^2/(1-t))/(1-at) <353/63,
    ||I-Qcorr||_sup <290/63.
Use t<5/8 and a^2 d=1/9; the nonlinear term is <50/27, at<5/12 and 1-at>7/12. These bounds are independent of degree, and apply to complex polynomials. The actual residual identity Lformal(P)=L(P)+(c/a) h((I-Qcorr)P) is inherited, with c/a=1/2. The result is a bounded two-functional correction, not a residual-only insertion.

## Orthogonal probe implication
Let p_m be the monic degree-m orthogonal polynomial for the terminal measure, m>=1. By the pinned interval calculus ||p_m||_[0,1]<=128 m^2 4^(-m) and ||P(Z)||<=C0(m+1)^900 ||P||_[0,1], C0=6*62^60*80^450. Degree preservation of J and Qcorr gives
    ||(Qcorr p_m)(Z)|| <= (353/63)*128 C0 m^2(m+1)^900 4^(-m).
For the lower bound, the inherited coefficient-l1 estimate ||J-I||_1<4/7 on degree-m polynomials implies the leading coefficient of J(z^m) has magnitude >3/7. Lower-degree monomials cannot affect this coefficient; division by 1-at in (0,1) preserves the lower bound. The Chebyshev minimax theorem and spectral mapping (spectrum Z=[0,1]) yield
    ||(Qcorr p_m)(Z)|| >= (6/7)4^(-m).
Consequently the corrected actual insertion has m-th root limit 1/4 at n=3; the additional residual correction also has the same exponential upper scale, not necessarily a matching lower bound. This closes the previously missing interval-sup-norm bridge at n=3 only. It does not supply an arbitrary-n mixed-coordinate transform, outer trace lower bound, or improved universal C85.

## Exact controls and boundary
Run node check.js. Grid tests of the rational invariant-set inequalities and signed coefficient row estimates supplement the symbolic argument. Negative control: on the full square D(1,0)=0, so the uniform denominator bound fails; using unsigned separate terms at (U(1),V(1)) gives 5t/3>1, not contraction. No native or independent replay. The pinned C030 weighted right inverse, invariant ball, nonlinear Lipschitz 1040/4096 and arbitrary infinite-H transfer were reread; the catalogue still lists 2*, unstarred 4. PR681 merged Dec11; PR803 open claims exponent 1 by fixed K, not the exact O(log) endpoint. Targeted Feng PR search empty, nonexhaustive. No amendment-A result. C039/C048 source-specific independent admission, measured full-project host and confirmed included allowance remain required.
