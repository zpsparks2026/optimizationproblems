# Weighted companion extension: actual Pythagorean profile and quantitative correction obstruction

Zach Sparks (falsIF.ai), 2026-12-16. Derivation and exact finite algebra with GPT-6.2. Amendment C scoped research extension. This strengthens Section 5 of [NOTE.md at the preceding immutable commit](https://github.com/zpsparks2026/optimizationproblems/blob/97519f48c581297c010c9cc10193b66d2b1fa28f/falsifai-research/c85a-exponent-two/companion-symbol/NOTE.md): its geometric and purity restrictions are unnecessary. It also gives a quantitative obstruction for the actual finite compressed Toeplitz scheme. No claim of novelty, new catalogue bound, independent/native/kernel verification or Governor release.

## 1. Exact rational pencil for arbitrary positive weights with bounded ratios

Retain the definitions of NOTE, with countable orthogonal isometries U_j on H0. Assume c_j>0 and q=sup_(j>=1)c_(j+1)/c_j<1. Define r_j=c_(j+1)/c_j, B=U_1, b=B*, t=c_1,
a=sum_(j>=1) r_j U_j U_(j+1)*,  P=sum_(j>=1) U_j U_j*.
These strongly convergent bounded sums have separately orthogonal initial and final ranges. P reduces a; a vanishes on P-perp, ||a||=q, a B=0. Direct multiplication gives
b a^k=(c_(k+1)/t) U_(k+1)* (k>=0).
Hence for |z|>q the coefficient-adjoint exterior symbol is exactly
H_a(z)=I-sum_(j>=1)c_j U_j* z^(-j)
      =I-t b(zI-a)^(-1)
      =(zI-s)(zI-a)^(-1),  s=a+t b.                    (A)
This weighted shift realization works for the actual nongeometric profile, without completeness of U_j, a chosen pure Cuntz pair, or replacing weights by asymptotics.

If r_min=inf r_j>0, define the bounded inverse-weight forward shift L=sum r_j^(-1) U_(j+1) U_j*. Then a L=P, L a=P-BB*, and
[a,B/t-L]=-(1/t) B a-BB*=-(1/t) B s.                   (B)
If r_min=0 we do not use L.

## 2. Exact extension of the connection obstruction

Suppose f,g are operator-norm analytic on the unit disc and
H_a f+H_a'=(g-lambda z^(-1)I) H_a                       (C)
on an exterior annulus q<|z|<1 (equality on a nonempty subannulus suffices by analyticity). For lambda=0 there is no solution under just q<1. For arbitrary scalar lambda the same holds if r_min>0.

Put R=zI-a, S=zI-s, T=R^(-1) f R-R^(-1). Since H_a' R=I-S R^(-1),
R T=f R-I,  S T=(g-lambda/z) S-I.
Negative Laurent coefficients give T_(m-1)=a T_m for m<=-1,
t b T_-1=-lambda s,  b a^k T_-1=0 for k>=1.
By (A)'s exact coefficient identity and the definition of P, P T_-1=-(lambda/t) B s. Since a kills both P-perp and the range of B, a T_-1=0, so the further negative coefficients vanish. This is a strong orthogonal sum calculation, not an inference of purity.

For the positive part, set X=sum_(k>=0) T_k a^k. Norm convergence follows from Cauchy bounds at any radius q<rho<1. The constant and positive coefficients of the first equation yield
f_k=T_k-a T_(k+1)+f_(k+1)a,
[a,X]=a T_0-f_0 a=I+T_-1.                              (D)
Indeed iterate the first identity at k=0 and use ||a||<rho to eliminate its remainder. If lambda=0, compress (D) by the nonzero reducing projection P and get [a|_P,PXP|_P]=I_P. If lambda!=0, subtract lambda(B/t-L) using (B) before compression to get the same forbidden identity. Wintner rules out bounded operators in either case.

For the actual Pythagorean weights of NOTE and the previous mixing note, q_j=2*4^j, a_j=2q_j/(q_j^2+1), s_j=(q_j^2-1)/(q_j^2+1), p_j=product_(h<j)s_h and c_j=a_j p_j. Direct division gives
c_j/c_(j+1)=(16q_j^2+1)/(4(q_j^2-1))=4+17/(4(q_j^2-1)).
For j>=1 this is strictly between 4 and 41/10; thus 10/41<r_j<1/4, t=16/65. All hypotheses hold for the exact actual weights and arbitrary orthogonal isometries.

By coefficient adjoints as in NOTE, (C) is exactly the requirement that w b_0 h have negative Laurent part -lambda_bar/z-k_0. Consequently no exact bounded analytic correction of that form exists for the actual fast Pythagorean distributed-feedback profile, even with arbitrary lambda-dependent coefficients. This excludes NOTE's sufficient two-bounded-symbol route for this profile, not the leading equation (L) alone or general finite D_n.

## 3. Quantitative connection obstruction

Now use the actual Pythagorean weights (the estimates also hold for 1/5<=c_1, 1/5<=r_j<=1/4, c_j<=4^(-j)). Suppose the left side of (C) minus its right side has norm at most delta on |z|=rho=3/4. Let F=max_(|z|=rho)||f(z)||. With R,S,T as above the first equation R T=f R-I holds exactly; the second has an additional error E(z) whose norm is <=delta, since ||R(z)||<=rho+q<=1. Cauchy coefficient estimates give ||E_-j||<=delta rho^j for j>=1.

The negative recurrence in the first equation remains exact; the second yields
c_j U_j* T_-1=-lambda s 1_(j=1)-E_-j  (j>=1).           (E)
The positive coefficient telescope (D) is exact independently of the error. The norm of T on |z|=rho is <=2 F+2 by the Neumann resolvent bound ||R^(-1)||<=2. Hence
||X||<=sum_(k>=0)(2F+2)(q/rho)^k<=3(F+1).
Put Y=X-lambda(B/t-L). For lambda=0 this is simply X. Set P_m=sum_(j=1)^m U_j U_j*. Equations (B),(D),(E) imply
||P_m([a,Y]-I)|| <= delta (sum_(j=1)^m (rho^j/c_j)^2)^(1/2)
                 <= 2 delta 4^m,                     (F)
because c_j>=5^(-j) and rho*5<4. This is a one-sided residual bound on the specified m ranges, not a full operator bound.

For a unit vector v in H0, let Q_m^v be the rank-m projection onto the orthonormal vectors U_j v, 1<=j<=m. The exact weighted shift has [Q_m^v,a]=r_m |U_m v><U_(m+1) v| (the other terms are zero, including P-perp). Thus
m(1-2 delta 4^m) <= |Tr(Q_m^v [a,Y])| <= r_m ||Y|| <= ||Y||/4
whenever the left side is nonnegative. In particular, for lambda=0 and 0<delta<1/16, take m=floor(log_4(1/(4 delta)))>=1 to get
                    F >= (2/3) floor(log_4(1/(4 delta)))-1.    (G)
The trace identity uses a finite-rank test projection, not a trace of the infinite identity. For general lambda one instead has 3(F+1)+|lambda|(1/t+1/r_min)>=2m. Delta=0 is excluded by Section 2. Exponentially small approximate connection error at lambda=0 forces a logarithmically divergent analytic correction budget.

## 4. Transfer to the actual finite Toeplitz compression

Suppose a fixed leading bounded analytic b_1 solves (L) of NOTE, with M_1=||b_1||_infty. This is conditional; no such solution has been established. For a varying bounded analytic correction b_(0,n), put M_(0,n)=||b_(0,n)||_infty and M=n M_1+M_(0,n). Use precisely NOTE's finite family:
D_n=P_n(n T(b_1)+T(b_(0,n))+U+K_0)P_n.
Unlike NOTE, do not assume the correction equation (S). If ||[D_n,G_n]-I||<=2^(-n), the exact full compression identity (8) and column defect (2) imply, for k=1,...,n,
|| e_-k || <=2^(-n)+(2n+6M)4^(-n),                    (H)
where e_-k are the negative Laurent coefficients of ell_0(z)=w b_(0,n) h+k_0(z). The leading -n/z coefficient cancels U's nI entry. The remaining first term of (8) is the negative correction-symbol column, up to 2M 4^(-(n+1)); the other two compression terms have bounds (2/3)M 4^(-n) and 2(n+2M)4^(-n), as previously. Every row of the remaining column is a distinct coefficient e_-k, so the full residual bound controls all first n negative coefficients.

Assume M_(0,n)=O(n); otherwise the component norm bound does not supply a linear total budget in this parametrization. On |z|=2/3, use sum c_j |z|^(-j)<=3/5, hence ||w||<=5/2 and ||h||<=8/5. Also ||k_0||<= (5/2)(3/2)(3/8)/(1-3/8)^2=18/5<4. Thus by Cauchy
||e_-k|| <=4(M_(0,n)+1)(2/3)^k  (all k>=1).
Let g_+ be the nonnegative Laurent series of ell_0, analytic on the unit disc. At |z|=rho=3/4 the negative part satisfies
||ell_0-g_+|| <=4(2^(-n)+(2n+6M)4^(-n))(4/3)^n
                +36(M_(0,n)+1)(8/9)^(n+1).            (I)
The finite geometric sum of rho^(-k) is <4 rho^(-n), and the tail uses ratio (2/3)/(3/4)=8/9. Coefficient adjoints and multiplication by H_a convert (I) to the error in (C) with lambda=0 and f=b_(0,n)^dagger. Indeed (w b h+k_0)^dagger=(H_a f+H_a') H_a^(-1), since coefficient adjoint reverses products. Since ||H_a||<=3/2 on rho, delta is at most 3/2 times the right side of (I). Consequently delta=O(n(8/9)^n), and F<=M_(0,n). From (G),
liminf_(n->infty) M_(0,n)/n >= (2/3) log(9/8)/log 4 >0.       (J)
This holds also on any unbounded subsequence satisfying the assumptions. It excludes sublinear analytic corrections to any fixed exact leading symbol at the target exponential accuracy, including bounded ones. It does NOT exclude correction budgets proportional to n, n-dependent leading symbols, or other operator constructions. It is a restriction on the actual full-residual finite family, not a lower bound on m_H.

## 5. Reproducibility and next obligation

Run node weighted_check.js. The checker uses deterministic F1009 finite weighted shift blocks (truncated partial embeddings, NOT finite Cuntz isometries), verifies rational factorization, weighted forward inverse, coefficient residue, and rank-boundary algebra, with terminal truncation explicitly retained. It checks 200 exact inequalities across 100 Pythagorean ratios. The first residue regression erroneously expected bB=I for the finite partial embedding; it failed. The final checker explicitly retains bB=P_first and deliberately rejects omission of that factor and the finite terminal defect. The infinite projection, Laurent estimates, trace dual and asymptotic transfer are justified analytically, not inferred from finite samples. See weighted_results.json. Same-agent regression is not independent verification.

No new universal A-eligible bound: C030 remains the already-listed 2* theorem (independent/native/kernel review pending); Roehrig PR803 claims exponent 1 but not the exact logarithmic endpoint. No second catalogue submission, no new NSF record. Exact source-specific native admission and execution remain outstanding. Reorient toward genuinely n-dependent leading symbols, linear-scale cross-inheritance and distributed residuals; fixed-leading bounded/sublinear corrections are excluded for the actual profile. Preserve C048/C039/C047/C030 certification and independent allocations.
