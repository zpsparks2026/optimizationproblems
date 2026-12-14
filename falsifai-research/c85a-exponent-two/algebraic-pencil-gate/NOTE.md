# Algebraic-pencil obstruction to the true logarithmic commutator endpoint

Zach Sparks (falsIF.ai), developed with GPT-6.2, December 14, 2026. Scoped analytical research note, not a catalogue record, universal commutator lower bound, independent validation or kernel certification. No third-party source files redistributed.

## Provenance and objective

We study the auxiliary differential intertwiner in André Röhrig's exponent-one submission [PR 803](https://github.com/teorth/optimizationproblems/pull/803), proof pinned at [ebea777](https://github.com/AndreRoehrig/optimization-constants-certificates/blob/ebea777ed1aff946e2c7b3fcf922447d9355e315/commutator-exponent-one/PROOF.md), using Tao's block template. Our earlier [Sylvester block gate](https://github.com/zpsparks2026/optimizationproblems/tree/9cbfeeef145706418404676034f282057c7b41e1/falsifai-research/c85a-exponent-two/sylvester-block-gate) requires intersecting finite reducing blocks; the [two-level spectral gate](https://github.com/zpsparks2026/optimizationproblems/tree/4283722be0ef041ef1955908fcf2641865dc45db/falsifai-research/c85a-exponent-two/two-level-spectrum-gate) requires two scalar levels and scalar diagonal compressions. The present obstruction is different: just ONE entire affine pencil must be algebraic over the scalar rational-function field. The other pencil can be arbitrary. The quantitative version uses a global polynomial annihilator, not a local block restriction.

## 1. Exact analytic obstruction

Let A be a nonzero complex unital Banach algebra with norm of identity 1. Put U(z)=u+z v, V(z)=u+z w, W(z)=V(z)-z^2 1, with u,v,w in A. Suppose F is analytic near zero, F(0)=1, and

    U(z) F(z) = F(z) W(z).

Then neither U nor V can be algebraic over C(z). In fact the same conclusion holds for a purely formal invertible power series F with constant 1, as shown in Section 2a. Here algebraic means some nonzero scalar polynomial in x with rational functions of z as coefficients vanishes identically when x is replaced by the pencil, away from the finitely many scalar poles.

Proof. Suppose U is algebraic. Choose its monic least-degree annihilator P(z,x) in C(z)[x], of degree d>=1. The elements 1,U,...,U^(d-1) are linearly independent over C(z), as elements of the localization of the vector space of A-valued polynomials. All coefficients of these finitely many A-valued polynomials span a finite-dimensional complex vector space E. Writing them as columns in any basis of E, independence implies that a d-by-d minor is a nonzero scalar polynomial in z. Away from its finite zero set and the poles of P, these powers are therefore independent over C. At each such z the specialized P is precisely the monic minimal polynomial of U(z). Its roots are exactly the spectrum of U(z): if a root is outside the spectrum, its linear factor is invertible and can be cancelled to obtain a lower-degree relation; if a complex number is not a root, the scalar Bezout identity gives an inverse of U(z) minus that number.

By F(0)=1 and continuity, F is invertible in a neighborhood of zero. Polynomial substitution in the intertwining identity shows P(z,W(z))=0 there away from poles. Clear scalar denominators; the resulting A-valued polynomial vanishes on an open subset, hence identically (apply separating bounded linear functionals, or evaluate at finitely many distinct points and invert a scalar Vandermonde matrix). Thus P(z,W(z))=0 for every z outside the finite set of poles. Its spectrum is contained in the roots of P. For arbitrarily large positive real z outside the finite exceptional set, all roots of P lie in the disk of radius ||u||+z||v||, while the nonempty spectrum of W lies in the disk centered at -z^2 of radius ||u||+z||w||. These disks are disjoint once z^2>2||u||+z(||v||+||w||). Contradiction.

If V is algebraic, so is W, by substitution of x+z^2 in its relation. Interchange U and W in the preceding minimal polynomial argument (or use the inverse of F near zero); their spectral disks remain disjoint at large z. This proves the claim. No analytic continuation of F, trace, finite multiplicity, normality, or finite-dimensional representation of A is assumed. Only the scalar-annihilator identities continue globally.

Corollaries. If u and either v or w generate a finite-dimensional unital subalgebra, left multiplication in that algebra supplies a characteristic polynomial relation and no exact analytic F exists. The same obstruction applies if either pencil becomes algebraic in ANY nonzero unital Banach-algebra quotient: apply the quotient map to the intertwining identity and normalize at zero. In particular, in B(H), an essentially algebraic u (one whose image satisfies a scalar polynomial in the Calkin algebra) and a compact v or w are excluded. These are sufficient obstructions, not claims that all infinite-dimensional nonalgebraic pencils succeed.

## 2. Explicit quantitative obstruction in finite degree

Let n>=1. Work in A[z]/(z^(n+1)), with coefficient norm ||G||_r=sum_{j=0}^n r^j ||G_j||. This is a unital Banach algebra with submultiplicative norm, and coefficient truncation is contractive. Suppose F_0=1, ||F_j||<=M R^(-j) for 1<=j<=n, M,R>0, and

    U F - F W = delta F mod z^(n+1),   delta=(z^3/n)d/dz.

Assume U has a scalar monic degree-d global polynomial annihilator P(z,x)=sum_{j=0}^d p_j(z)x^j, p_d=1, deg p_j<=d-j, with all roots of P(z,x) in |x|<=a for |z|=r, where a>=||u||+r||v||. One example is a characteristic polynomial of a finite matrix affine pencil whose characteristic identity holds for the full operator U and whose norm on that circle is at most a. In particular a characteristic polynomial of left multiplication in a finite-dimensional unital Banach subalgebra satisfies these hypotheses. No claim that arbitrary rational minimal polynomials satisfy these degree/size bounds is needed.

Set r=R/[4(M+1)] (any smaller positive r also works), q=r/R, b=||u||+r||w||+r^2, m=max(a,b). For n>=2d,

    n <= 2 d(d+1) ((a+m)/r^2)^(d-1).                    (1)

Proof. The geometric sum gives ||F-1||_r<=M q/(1-q)<=1/3, hence ||F||_r<=4/3 and ||F^(-1)||_r<=3/2<2. The derivative estimate, using the infinite positive sum to majorize the finite one, is

    ||delta F||_r <= (r^2/n) M q/(1-q)^2 <= r^2/n.

Indeed M q<=1/4 and 1-q>=3/4. Define E_j=U^j F-F W^j. Multiplication in the truncated algebra gives the exact noncommutative telescoping identity

    E_j=sum_{k=0}^{j-1} U^(j-1-k) (delta F) W^k.

No derivative is applied to U or W in this step. Hence ||E_j||_r<=j m^(j-1) r^2/n. By the root bound and elementary symmetric functions, |p_j(z)|<=binom(d,j) a^(d-j) on the circle |z|=r. The scalar Cauchy coefficient estimate and the degree bound imply

    ||p_j||_r <= (d-j+1) binom(d,j) a^(d-j).

Since P(z,U)=0, we have F P(z,W)=-sum_{j=1}^d p_j E_j, and therefore

    ||P(z,W)||_r <= 2 d(d+1) (a+m)^(d-1) r^2/n,

using sum_{j=1}^d j binom(d,j) a^(d-j) m^(j-1)=d(a+m)^(d-1). But W=-z^2 1+u+z w, so the coefficient of z^(2d) in P(z,W) equals (-1)^d 1: for j<d the degree of p_j W^j is at most d+j<2d. This coefficient survives truncation when n>=2d. Consequently r^(2d)<=||P(z,W)||_r, which yields (1).

If the annihilator is approximate rather than exact, with ||P(z,U)||_r<=eta, the same proof gives

    r^(2d) <= 3 eta + 2 d(d+1) (a+m)^(d-1) r^2/n.        (2)

Here F P(z,W)=P(z,U)F-sum p_j E_j and ||F^(-1)||_r ||F||_r<= (3/2)(4/3)=2<=3. If eta<=r^(2d)/6, (1) holds with 4 in place of 2. This is an exact approximate-algebraicity restriction, not a finite-matrix upper-bound witness.

For a family n->infinity with uniform M,R and uniform u,v,w,a bounds, r is fixed and B0=max(2,(a+m)/r^2) can be uniformly bounded. Since d(d+1)<=4^d, (1), or the trivial n<2d case, yields

    n <= 2 (4 B0)^d,   d >= ln(n/2)/ln(4 B0).

Thus the global annihilator degree must grow at least logarithmically. This is a different hypothesis and conclusion from the intersecting-block Sylvester bound. A single fixed block dimension with many distinct characteristic polynomials does not imply a global annihilator of that degree. We do not extend (1) to arbitrary rational relations or to a relation only on a reducing block.

## 2a. Stronger formal obstruction and residual tolerance

Convergence is unnecessary for Section 1. Suppose instead F is a formal power series over A with F_0=1. Clear all scalar denominators of the nonzero least-degree rational annihilator P of U to obtain a polynomial Q(z,x). The formal identity U F=F W implies Q(z,U) F=F Q(z,W), because scalar polynomial coefficients commute with F. In the formal power series ring F has a two-sided inverse recursively (constant coefficient 1), so Q(z,W)=0 as a formal series. Since Q(z,W) is a genuine polynomial, it vanishes identically. The same large-z minimal-polynomial specialization argument gives a contradiction. The reverse direction with V algebraic uses the inverse formal series. Therefore even an unbounded formal coefficient sequence cannot solve the zero-derivative equation for an algebraic affine pencil.

More quantitatively, Q(z,W) is a nonzero polynomial by the spectral argument in Section 1, of degree at most D=max_j(deg Q_j+2j), ignoring zero coefficients. No zero-derivative formal jet with F_0=1 can satisfy the identity modulo z^(N+1) when N>=D, regardless of coefficient norms: formal invertibility in the truncated ring would force this nonzero polynomial to vanish modulo z^(N+1). For the monic, graded degree hypothesis in Section 2, D=2d and the leading coefficient is explicitly (-1)^d 1. This finite-order result is for delta=0, not the source's delta=z^3/n d/dz.

Finally, allow a genuine differential residual S=U F-F W-delta F with ||S||_r<=xi in the truncated ring, and an approximate annihilator ||P(z,U)||_r<=eta as in Section 2. Substituting delta F+S for delta F in the same telescoping identity gives the robust necessary inequality

    r^(2d) <= 3 eta + 2 d(d+1)(a+m)^(d-1)(r^2/n+xi).

Thus no approximate-algebraicity or approximate-intertwiner inference is justified without explicit error control at the exponentially small r^(2d) scale. There is a symmetric finite-degree obstruction if V rather than U has the graded annihilator: use (U+z^2)F-FV=delta F, transfer the polynomial from V to U+z^2, and use a>=||u||+r||w|| and m=max(a,||u||+r||v||+r^2). The leading coefficient is then +1 instead of (-1)^d. All norm estimates and the robust residual bound are unchanged.

## 3. Transfer, limits and next obligation

The exact obstruction also excludes a uniformly bounded sequence of finite differential solutions with uniform geometric coefficient radius if a nonzero unital norm quotient of their product algebra yields an algebraic limiting pencil. To see this, take the quotient of bounded sequences by norm-null sequences and set coefficient j to zero for n<j. Fixed-degree terms in delta F converge to zero in quotient because their factor (j-2)/n tends to zero under the uniform coefficient bound. The quotient series converges for |z|<R and satisfies the exact analytic identity, contradicting Section 1. No finite-dimensional approximations are used to infer an arbitrary-dimensional witness.

Neither the norm-product endpoint alone nor the catalogue exponent forces the auxiliary assumptions above. This does not exclude nonalgebraic pencils, nonuniform coefficient growth with a different final balancing, arbitrary three-level pencils with infinite-dimensional coefficients, or the general endpoint m_H(eps)=O(log(1/eps)). We found no new same-scope catalogue exponent bound. The conditional/scoped note is independent of whether Röhrig's complete theorem is ultimately verified; his differential template is the credited motivation. No priority/novelty claim beyond this derivation. Next investigate genuinely nonalgebraic pencils with uniform analytic coefficient control, or a different final operator template. Existing C030/C048/C039 full historical certification remains separate.

## Reproduction

Run node check.js. It uses deterministic integer polynomial matrices, tests the characteristic polynomial and leading coefficient, the exact telescoping identity and scalar coefficient estimates, and rejects missing quadratic shift, wrong telescoping sign, a deliberately too-large geometric ratio q=1/2 in the inverse estimate, and a forbidden coefficient-degree relaxation. It is supplemental arithmetic, not proof by finite sampling of the universal Banach algebra statement. Native falsIF.ai independent admission, full-scope execution, and Lean/kernel proof pending.
