# G105 addendum — effective height improvement by the terminal 2-isogeny

Zach Sparks · falsIF.ai · GPT-6.2-assisted conventional research · December 13, 2026.

**Conditional elimination of the two-residual lane, not an unconditional Collatz or amplitude theorem.** This supersedes the at-most-one conditional residual count in README §5, while retaining its entire scope and caveats. All inherited rank/entropy, finite coverage, separation, analytic-rank and modular parametrization hypotheses remain explicit. No native admission, kernel certification, independent verification, world record or Governor release is claimed.

## 1. Exact extra divisibility on E2

In the semistable isogeny graph of README §3, if the optimal curve is at distance <=2 from E0, the constructed map already has |c_E|<=4. At distance3, the path passes through E2 and one of its two leaves, corresponding to the nonzero roots of E2. On the graph twisted back to the original E, write
E2: y^2=x(x+59^4)(x+5^4).
We prove that either leaf's dual-isogeny image over Q is contained in 2E2(Q).

For a rational point other than roots/infinity let its Kummer classes be (b1,b2,b3) of x,x+59^4,x+5^4. Each has a signed squarefree representative supported only on primes dividing products of the corresponding root differences. Indeed if v_p(x)<0, the equation forces v_p(x) even; writing x=u/w^2 with coprime u,w, any odd valuation of u-r_i w^2 must appear at another factor, hence divide a root difference. The product is square, and real points have sign pattern (+,+,+) or (-,+,-). Write b_i z_i^2=u-r_i w^2 with integer z_i; for every p at least one of w,z1 is a unit. Thus the finite residue test modulo p^e may normalize w=1 or z1=1 with p|w. Check b1*z1^2-r1*w^2 and b1*z1^2-r2*w^2 are in the respective sets b2*square and b3*square. These are exhaustive necessary conditions, not assumptions of local-to-global solubility. Root/infinity classes are checked separately using the standard extended Kummer map.

isogeny_index.py independently enumerates the finite possible triples: 64 initially; 16 after modulo 2^11, 16 after 3^7, 8 after 5^2, 8 after 59^2, 8 after 1753. The eight survivors, in sorted order, are:
    (-295,354,-30), (-295,310281,-26295),
    (-1,6,-6), (-1,5259,-5259),
    (1,1,1), (1,3506,3506),
    (295,59,5), (295,206854,17530).
Crucially either second or third coordinate equals 1 only at (1,1,1). Hence any rational point whose x+59^4 or x+5^4 is square has all three Kummer classes trivial, so lies in 2E2(Q) by the standard injective full rational 2-descent map. This does not need an assumption that every surviving class is realized. The dual of a 2-isogeny with selected kernel root r has image in the kernel of x-r squareclass, by the elementary normalized quotient formula x-image=(y'/(2x'))^2 in the shifted model (with exceptional points interpreted by Kummer). Thus either leaf's dual image is in 2E2(Q).

## 2. Factorization of the chosen Heegner point

Suppose the optimal semistable curve has distance3. Construct the map to E0 from its optimal parametrization followed by the three rational 2-isogenies. In the translation subtraction of README §3, homomorphisms commute with subtraction, and quadratic twisting preserves these isogenies. Thus the constructed map X0(N)->E factors through the original twist of that optimal leaf, then E2, E1, E. The trace defining the Heegner point commutes with all the rational homomorphisms. Let P2 be the intermediate trace point on E2(K), so its image on E is the non-torsion P_K. In particular P2 is non-torsion and is in the dual-isogeny image over K of the selected leaf. We must not silently treat P2 as rational.

The ranks of E2/Q and E2/K equal those of E by the rational isogeny, hence both are 1 under README §4. At split good primes 13 and 23, exact counts 16 and 24 bound E2(K) torsion by8. On E2 the point x=59^2*5^2,y=x*(59^2+5^2) doubles to (0,0), by the duplication formula, so order4 together with full rational 2-torsion gives rational torsion of order at least8. Thus all K-torsion is rational. For P in E2(K), sigma P-P is torsion since the rational rank exhausts the free rank; because all torsion is rational and sigma^2=1, this difference has order dividing2. Thus 2P is rational. Its Kummer classes are squares over K, so rational squares: rational Kummer classes have support only at primes dividing the root differences, i.e. 2,3,5,59,1753, whereas a nonsquare rational number that becomes square in Q(sqrt(-191)) must have squareclass -191. By the injective Kummer map over Q, 2P=2P0 for rational P0 and P-P0 is rational 2-torsion. Hence E2(K)=E2(Q).

Apply this to P2. Its selected coordinate x+59^4 or x+5^4 is square in K by the dual-isogeny formula. The same support argument implies it is square in Q. The exact table in §1 now forces P2 in 2E2(Q); therefore P_K in 2E(Q). Write P_K=2P' with P' rational non-torsion. This conclusion requires neither explicit coordinates nor identifying the optimal leaf. It is not an inference from a finite point search.

## 3. Uniform quantitative conclusion

If distance<=2, use P_K directly with |c_E|<=4. If distance3, use P' with hhat(P')=hhat(P_K)/4 and |c_E|<=8. In both cases the effective factor in Gross–Zagier height is at most 16, and the selected rational non-torsion point has
    hhat < 130416020.
All its x-squareclasses and translated-width construction remain as in README §4, because the point is rational on E. Therefore
    log2 H < 400,000,000
by the exact guards. For any stipulated clock with log2 m >= L=3,200,089,197, H<=m/100 and 6*400,000,000 < (23/25)*L. The elementary all-mask filter gives Lambda < H^6/m^5 < m^(-102/25), contradicting the inherited G090 separation at these heights. If the G091/G092 physical rank/entropy and finite coverage through L are valid, **no exceptional period remains** in the conditional amplitude lane; the earlier at-most-two then at-most-one count is sharpened to zero. This is a conditional implication on those exact premises. It does not identify an exceptional integer, independently qualify the imported premises, or prove an unconditional global bound. Divergent orbits are untouched.

Reproduce with python3 isogeny_index.py; all eight-coordinate checks, exceptional root controls, order-four identity, split-prime counts, and strengthened rational cutoff guards passed. The script also logs an exploratory E1 table; no inference depends on that table. Same-actor local exact arithmetic only. No native operator execution/admission/receipt. The remaining publication-critical obligation is independent end-to-end qualification of the earlier rank/entropy and finite separation/coverage theorem plus the exact Heegner/parametrization/height transfer, not an astronomical generator search. Native kernel validation and full independent review remain distinct. See README for sources and reproduction of the twist L-value. No novel/record claim, no new expenditure.
