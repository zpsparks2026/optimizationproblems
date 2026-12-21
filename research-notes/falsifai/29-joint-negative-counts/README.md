# Joint signed distance-count inequalities for hypothetical 43-point kissing codes in R^5

Zach Sparks — falsIF.ai research note, December 21, 2026 UTC. Candidate generation and two local exact-arithmetic checks by GPT-6.2. Native falsIF.ai independent admission/execution, external referee verification and full Lean/kernel proof not obtained. No Governor release asserted. No unrestricted bound, catalogue entry, or novelty/priority claim.

Let X be any set of 43 unit vectors in R^5 with distinct inner products at most 1/2. For rational a>0 define K_a = number of unordered distinct pairs with inner product <= -a. The following are simultaneous necessary inequalities (decimals in subscripts are exact rationals).

| Inequality | Certified strict lower bound before integer rounding |
|---|---:|
| K_.501 - K_.99 >= 17 | 331787269/20000000 |
| K_.55 - K_.99 >= 6 | 111932053/20000000 |
| K_.6 - K_.99 >= 3 | 57290061/20000000 |
| 2 K_.501 + K_.99 >= 78 | 2*(773548199/20000000) |
| K_.501 + K_.95 >= 51 | 1005933357/20000000 |
| K_.55 + K_.87 >= 40 | 792372653/20000000 |
| 2 K_.6 + K_.87 >= 61 | 2*(303367709/10000000) |
| 2 K_.7 + K_.87 >= 26 | 2*(250749211/20000000) |
| K_.501 + K_.87 >= 51 | 503602197/10000000 |

In particular, there must be at least 17 pairs in the moderate negative band (-.99,-.501], at least 6 in (-.99,-.55], and at least 3 in (-.99,-.6]. These are not statements about exact antipodal pairs or a proof that any 43-point code exists. If K_.87 <= 5, then the same inequalities give K_.501 >= 46, K_.55 >= 35, K_.6 >= 28 and K_.7 >= 11. The graph at cutoff .87 is a matching: if y,z each have dot <= -.87 with x, decomposition along x and Cauchy-Schwarz yield y.z >= 2(.87)^2-1 = .5138 > .5.

## Proof and reproducibility

Use the classical spherical harmonic addition theorem (Delsarte, Goethals and Seidel, Spherical codes and designs, Geometriae Dedicata 6 (1977), 363–388). For normalized Gegenbauer polynomials G_k = C_k^(3/2)/C_k^(3/2)(1), the sum over all ordered pairs of G_k(x.y) is nonnegative for k>=1, and the sum for k=0 is 43^2. For each row, certificates.json specifies nonnegative rational coefficients c_k with positive c_0 and denominator 10^7. Define f(t)=sum c_k G_k(t). The checker independently constructs these polynomials as P'_(k+1)(t)/P'_(k+1)(1) from the explicit Legendre expansion. It proves strictly positive h-f on each of the three closed intervals [-1,-b], [-b,-a], [-a,1/2] with h=1+w,1,0 respectively. Sturm variations coincide at both endpoints and their values are positive. Both closed interval checks cover each discontinuity (including the more restrictive endpoint when w is negative). Therefore f(t)<1_{t<=-a}+w*1_{t<=-b} for every physical off-diagonal t, including equality thresholds.

Summing over ordered distinct pairs and using harmonic positivity gives
2(K_a+w K_b) > 43^2 c_0 - 43 f(1).
The exact strict right-hand side divided by 2 is the unscaled lower bound in the table; scale by the denominator of w before integer rounding. This proves all nine inequalities, with no grid approximation in the proof.

Run python independent.py with SymPy installed. The frozen rational input and exact checker are included here. A separate local Fraction implementation using the normalized Gegenbauer recurrence and adaptive exact Bernstein positivity checked 119 leaves, 36 D5/subset controls, and rejected a +1/1000 constant mutation for each of nine rows. The independent Sturm implementation verified all 27 closed intervals. Discovery used sampled linear programming only to propose coefficients; the final proof depends solely on the exact rational certificates and the addition theorem. No third-party data redistributed.

Integration: for a uniformly selected unordered four-subset Q of X, let C_a(Q) count its six pairs satisfying the threshold. Double counting gives E[C_a]=6 K_a / binom(43,2)=2K_a/301. Thus every integer inequality above transfers directly as a fixed-N affine moment constraint. This is not yet integrated into or optimized in the full 124-block model.

Context: prior falsIF.ai single-threshold negative-count/matching results are inherited; this is a joint signed-threshold extension, not a priority assertion. Tao's catalogue https://teorth.github.io/optimizationproblems/constants/29a.html lists 40–44; Tomar's November 12, 2026 exact-certificate preprint reports <=43 (https://aixiv.online/abs/2611.00695). Nyam-Osor's November 16, 2026 scoped result concerns >=6 exact antipodal pairs (https://aixiv.online/abs/2611.01607). None of these numerical bounds is improved here.
