# Fifth-degree algebraic exterior lower certificate (conditional density alternative)

December 13, 2026. Zach Sparks, falsIF.ai; discovery and independent-algorithm exact computations with GPT-6.2. Kevin Li retains credit for the inherited crop certificates; Alexey Kravatskiy for inherited ridge geometry. This supplement is independently authored, redistributes no external coefficient data, and is not a claimed record or a catalogue submission.

The parent public proof (pin 29c68d9bf0f1d554e4520234300db667e9aac1e1) uses the integral of f(X)=(1+sqrt(1-X))^(-4), 0<=X<=1, in [proof-moment.md](../../proof-moment.md), and the share transfer in [proof-layer.md](../../proof-layer.md). Here we replace the degree-20 positive series by a degree-five polynomial. The original preferred conditional endpoint 0.627824214429 is unchanged. This shorter alternative gives a weaker but still numerically competitive conditional endpoint **Delta_4 < 0.627824604292**, subject to the same retained universal crop and exterior geometry premises. No new crop or geometry coefficients are optimized.

## Global algebraic certificate

Let P(x) have the six rational coefficients in verify.py, in ascending power order, and Q(s) have the nine positive integer coefficients there. For every real s the exact polynomial identity is

    1-(1+s)^4 P(1-s^2) = (5s-4)^6 Q(s)/6499837226778624.

All nine coefficients of Q are strictly positive. Thus for s in [0,1], the right side is nonnegative, and division by the strictly positive (1+s)^4 proves P(x)<=f(x) for every x in [0,1] with x=1-s^2. No subdivision, numerical sampling, Taylor remainder, or derivative assumption is needed. P was discovered by fifth-order Taylor expansion about x=9/25; the displayed identity independently proves the entire required domain. Increasing its constant by 10^-15 fails at x=9/25, where equality originally holds.

## Moment and density transfer

Use the parent's regular comparison integral with D_i=T-2i/(i+1), delta=D_3, b_i=delta/D_i, and X=b_0+sum_{i=1}^3 (b_i-b_(i-1)) T_i^2 for ordered tail sums T_i of the uniform 3-simplex. Its raw moments through degree 5 are exact via the multinomial formula and

    E[T_1^(2i) T_2^(2j) T_3^(2k)]
      = 6/[(2k+1)(2j+2k+2)(2i+2j+2k+3)].

Each lower floor is delta^4/prod(D_i) times E[P(X)], valid even though the polynomial has signed coefficients, because the pointwise inequality was proved first. Use the base T=8/5 and the previously derived seven thresholds with E=1/5,2/5,3/5,4/5,23/25,26/25,27/25 and T=(40+E)/25. Drop E=1; no new geometric share premise. The pivot and concavity corner guards are rechecked exactly at each retained threshold. The [turning-simplex](../turning-simplex/README.md) certificate still supplies the continuous turning envelope. The eight floors are positive and increasing, so the nonnegative-increment layer transfer yields q=F_0+sum_i eta_i(F_i-F_(i-1)), eta_i=z_i/(3/2+2z_i). This is a cell-volume-weighted lower bound, not a pointwise floor for every flag.

Retain L=3655185507559476189842074227/1125899906842624000000000000 from [proof-universal.md](../../proof-universal.md), including all its remaining proof/reproduction obligations. Then the same saturated-cell and arbitrary-packing transfer bounds density by (pi^2/2)(1-q)/(9pi^2/8-L). The expression decreases in pi^2; the rational lower bound 314159265358979323846/10^20 is checked by Machin alternating series. The exact rational endpoint evaluates to about 0.627824604291977, strictly below 0.627824604292, which in turn is less than the pinned external provisional comparator 953508762529962502477561014205553/1518750000000000000000000000000000 (margin 144761487502477561014205553/1518750000000000000000000000000000). The external source heads at intake are unchanged: Li c575eb63575aa1634cbf98afc3a47627136a9fce, Kravatskiy d39dd19e3b43f3b48edbd3b23361ee906fb4585e. Tao catalogue still displays 0.636108 for Cohn/de Laat/Salmon, underlying 0.636107333.

## Reproduce

Run `python verify.py > result.json` (standard library), and `python independent.py > independent-result.json` (SymPy). Both were executed locally on actual rational inputs. All 48 raw moments, eight floors, six P coefficients, nine quotient coefficients, q and endpoint matched exactly. The ordered implementation uses 1,008 moment terms; direct homogeneous expansion uses 23,600 multiply-adds and factorial simplex monomial integrals, independently deriving P symbolically. The 1,008 terms are 74.5% fewer than the earlier degree-eight 3,960-term alternative and 98.95% fewer than the preferred degree-20 95,634-term route. Nine adverse checks: one polynomial mutation, its actual contact-point violation, and seven single-threshold omissions (none beats the external comparator for this fixed polynomial). These omission checks do not establish global minimality. A pilot two-node cubic Hermite search did not find a competitive route in the tested finite grid; no impossibility claim.

Executed source blob IDs: verify.py 55593510db5a11c975432bad8dc01ffa3a2aa89e; independent.py b40ed039d755cf99a921b08e93969b504dd7b230. Exact full stdout SHA-256: verify 445c4d940e3e9ff3017b49f3ba8614c3c5c171dd23ed93dc4aab651fc0725846; independent 74750691eca8aa88e5ffd57b4ab2f10273e54314e9bd04d3b962c06a53a80760.

This proves a continuous integrand inequality and computes an exterior component conditional only on the already specified comparison geometry. It is not full native falsIF.ai execution, independent external verification, full kernel proof, Governor release, or an unconditional density record. The original collector and proof package remain unchanged. Full source-to-result standalone replay of the retained crop chain and actual human catalogue review are still outstanding. No asterisked record submission is claimed.
