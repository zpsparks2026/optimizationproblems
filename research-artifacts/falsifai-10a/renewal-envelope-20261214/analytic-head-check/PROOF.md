# Scoped numerical verification supplement — real Grothendieck constant #10a

Zach Sparks, falsIF.ai; GPT-6.2 generated the independent checker and executed it on the cited source inputs. 14 December 2026. **Conditional research only, not a record submission or a full independent/native verification.**

This supplements the [six-premise renewal note](../six-premise/PROOF.md). The underlying 4D rounding profile and projected quadrature-error formula are due to G. Du, following B. Peng, arXiv:2610.24417v1 Appendix A. The renewal strategy builds on Gu's [PR 815](https://github.com/teorth/optimizationproblems/pull/815). No third-party source files or numerical arrays are redistributed here.

## Source and reproduction

Retrieve the two JSON files from the [original pinned Du repository](https://github.com/math-optimization-problems/c10a-real-grothendieck-constant/tree/ed68015ea7e61bdfcbac35adeb7af9b971d92245):
- `upper-bound-exact/certificate/c10a_v2_physical.json` (Git blob `047483ec8440c8ce7e9f420874a43bdddf065df3`);
- `upper-bound-exact/certificate/cert_exact.json` (Git blob `d004678ec512416f44a7a30973feeaa608a63425`).

The mathematical formulas checked are in Du's `PROOF.md` and the projected-error function in `upper-bound-exact/verify_c10a.py` (blob `cb290404ada6b733af3f0400b3331622a799d74e`).

```sh
node head_error.mjs /path/to/c10a_v2_physical.json /path/to/cert_exact.json
node derivative_audit.mjs
```

The head checker uses a different implementation: outward IEEE binary64 intervals, explicit representable-neighbor rounding, range-reduced positive exponential series, certified square-root bracketing, a Mills-ratio upper bound for erfc, and normalized positive recurrences rather than large factorials. It assumes the standard correctly rounded IEEE basic arithmetic operations and the original projected quadrature-error inequalities. It does not require FLINT.

For the phase sum, let a_j = (E|G|^(j+60))^2/j!, with G a standard Gaussian. The exact recurrence is a_(j+2)/a_j = (j+61)^2/((j+1)(j+2)); separate even/odd initial moments avoid large factorials. In the Mehler sum for j>=1 the m=0 normalized term is t^(-(j-1)/2)/sqrt(j). The next term is the preceding term times a sqrt((j+m-1)/t)/m, for m>=1. For j=0 the corresponding ratio is a/sqrt(mt). These identities follow by cancelling factorials. Every term is nonnegative, so upper-only arithmetic is valid for these sums. The Gaussian tail is bounded by integrating x exp(-x^2) rather than exp(-x^2) on the positive half-line, giving erfc(x)<=exp(-x^2)/(sqrt(pi)x). The reduced exponential series through degree 22 on [0,1/2] has remainder <=48/(47*2^23*23!)<10^-21. The exact binary64 pi endpoints enclose pi by alternating Machin arctangent sums. The code reuses that elementary enclosure, not the original physical arrays.

The derivative checker independently derives the Gaussian derivative polynomial by differentiating a bivariate quadratic exponential. If P is a polynomial multiplier, differentiation in the first coordinate sends P to partial_x P + (-x+r y)P/(1-r^2), and differentiation in the second sends P to partial_y P + (-y+r x)P/(1-r^2). Substituting x=y=u gives the same coefficients as the multinomial expansion of the shifted Gaussian. It verifies all 89 radial parameters and ten derivative pairs per parameter (6,230 exact coefficient equalities; 3,026 forced parity zeros), with a deliberately altered coefficient rejected. This checks the polynomial formula, not individual interval-positive-definiteness leaves.

## Actual scoped output

The fresh source-linked directed computation over all 42 frequency parameter pairs and 1,604 degrees gave E_head <= 1.467795e-15, strictly below 2e-15. Component upper bounds (rounded upward for this note): phase 4.4230e-22, alias L2 2.214020e-18, frequency L2 4.652650e-16, inner L2 7.864794e-71. The more demanding proposed ceiling 1e-15 is not certified by this calculation.

The source-linked Loewner audit also matched 890/890 envelope keys and their vector shapes, reconciling recorded binary-tree counts. That audit is a receipt/formula audit, not an independent full numerical re-execution of all leaf matrices.

**Boundary:** the physical head coefficient intervals, the remaining derivative-panel numerical magnitude computation, and complete source/admission/review evidence are separate obligations. The renewal bound K_G^R < 1.7796685580 remains conditional. No claim of full Lean/kernel verification, native falsIF.ai validation, Governor release, catalogue submission or independent review of the whole result is made. The analytic-error calculation addresses one specific numerical premise, not all the inherited Appendix A hypotheses or the full physical proof.
