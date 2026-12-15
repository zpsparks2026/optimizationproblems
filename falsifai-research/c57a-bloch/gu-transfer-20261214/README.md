# A conditional scalar tightening of Gu's equal-circumradius Bloch construction

Zach Sparks (falsIF.ai), with GPT-6.2 assistance, 14 December 2026 (US Central). **Research note, not a catalogue submission or an established record.**

## Exact conditional claim and provenance

If the geometric/analytic construction and the numerical input bounds in Alex Gu's [pinned proof and checker](https://github.com/FireflySentinel/optimization-constants-llm-experiment/tree/93d0b95156ebb653abf58e8f7fa80616efc75eb7/bloch-constant) hold, the same classical Bloch constant satisfies

    B < 0.471856745322.

Gu's [open PR #841](https://github.com/teorth/optimizationproblems/pull/841), opened 15 December 2026 02:22:38 UTC (14 December US Central), proposes B < 0.47185675 and reports an actual evaluated upper expression of 0.471856747718626 +/- 5.80e-17. The proposed new conditional ceiling is below even the conservative lower endpoint 0.4718567477186258 of that reported expression by exactly 0.0000000023966258. It is not a rounding change to Gu's displayed bound. All underlying geometric, Fourier and projection work is Gu's; the earlier developing-map construction is Teng Zhang's. No new extremal function or newly certified geometric construction is claimed.

Gu's PROOF.md blob 8561257400df8024ec3f1ee680e5532a014fd0cf; bounds.py blob ff09f8901ad426368f932b4f3d244dc227d35ace. Only linked and summarized; no source code/data republished. Gu's repository has MIT license blob 76df7e22fe741e29e8d5832db3178cceaadf5acc.

The independent arithmetic here uses the gamma normalization upper bound 0.471861653452681784874468793612, rounded upward from the independently directed integer interval documented in [our earlier 57a note and original replay](https://github.com/zpsparks2026/optimizationproblems/tree/49f462f30be2ed2f357c32ed30cb2d9baf9c2d20/falsifai-research/c57a-bloch).

## Transfer derivation

Retain Gu's fixed t=3/400, d=(1+2 sqrt(1-9t^2/4))/3, a=(1-d)/(d t^2), b=(1-d^2-t^2)/(d t^2), using the notation of Gu's sections 5–10. The deformed face matrix for the logarithmic energy has determinant one and trace T=d+(1+t^2)/d; rotations and the choice of sign do not change its spectrum. Thus its largest eigenvalue is (T+sqrt(T^2-4))/2. The same uniform bound N>=1 holds on the undeformed region. This replaces Gu's deliberately coarse uniform bound 1.008.

Assume the following exact bounds from Gu's (12), (13), (15), (16), and section 10.3: q1+q2>0.00045706, W<0.500746, X0>0.21767, 0.086738<E0<0.086739. With g_err=10^-6*0.56375*sqrt(21) and s_err=0.000161, the right sides of Gu's (19) can be bounded directly rather than rounding to 0.00006 and 0.00014. Define

    eX=(2 sqrt(W_upper)+g_err) g_err + s_err (sqrt(W_upper)+g_err)^2/2
    eb=(1/d+t b/2)(s_err(sqrt(W_upper)+g_err)+g_err)+t(a-b/2)g_err.

Then X>X0_lower-eX and the L2 error in the projected field is at most eb, with outward arithmetic used for each factor. Let V be the gradient supplied by Gu's zero-boundary projection, satisfying <b0,V>=||V||^2=E0 (bold b0 denotes the approximating vector field, not scalar b). Cauchy–Schwarz gives <bold b,V>>=E0-eb sqrt(E0). For a test gradient -t lambda V, Gu's (5a) bounds the correction to J by

    t^2[-2 lambda (E0-eb sqrt(E0)) + N lambda^2 E0].

Choose lambda=(1-eb/sqrt(E0))/N, which is positive; this improves the coarse choice 1/N. The result is a correction at most -t^2(sqrt(E0)-eb)^2/N. Use a lower bound on sqrt(E0) and an upper bound on eb and N. The exact bound for log k is consequently

    -6t q_lower/d_upper + t^2[a_upper W_upper - b_lower (X0_lower-eX_upper)
       - (sqrt(E0_lower)_lower-eb_upper)^2/N_upper].

All products have verified signs. The transfer uses Gu's exact fixed-parameter function and test-field construction; there is no change of geometric parameter, vertex table or test-field support. Finally exp(x)<=1+x+x^2/2 for x<=0 by Taylor's theorem with negative third-order remainder. Multiply by the pinned upper bound for A. This completes the scalar implication from the listed assumptions without invoking floating-point arithmetic.

## Replay

Run python3 -B verify.py with assertions enabled (standard library only). A separate GPT-authored fixed-point BigInt interval calculation at scale 10^45 agreed, enclosing the final rational Taylor upper expression in [0.471856745320836129882808605223457787846604786, 0.471856745320836129882808605223457787846604789]. The original Fraction verifier uses independent rational endpoint algebra, exact integer square roots and adversarial comparisons against a too-tight ceiling and Gu's coarse bounds. Decimal output is display only, not a proof input.

## Evidence boundary

The newly derived scalar implication is exact, but its inputs inherit Gu's open, unreviewed PR. The full geometry, Fourier and projected-field verifier has NOT been independently executed or certified in this invocation: Python-flint is missing and the package index failed DNS resolution. The new result is therefore a conditional Stage C research note under falsIF.ai policy v1.3; do not count it as a record, submit it as established, or claim an independent replay, native verification, Lean certification, or Governor release. No new paid resource or hosted job was used. The next obligation is a lawful replay of Gu's pinned bounds.py (python-flint==0.9.0), independent review of the full upstream mathematical transfer, exact source comparison and authorized native validation; only after actual A eligibility may the starred catalogue entry be submitted. Preserve Gu's attribution.
