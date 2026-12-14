# Exact fixed-cardinality correction transfer for level-2 spherical-code certificates

**Zach Sparks — falsIF.ai — December 14, 2026.** GPT-6.2 generated and checked this research note through local exact arithmetic; independent native falsIF.ai evaluation has been requested but is not yet admitted or executed. No Governor release, full kernel certification, external verification, novelty claim or improved kissing-number bound. This is a supplementary methods note.

## Context and attribution

The level-2 Lasserre framework of de Laat, Leijenhorst and de Muinck Keizer, and Tejasvi Singh Tomar's [2026 preprint and v3 certificate](https://doi.org/10.5281/zenodo.23638108), report the unrestricted upper bound 43. Tomar's [optional fixed-cardinality source](https://github.com/tejasvi/kissing-numbers-lasserre/blob/46c736df93e9fbd84a185b5b83a67930ae92526c/code/cardinality.jl) adds a correction based on standard subset-extension double counting. This note gives an exact residual-membership criterion and recovery method for such corrections. No third-party solver data or source bytes are reproduced. The optional fixed-cardinality experiment is not the published ordinary certificate; this note does not identify a flaw in the latter, nor independently replay it. The current [catalogue](https://teorth.github.io/optimizationproblems/constants/29a.html) lists 40–44; Tomar's reported 43 is the stronger comparator.

## Complete conventional transfer for the exact equality case

Let C be an N-element spherical code, N>=4. Let K be a real symmetric PSD kernel on subsets of C of size at most 2, including the empty set. Let B_k(S) be the sum over ordered J,L with J union L=S of K(J,L), where |J|,|L|<=2 and |S|=k. Thus B0=K(empty,empty). Let P_k(S)>=0 for every actual admissible k-subset (k=1,...,4). Define h_k(S)=-1_{k=1}-B_k(S)-P_k(S). For g_j on j-subsets write D_jg_j(S)=sum over j-subsets of S of g_j, for |S|=j+1.

If the correction functions satisfy
    h1=-(N-1)g1,
    h2=D1 g1-(N-2)g2,
    h3=D2 g2-(N-3)g3,
    h4=D3 g3,
then counting extensions gives sum h_k over all nonempty subsets of size at most 4 =0. Since K is PSD, the quadratic form with all-one coefficients is nonnegative. Summing over the union strata gives
    0 <= B0-N-sum P_k <= B0-N.
Thus a certificate with B0<N excludes N points and every larger code by taking subsets.

The lower corrections are uniquely determined by g1=-h1/(N-1), g2=(D1g1-h2)/(N-2), g3=(D2g2-h3)/(N-3). Substitute into h4=D3g3; each pair occurs in two triangles of a quartet and each singleton in six chains from size one to four. Equivalently, on each quartet S,
    (N-1)(N-2)(N-3) h4(S)
    + (N-1)(N-2) sum_triangles h3
    + 2(N-1) sum_pairs h2
    + 6 sum_singletons h1 = 0.
The same substitution in reverse proves sufficiency and gives the unique lower corrections. For invariant h1 constant and N=43, divide by 6:
    11480 h4 + 287 sum_triangles h3 + 14 sum_pairs h2 + 4 h1 = 0.
For polynomial strata require the identity on six independent edge variables as an exact coefficient equality; recovery then preserves degree and symmetry. The implementation checks degree <=20, univariate h2, symmetric h3, fixed N and common positive denominator. The general mathematical identity has no such degree restriction.

The arbitrary subset-order extension, including proof of the general coefficient formula and a control showing that global cancellation does not imply pointwise membership, is in [GENERAL_PROOF.md](GENERAL_PROOF.md).

## Reproducibility and certificate binding

Run on Node.js with no dependencies:
    node fixedn.js --self-test
    node binding_control.js
    node general_subset.js

The exact source was executed in a V8 isolate and the outputs are preserved in OBSERVED.json; standalone Node invocation was not separately executed. The first checker verifies 380 exact basis identities, 380 recoveries, 1579 basis evaluations, 17 rejected mutations and direct cancellation across abstract labels and the D5 construction. The general checker covers 53 combinations of N and subset order, with 7717 pointwise identity checks and 20375 exact recoveries. These finite tests exercise the code; the conventional counting proof supplies the universal assertion.

The binding control constructs a real PSD rank-one kernel with v(empty)=N, v(singleton)=-1, v(pair)=0 and K=vv^T/N. Then B0=N, B1=-2+1/N, B2=2/N and B3=B4=0. With P=0, the nonempty residuals have valid correction membership, but the ordinary uncorrected B2<=0 condition fails. Decrease only K(empty,empty) by 1/100; the nonempty residuals remain unchanged while a 2x2 principal minor becomes -1/(100N), invalidating PSD. Therefore this residual adapter must never be mistaken for a complete certificate verifier. An actual bound requires independently constructed B/P from the actual matrices, actual PSD and SOS positivity, correct physical domain, and the strict B0<N test. No actual sub-43 certificate has been produced or verified here.

## Status

This is a reproducible scoped algebraic methods result, not a catalogue entry or record. No new unrestricted upper or lower bound, no external certificate replay, no complete native or Lean proof, and no independent referee review. The existing reported unrestricted range remains 40–43.
