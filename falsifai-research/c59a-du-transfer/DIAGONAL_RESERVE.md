# Recycling the diagonal-dominance reserve in the degree-12 bidisc Bohr certificate

Zach Sparks (falsIF.ai), 13 December 2026. AI-assisted derivation and exact computational proof; unrefereed, asterisk requested.

**Theorem:** the standard bidisc Bohr radius satisfies
\[
K_2\ge 3028250531645374/10^{16}=0.3028250531645374.
\]
This improves Du's exact degree-12 lower bound \(2101/6938\) by \(547138901203/17345000000000000000\), and our preceding public bound \(0.3028250263087687\) by \(268557687/10^{16}\). The finite matrix construction is Du's, not a new SDP solve.

## Proof

Use the notation, finite exact certificate, Andô dilation argument, and weighted scalar transfer in [the preceding proof](README.md), public revision 6f5171c00566e7d991107f24555a750f0d825092. In particular its corrected phase-independent residual for the first shift is \(R\), with certified row diagonal-dominance margins at least \(m_i/D\), \(D=2^{62}\). Here
\[
m_i=P_{ii}-\sum_{j\ne i}(P_{ij}+Q_{ij})-2{\bf1}_{i<3}
\]
uses the pinned original nonnegative residual arrays in Du's MainData (not the phase-error arrays of the other blocks). The two-unit reserve already accounts for correcting the approximate first row of \(Z_0\). All \(m_i\) are positive; their minimum is 25195569474. Let \(s\) swap the two monomial coordinates, \(j_0,j_1\) denote the two monomial shifts, and use a sentinel \(\bot\) for truncated shifts.

Set \(d_\bot=0\), and compute integers in decreasing total degree:
\[
d_i=\min\{m_i+d_{j_0(i)},\,m_{s(i)}+d_{j_1(i)}\}-1.
\]
Both shifts increase degree until truncation, so this is well defined. Swap interchanges the two arguments of the minimum; descending induction gives \(d_{s(i)}=d_i\). The check gives \(d_0=333104571737\) for the constant monomial. All 182 inequalities \(m_i+d_{j_0(i)}-d_i>0\), \(m_{s(i)}+d_{j_1(i)}-d_i>0\) hold. Increasing \(d_0\) by one fails the strict condition.

Replace \(Z_0\) by \(Z_0+\operatorname{diag}(d_i)/D\). For either shift, the change to the residual is diagonal, with entry \((d_{j_\ell(i)}-d_i)/D\) (zero successor at truncation), since the nonzero images of monomial multiplication are distinct basis vectors. The residual remains symmetric strictly positively diagonally dominant by the inequalities above. All other Gram factors, phase cross terms and errors are unchanged; the correction preserves swap equivariance. The first row of the phase matrix retains every nonconstant coefficient and its constant entry increases by \(d_0/D\). The same nilpotence and Andô argument now yields the universal degree-12 coefficient budget
\[
B'=B-2d_0/D=2305838253366549159/2305843009213693952.
\]
Apply Section 3 of the preceding proof with \(B'\) in place of \(B\). For \(r=3028250531645374/10^{16}\) and \(t=r/(2101/6938)\), rational upper enclosures of the square roots in that formula give \(1-U(r)>4.684085505\cdot10^{-16}\). The next grid point fails this particular sufficient inequality. Therefore the majorant inequality holds for every Schur function, proving the stated lower bound. No additional extremal assumption is made.

## Reproduction and status

Use Du's original pinned source at f471853a0a46d3bf26b132b6d80ce0d8521d6351 (source and rights described in README). No original certificate data are redistributed. Run the preceding matrix checker, then the new stdlib script:
    
    node verify_matrix.mjs /path/to/BidiscBohr
    python3 verify_diagonal.py /path/to/BidiscBohr/Cert/MainData.lean

The preceding arithmetic was checked in exact BigInt components, not one standalone Node run. In this continuation the pinned MainData blob 14c8dc685b8cbd5761ccee3fd08596d329bf0c1d was retrieved and its 91 residual row margins and symmetry checked in BigInt; the descending recurrence, both shifts, swap invariance, and one-unit mutation were checked in the same actual computation. The scalar bound was separately computed using Python Fraction and integer square roots; positive slack and the next-grid failure were evaluated. The new consolidated Python file is a reproducible implementation of those computations, not a claim that it was executed end-to-end against a local checkout. The source reconstruction and prior full matrix assembly checks remain essential.

This is an openly disclosed author-side computational proof. The new result has not received claim-specific native falsIF.ai validation, Governor release, Lean kernel certification, or external independent confirmation. The finite source construction is credited to G. Du; the matrix-cube method to Abi-Farah and Kirschenman, the coefficient bound to Newman, and the dilation theorem to Andô. No claim of a new optimized SDP or global priority is made.
