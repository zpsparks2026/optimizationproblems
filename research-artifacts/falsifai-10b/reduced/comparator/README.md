# Strongest source-derived comparator — conditional research supplement, 13 December 2026

Zach Sparks / falsIF.ai. AI-assisted mathematical and software work with GPT-6.2; earlier separate internal Claude review credited for its independent cover reconstruction. Credit Ali Uyar and Heilman, Jones and Malavolta for the inherited Gaussian/Hermite/Schur method, price profiles and prior bounds. **This is an attributed source-comparison/reproducibility note, not a new falsIF.ai record, independently verified theorem, or catalogue submission.**

The current reported lower endpoint of Uyar is 1.400950 (public report dated 5 December 2026). Our earlier December 9 exact replay of **Uyar's original unchanged source profiles and original moment constants** gave the stronger conditional endpoint

    K_G^C > 350239/250000 = 1.400956,

assuming the source's physical price and mathematical premises. The separate internal Claude C006 exact cover independently found a pass at the same endpoint and an atomic-grid failure at 1.400957 for this relaxation. The latter is not an upper bound on the actual constant.

On 13 December the original independently authored source-cover checker was actually re-executed against the original source data reconstructed from the pinned original file using the previously public extractor. It again returned 527 visited boxes, 264 leaves, 4,495 mixture cuts, 58,554 exact endpoint checks, minimum strict slack

    d = 271512702737487044614303/13536369708499687500000000000000000 > 0.

The source-author report, [R3_REPORT.md, Section 5 and Final replay](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/R3_REPORT.md), reports its own full exact replay at the same pinned verifier SHA-256, including all 3,173 profile-node uses and 883 majorants. It is not independent external verification, and our new execution did not rerun its physical price integrations. Our checker reuses those profiles without changing any physical cap. The source's own two-unit grid guard also yields a weaker conditional reciprocal floor of 1400950000000000/999999999971981, approximately 1.4009500000392532; this is entirely attributable to Uyar's implementation, not a new method. The stronger 1.400956 conditional comparator takes precedence for fair same-source comparison.

**Interpretation of the two prior falsIF.ai candidates:** The shortened 1.400951 candidate exceeds Uyar's printed 1.400950, but is 1/200000 below this stronger conditional same-source comparator. It is not a claim of numerical novelty or independent research priority beyond that comparator. The separately preserved 1.400960 candidate exceeds 1.400956 by exactly 1/250000, but its complete physical verification and universal proof dependencies remain open. Preserve the historical HJN lower claim 4000/2857 as attributed by Uyar and the catalogue's starred 1.4 row; do not replace historical author credit.

## Reproduction of the source-derived cover only

Obtain [Uyar's original verifier at pinned commit f1705f2ac851a82d3098014261ec5cca8ad899a8](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/142-complex-grothendieck/verify_r3.py) lawfully from the original repository. Git blob 7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc; SHA-256 c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2. Source [license](https://github.com/aliuyar1234/verified-math-bounds/blob/f1705f2ac851a82d3098014261ec5cca8ad899a8/LICENSE) applies to the original source. HJN source is linked via the original report, not redistributed. This supplement contains only the independently authored cover checker, exact result metadata and a small driver. The previously public extractor reconstructs source data on the reviewer's machine; no third-party tables, recipes, polynomials or raw integration rows are copied into this repository.

Run with Node.js:

    node verify-source-comparator.mjs /path/to/verify_r3.py
    python3 -I -B finite_transfer.py

The exact extractor and checker were executed together against the retrieved pinned bytes on 13 December; the convenience Node filesystem wrapper itself has not been executed on an external host. Its input SHA-256 and result assertions are explicit. These commands do not run the original physical integration engine, which is a separate proof premise. No claim of native falsIF.ai receipt, Governor release, Lean/kernel execution, independent external verification, or human contributor review is made.

## Conditional mathematical transfer

Use R3 Section 5 unchanged, including its original c=49.423, rho=.97748, old-profile penalty transfer, and exact Schur upper caps, and use the new exact cover slack d above. If all physical and analytic premises are valid, the scalar norm of T=P-(3707/5000)Q satisfies v <= 1/L-d uniformly over finite Gaussian dimensions, with L=350239/250000.

For the finite-matrix implication use the [finite-partition argument in the reduced proof](../PROOF.md): for complex Gaussian dimension n, p_n=(E||Z||)^2/n >= 1-1/(4n); round the unit direction in 2n real coordinates to a nearest 1/M grid and renormalize, with squared rounding error at most eta=n/(2M²). Projection onto the normalized linear vector Z/sqrt(n), and orthogonality of P and Q, give the finite-partition vector value at least B=(1+e)(1-1/(4n))(1-eta)-e where e=3707/5000, whereas the scalar phase value is at most v. At n=10^11 and M=10^12 the exact difference

    B - L(1/L-d) = 117046712532579643695036323/4947065640000000000000000000000000000 > 0

makes the strict finite-matrix implication explicit. The arithmetic in finite_transfer.py was executed and passed. The immense finite matrix is specified by the partition, not materialized. This does not remove the original physical hypotheses.

This is a conditional methods/comparator supplement only. The source-reported successful run is important provenance, but is not a receipt from our native architecture or an independent replay. Do not enter either source-derived or falsIF.ai conditional numbers as a new NSF record or new Tao catalogue submission. The shorter actual physical replay package remains linked from the parent directory; the stronger candidate must be judged against the strongest fair same-source comparator as well as the printed published bound.
