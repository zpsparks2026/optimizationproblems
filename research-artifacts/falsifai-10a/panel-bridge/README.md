# Energy-to-panel bridge — conditional research supplement

Zach Sparks · falsIF.ai · December 11, 2026. GPT-6.2 assisted with the mathematical argument, exact computation and preparation.

**Class C conditional disclosure.** Not an established record, a catalogue submission, an independent verification, a full kernel proof, or a native/Governor release. The frozen candidate remains $K_G^{\mathbb R}<1.779706022902$.

This supplement connects the 70 previously reconstructed mixed-energy finite intervals and analytic allowances to all 768 individual rounded continuum-panel ceilings in [fresh-panel/gate_input.json](../fresh-panel/gate_input.json). It removes the earlier dependence on Ali Uyar's grouped numerical ceilings from the panel calculation. It does not regenerate the upstream energy inputs.

## Exact checks

Let $S=2^{80}$, $B=2^{384}$, $D=10^8$. For each energy row, let $c/D$ be the candidate ceiling, $h/S$ the upper endpoint of the finite interval, and $u/B$ the analytic allowance, where $u$ is the maximum of the reported total and the sum of the three individually rounded spatial, frequency and translate upper bounds. The strict check is $cSB-hDB-uDS>0$. All 70 rows pass, with exact key coverage across radii .81,.83,.85,.87,.89 and the 14 mixed derivative orders $1\le p+q\le4$. The numerical inputs are our own independently reconstructed derived outputs and candidate ceilings (not original Peng ancillary arrays).

The angular bound uses Peng's equations (5.4), (5.8), and (5.12). Define $A_j(\theta)=\sum_k p_k k^j e^{ik\theta}$. Factoring the unit-modulus auxiliary phase from the fourth-order mixed chain coefficient leaves a polynomial $J_{pq}$ in $A_1,\ldots,A_4$. Its coefficients arise from ordered compositions of 4 with weights $4!/(p!q!\prod a_i!)$. The derivative identity $A'_j=iA_{j+1}$ gives the midpoint values of the first derivative and an absolute upper bound on the second derivative by the product rule. For panel midpoint $t$ and half-width $d$, use $|J(\theta)|\le |J(t)|+d|J'(t)|+d^2\sup|J''|/2$. A corresponding autocorrelation bound for $|P|^2$ bounds the radius on the entire closed panel. Nonnegative power series give convex and increasing energy functions, so the upper secants between the certified grid ceilings bound them. Summing the 14 products with the factor $\pi/2$ gives the panel majorant. All interval arithmetic uses directed integers at scale $10^{28}$; Machin's formula and Taylor remainders enclose trigonometric values.

For every panel, the new checker requires exact equality of the upward-rounded integer majorant with the already published individual cap, not merely comparison with a loose grouped cap. All 768 rounded caps and all 768 scaled radius/majorant pairs match the previous reconstructed data exactly. Six mutated inputs were rejected, including a one-unit decrease and a one-unit increase in an individual published cap (the latter is an identity control, not a violation of the mathematical upper bound). See RESULTS.json.

## Reproduce

From this directory, with Node.js 18+:

```sh
node panel_bridge.mjs ../fresh-panel/gate_input.json fresh_all70.tsv FRESH_ANALYTIC_ALLOWANCE.json
node ../direct-panel/direct_replay.mjs ../fresh-panel/gate_input.json
```

The first program pins the exact Git blob identities of all three inputs; the second is the earlier conditional direct tail calculation. The new panel core was executed in a JavaScript isolate on the actual inputs and on adversarial variants; the standalone OS CLI has not been executed for this supplement. The prior direct downstream CLI has an actual OS receipt in ../fresh-panel/OS_RECEIPT.json.

## Provenance and limits

The exact preprocessing coefficients reproduce Bo Peng, [arXiv:2610.24417v1](https://arxiv.org/html/2610.24417v1), Table 3 (CC BY 4.0), using Junyu Ren's five-variable construction. Ali Uyar's [localized tail argument](https://doi.org/10.5281/zenodo.24852153) remains the basis for the far-tail transfer. No Uyar grouped values, Peng ancillary arrays, or third-party source code are redistributed here. The included energy and allowance files are derived numerical evidence from our own prior finite evaluator and exact allowance calculation, with provenance in the private campaign: source commit 1ca78b0a4bdcbdc545c86a066c9f68cc2e42e620; source blobs 81846e984b1c2f2a72be554a9899988bc96b775d and 8ed6c8ee21080cc6670bd18af07d62c13dc45c91. A private source reference is not a public reproducible producer. The final proof still requires the complete lawful executable producer packet and its universal analytical linkage (or direct acquisition and replay of the original Peng witness), plus human contributor review. No new native receipt or Governor release is claimed. Do not count this supplement as an NSF record.
