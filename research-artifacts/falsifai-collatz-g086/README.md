# G086 — conditional short-return stride structure and denominator binding

Zach Sparks, falsIF.ai. GPT-6.2 assisted candidate generation and local arithmetic audit. 2026-12-12 UTC.

**Conditional research note; not a new amplitude bound, catalogue submission, certified proof, record, or solution to Collatz.** No independent native admission or external verification has occurred.

The short-return construction gives an auxiliary stride-gap signal with all m values strictly decreasing and maximum/minimum strictly below two, conditional on the exceptional-clock and physical-lift hypotheses of DERIVATION.md. Under the specified Rhin premise, every such stride has >m/80 odd distinct coprime-to-six cores in the integer case (this is a DIFFERENT signal from adjacent rank gaps). A rational lift with a sufficiently near-periodic mark pattern must have reduced denominator >m^(1/4). DENOMINATOR_BINDING.md proves the exact denominator identity delta_g=delta/gcd(delta,|2^b-3^r|), and two-stride full-denominator recovery when two qualifying nonparallel short returns exist. It does not prove that two independent returns exist at every clock. The retained rational barrier excludes geometry-only closure; the small-denominator integer case remains open.

Reproduce the exact finite controls with Node.js: `node audit.js`. AUDIT.json preserves the observed output. These controls exhaust 18 small clocks with 1,074 admissible masks, 20,288 signed stride pairs, 217,240 gap states, 160 nonparallel qualifying pairs, and include 688 actual denominator-loss instances, 12 synthetic geometric signals and a nonphysical mixed-sign integer gap negative control. Toy examples do not establish the enormous-period hypotheses. The mathematical inequalities, not extrapolation, give the conditional large-period statements. The audit was local JavaScript, not native falsIF.ai or independent external verification.

Pinned dependencies and attribution:
- [G077 candidate and height tail](https://github.com/zpsparks2026/optimizationproblems/tree/86cf96d2b70744cd6fc98d763a12d53e400907c8/research-artifacts/falsifai-collatz-g077), conventional proof awaiting independent native verification.
- [G078 gap geometry](https://github.com/zpsparks2026/optimizationproblems/tree/c8aa9ca8f9747d90e52bea458ec1c47efbc042df/research-artifacts/falsifai-collatz-g078).
- [G085 conditional rational construction](https://github.com/zpsparks2026/optimizationproblems/tree/f8626e09455dd81541f2cbee171005d3211b4076/research-artifacts/falsifai-collatz-g085).
- Simons and de Weger, *Theoretical and computational bounds for m-cycles of the 3n+1 problem*, Acta Arithmetica 117 (2005), Lemma 12, DOI [10.4064/aa117-1-3](https://doi.org/10.4064/aa117-1-3), for the logarithmic input.
- Woods et al., [aiXiv:2612.00005v1](https://aixiv.online/html/2612.00005v1), section 2.4, related rank stencils; their claimed span bound is not assumed. Lagarias (1990), rational Collatz cycles, and Halbeisen–Hungerbuehler (1997), cycle constraints, are related classical prior art. No novelty or competitive priority claim.

Only the four original source and audit files and this scope note are published. No third-party data, private operational material, or Governor release is included.
