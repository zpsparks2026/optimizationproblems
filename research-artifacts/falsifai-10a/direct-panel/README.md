# Direct original-certificate panel replay — conditional supplement

**Zach Sparks · falsIF.ai · December 11, 2026.** GPT-6.2 assisted with derivation and implementation. This is a supplement to the [December 10 conditional research note](https://github.com/zpsparks2026/optimizationproblems/blob/07e9dff93d7e5c815aebb05cc34bce0d4b4ca650/research-artifacts/falsifai-10a/README.md). It is not a claimed established record, a catalogue submission, peer review, a new native receipt, or a Governor release. The endpoint remains frozen at $K_G^{\mathbb R}<1.779706022902$, conditional on the cited upstream enclosures and the actual original-file replay passing.

## What changed

The previous replay imported Uyar's 48 ceilings, grouped over 16 of Peng's original panels. The new route reads the original versioned Peng certificate directly. It no longer requires Uyar's grouped numerical data or an independent match against those 48 group values. We retain credit to Ren for the five-variable construction, Peng for the certificate and universal transfer (Proposition 3.1), and Uyar for the analytic far-tail method and cutoff. See [Peng, arXiv:2610.24417v1](https://arxiv.org/abs/2610.24417v1), [Uyar, DOI 10.5281/zenodo.24852153](https://doi.org/10.5281/zenodo.24852153), and the earlier note for the continuation, tail, and universal transfer arguments. No third-party source or raw endpoint arrays are redistributed.

Let $I_i=[i/2048,(i+1)/2048]$ and let $B_i$ be the upward integer rounding of the published positive rational ceiling on the modulus of the fourth angular derivative throughout $I_i$. For $0\le i<768$, the direct near-energy majorant is
$$
 E=\sum_{i=0}^{767}B_i^2w_i,\qquad
 w_i=\begin{cases}1/2048 & i<448,\\
 (5/32)[A((i-447)/320)-A((i-448)/320)] & 448\le i<768,
 \end{cases}
$$
where $A$ is the exact rational antiderivative of the squared degree-23 cutoff from the earlier note. It follows by integrating the pointwise bound against the nonnegative squared cutoff. All 320 transition subweights are evaluated in rational arithmetic; grouping 16 adjacent weights telescopes exactly to the earlier 48 weights. Each far-transition panel $J_j=[j/512,(j+1)/512]$, for $112\le j<192$, is the union of $I_{4j}$ through $I_{4j+3}$. Thus its zeroth-derivative bound may be the smaller of the guarded Cauchy estimate and $\max_{4j\le i<4j+4}B_i$. The higher derivative estimates, cutoff product rule, and Fourier-tail transfer are unchanged. Both operations are monotone in the supplied panel caps. If all original ceilings are below the old integer group caps, the new calculation is no worse; the new calculation tests the actual caps directly even without that group hypothesis.

The source gate checks original byte counts and SHA-256 pins from the published inventory, 41 rational preprocessing coefficients and strict norm, 404 coefficient rows and parity, the exact coefficient head/allowance checksum, the original gamma checksum, all 2048 circle endpoints and the exact original $Q_4$ sum. It computes outward integer caps for the first 768 panels. It then verifies the SHA-256 of the actual Node replay script, executes a private copy, and separately checks the returned rational near, far, gamma, and frozen endpoint comparisons in Python. The original physical witness and interval enclosures are imported from Peng's published construction; file checks and arithmetic consistency are not an independent regeneration of the Arb producers or a full Lean proof.

## Run on the original source

Use Python 3.10+ and Node.js 18+. Obtain the three original files from their versioned author source, not from this branch:

```sh
mkdir -p originals
for file in physical.json certificate.json circle_bounds.json; do
  curl -fL "https://arxiv.org/src/2610.24417v1/anc/$file" -o "originals/$file"
done
python source_gate.py --self-test
python source_gate.py --peng-dir originals
```

The three expected hashes are in the script and the author's [inventory](https://arxiv.org/src/2610.24417v1/anc/inventory.json). The production command fails closed on an original-byte, schema, arithmetic, or source-script mismatch. The two scripts must be placed together. No additional Uyar data download is required for the production command.

## Executed tests and limitations

On December 11 the exact committed replay module was actually executed as a Node filesystem CLI (not an emulated wrapper), using a **synthetic fixture** obtained by expanding each of Uyar's 48 group ceilings into 16 repeated values and using the published head scalar and preprocessing polynomial. This is a regression test, not possession or replay of the original 768 circle entries. The 768 weights telescope over all 48 groups, seven shared arithmetic outputs match the earlier public replay, and the exact Python-to-Node source-hash-bound subprocess reproduces all 12 output fields. On the group-expansion fixture the near/far ceilings are 0.00001730440325 and 0.00000057010658. The exact frozen endpoint comparison is positive. One synthetic increase of 1000 in the first panel exceeds its prior group ceiling yet still passes the frozen comparison; this tests the direct-panel fallback, not the actual source values.

Two valid synthetic certificate schemas pass, 19 malformed source/certificate fixtures fail, four adversarial direct arithmetic inputs fail, seven forged result or replay-source mutations fail, and the actual CLI rejects missing arguments and missing files. See OS_TEST_RESULTS.json for exact scope, arithmetic output, and measured runtime. The original Peng file downloads failed in the local environment; **the production command has not yet been executed on the actual three hash-pinned files**. Human contributor review remains pending. Native falsIF.ai campaign checks are scoped finite/interface checks, not full certification of this corollary; no new native receipt or Governor approval is claimed. This remains a conditional public research artifact and is not to be counted as a catalogue or NSF record.
