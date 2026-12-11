# Offline archived-output replay and positive Bernstein near-energy check — 11 December 2026

Zach Sparks · falsIF.ai · GPT-6.2 assisted. Class C conditional research supplement, not a catalogue submission or confirmed record. Frozen candidate: $K_G^{\mathbb R}<1.779706022902$.

All eight previously published archived replay inputs and both drivers are now in one directory; the input blobs are unchanged. No original third-party code or unlicensed source archive is newly distributed. The physical rational parameters, derived panel ceilings, and numerical result provenance remain as documented in the [conventional packet](https://github.com/zpsparks2026/optimizationproblems/tree/e6899677c7873604a19d02739eaa3164f0e6ab73/research-artifacts/falsifai-10a/conventional) and [unified replay](https://github.com/zpsparks2026/optimizationproblems/tree/2e9b08c26a5477e5e9977b35541f66adf118d92e/research-artifacts/falsifai-10a/unified-replay). This is an offline replay of archived enclosures, not a rerun of the exhaustive pairs or full mixed-energy producer.

From this directory, after retrieving this single pinned checkout, Python 3.9+ and Node 18+ suffice:

    python3 replay_archive.py --offline-dir .
    python3 bernstein_near.py .

The first is the unchanged unified driver; the second independently integrates the near cutoff using positive Bernstein coefficients instead of the power-basis antiderivative.

## Exact independent integration

Write $B_{j,n}(t)=\binom{n}{j}t^j(1-t)^{n-j}$. Uyar's cutoff on the transition is $C(t)=\sum_{j=0}^{11}B_{j,23}(t)$: differentiating and telescoping yields $C'(t)=-23!/(11!)^2\,t^{11}(1-t)^{11}$, and $C(0)=1$. Multiplying gives $C(t)^2=\sum_{j=0}^{22}a_j B_{j,46}(t)$ with $a_j=\sum_{i=0}^{11}\binom{23}{i}\binom{23}{j-i}/\binom{46}{j}$, using zero for out-of-range indices. Every coefficient is nonnegative. The primitive of each basis element that vanishes at zero is $\sum_{k=j+1}^{47} B_{k,47}(t)/47$; the standard derivative of a Bernstein basis element telescopes to $B_{j,46}(t)$. Consequently the integral from $i/320$ to $(i+1)/320$ is a difference of exact integer numerators over the common denominator $47L320^{47}$, where $L=\mathrm{lcm}_{j=0}^{22}\binom{46}{j}$. Multiply by $5/32$ for the rescaling. The first 448 panels have weight $1/2048$. The common denominator for all 768 weights has 471 bits. The weights are strictly positive and nonincreasing, and sum to $2286243541531/7937871675840$.

The actual Git-fetched panel array and the prior power-basis exact energy agree exactly with the new integer evaluation. A separate Python execution on the manually transferred 768 caps agrees with the exact rational output and rejects four controls. The near bound remains $1707258229/10^{14}$. The full original gate file could not be transferred to the local OS, so the new CLI's pinned-file wrapper and the unchanged unified offline wrapper have not been run here on the complete bundled files. The prior integrated numerical cores were run on the actual pinned contents. No upstream energy regeneration, independent human review, new native receipt, or Governor release is claimed. The new proof concerns only the exact near integration; the analytic validity of the enclosures is not independently established by it.

Peng's published head and universal transfer are in [arXiv:2610.24417v1](https://arxiv.org/html/2610.24417v1), (4.10), Proposition 3.1. Credit Ren's five-variable construction and [Uyar's localized-tail method](https://doi.org/10.5281/zenodo.24852153). The catalogue's human contributor review requirement still applies. No NSF record count.
