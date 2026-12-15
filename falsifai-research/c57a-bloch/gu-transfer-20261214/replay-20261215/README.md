> **Later update, 15 December 2026:** [source review and proof status](PROOF_STATUS_20261215.md) supersedes the conditional assessment in this historical replay note. The claimed bound remains starred and not independently verified.

# 15 December 2026 — alternate replay supplement (conditional 57a)

Zach Sparks (falsIF.ai), GPT-6.2-assisted research. This supplement documents author-side alternate checks of the inherited premises of the [preceding scalar transfer](../README.md), which remains conditional. It is not a new catalogue record, independent third-party review, native falsIF.ai receipt, Governor release or kernel certification.

All eight vertex classes (42 disks, 97 frequency indices per class), both strip-area computations and overlap correction, Fourier strip bounds, and geometric sector and incidence checks passed in an alternate interval implementation (mpmath 1.3.0 iv, 45 dps, with exact signed integer convolution for polynomial products). The evaluated original Gu upper expression was enclosed in [0.47185674771862594210278399378109198101431320501888, 0.47185674771862594210278399378109202530438576739965], matching his result. The previous sharper conditional expression <0.471856745322 is unchanged.

Credit: Alex Gu, original equal-circumradius construction and numerical formulas, [pinned source](https://github.com/FireflySentinel/optimization-constants-llm-experiment/tree/93d0b95156ebb653abf58e8f7fa80616efc75eb7/bloch-constant), proof blob 8561257400df8024ec3f1ee680e5532a014fd0cf, checker blob ff09f8901ad426368f932b4f3d244dc227d35ace. The source is MIT licensed (copyright FireflySentinel, reproduced notice in UPSTREAM_LICENSE.txt). This supplement contains alternate/derived code and our logs, not the original Arb checker. Teng Zhang's developing-map theorem is inherited from arXiv:2610.16808v1. Source review remains incomplete. Catalogue [PR #841](https://github.com/teorth/optimizationproblems/pull/841) merged 2026-12-15 06:02:21 UTC, listing Gu's starred <0.47185675.

Replay, Python 3, mpmath==1.3.0, assertions enabled, from this directory:

```sh
python gu_bloch_iv_replay.py
python gu_bloch_vertex_iv.py P Q E5 > gu_vertex_group1.log
python gu_bloch_vertex_iv.py E7 E9 E11 Q5 Q7 > gu_vertex_group2.log
python gu_bloch_combine.py
python gu_geometry_audit.py
```

The split vertex execution avoids a per-command timeout; printed wall times vary. Original python-flint checker not run because dependency unavailable. The vertex run checks a fixed source hash and uses an outward-padded W interval from the first script; combine adds outward padding to printed vertex endpoints. Geometric near-zero tests corroborate exact face-adjacency identities explained in the audit, not numerical equality certificates. See GEOMETRY_ANALYTIC_AUDIT.md and INTERVAL_RESULTS.json for details and limitations. No new extremal construction is claimed.
