# Executable source supplement for the scoped feature result
December 15, 2026 UTC. Both attached ZIPs contain independently authored falsIF.ai replay code and generated numerical hashes/manifests, not an upstream repository export or raw third-party data. Both uploaded Git blob hashes equal the locally measured Git blob hashes exactly.

| File | SHA-256 | Git blob |
|---|---|---|
| feature_generator_sources.zip | d6d5b8c69f99b4f3b056b44a00d762d0195540930d7ddc5cd97bc28c79774d16 | 5ad7746df3e059167c815afba7775353e6c7cc23 |
| independent_review_sources.zip | ae92cc87be01f7d2432aa72d8be2d1c1286e6b9fe342cd84157d06778bb318cd | 01222236d9fda1bab39509624f75d5c510fff4da |

Requirements: Python 3 with NumPy and threadpoolctl, g++ with C++20/OpenMP, MPFR shared library libmpfr.so.6 (verified locally 4.2.2). Use ordinary correctly rounded binary64 dot/FMA and directed MPFR operations as described in REVIEW.md. Use 2 CPU threads and approximately 3 GiB RAM and 1 GiB free disk. The historical source generator and factor hashes are validated before replay. Compare physical constants with the pinned upstream source by link in REVIEW.md.

From the directory containing both ZIPs, the following sequence reconstructs the finite Feat binary, checks its digest, independently reassembles both parities and runs the separate direct MPFR enclosure check. This is the feature-only replay, not the full head/tail certificate. The generator and independent scripts were executed locally; the historical assembler and merge were executed in prior evidence, not rerun in this invocation because the archived Feat was present. End-to-end replay from this precise public packaging has not been executed separately.

```sh
unzip feature_generator_sources.zip -d previous-source
unzip independent_review_sources.zip -d independent
python independent/recover_factor_grid.py previous-source previous-source/factors
(cd previous-source && OPENBLAS_NUM_THREADS=2 python assemble.py 0 && OPENBLAS_NUM_THREADS=2 python assemble.py 1 && python merge_feat.py)
echo 'cff94b9e5878fe8075af42ba99534eeddf5790d1056e8b9eb6a98ab492d9cb47  previous-source/Feat_full_le64.bin' | sha256sum -c -
OPENBLAS_NUM_THREADS=2 python independent/reassemble_balanced.py previous-source previous-source/factors 0 result0.json
OPENBLAS_NUM_THREADS=2 python independent/reassemble_balanced.py previous-source previous-source/factors 1 result1.json
g++ -O3 -std=c++20 -fopenmp independent/direct_feature.cpp -Wl,-l:libmpfr.so.6 -o direct_feature
./direct_feature previous-source/Feat_full_le64.bin 2 > feature_intervals.tsv
```

Current execution checked 72 factor hashes, 2,258,432 feature intervals, 4,516,864 endpoints, 256 exact dot controls and 240 direct full-grid selected quadratures. Logs/results remain in owner archive identified in REVIEW.md. Neither the 724 MB raw factors nor any upstream dataset is redistributed. Category C: no new established Grothendieck bound or catalogue submission.
