# Offline reproduction of the cited-theorem certificate — 2026-12-12 UTC

Zach Sparks / falsIF.ai; GPT-6.2 author-side execution. **Conditional research supplement, not a new bound submission, human contributor review, independent external verification, kernel certification or native/Governor receipt.** The frozen six-round candidate and four-round prefix are unchanged: respectively Lambda > 2.2296496060029718 and Lambda > 2.229649606000 relative to the prior theorem/geometry and physical transfer argument. Credit Lu, LaVerdi, Linge, Romera-Paredes et al., and the earlier GPT/Claude work as in the pinned README. The original proof package is at 98b85ff2bf4cb2706125f7552cd2ae3be7fe9e29.

The previous reviewer utility failed to download its inputs owing to DNS. This time the actual pinned c3.json and short-checker bytes were obtained from their GitHub repository references and transferred privately to a local host. Git object identities and the checker SHA256 matched the immutable original inputs. No upstream source data are redistributed. The first transcription of the checker was rejected by its hash; the four final rational denominator lengths were recovered from the original and the exact checker hash was then obtained. The expected result is independently pinned by its already-published Git blob; the standalone stdout was byte-identical to it, so the local expected file was restored from that matching stdout.

Actual commands from the directory containing the three inputs and the reviewer utility:
```sh
python -I -B ordinary-short-replay.py c3.json
python -I -B reviewer_replay.py --input-dir .
```

Interpreter Python 3.13.5. Standalone execution: exit 0, 3.79 s, peak 102044 KiB; reviewer wrapper: exit 0, 5.76 s, peak 102156 KiB. The wrapper ran the exact same pinned checker in isolated mode and separately required a nonzero exit with the expected hash-rejection diagnostic for a source with one appended space. It matched every archived field (the interpreter version also happened to match). No re-optimization, source law recompilation or source ancillary replay was attempted.

| Item | Git blob |
|---|---|
| Linge c3.json at 9e6632aea4ba76622e99885651350e9079aebe4c | 1d9d4ff8c875a97d1369a4a84d3115ce37a845ab |
| ordinary-short-replay.py | 33f608b7b64b1011df85c9b3235162c092815a58 |
| SHORT_REPLAY_RESULTS.json (also actual direct stdout) | 908287b7cd43cc36f4b8ec8b5fa14d33b173b0b6 |
| reviewer_replay.py | ca377d5f896f47d66dda1cb75155f81a9f2bcf48 |
| actual wrapper stdout | af550f10b93c857b14d874b73d4403f9a598cd65 |

Direct stdout SHA256: 99e97d5a316165fc26f33e23be394b6712a2d4ef275e40e7810626b3eccdd62c.
Wrapper stdout SHA256: 3e7cdb61c35dad349513dd961e8b2deed94d3a831ee3ad3bab17093ef7393985.
Checker SHA256: c05b24ac6d60c5292b23752d914dad307f56370a86026cde729bb639b86da741.
Wrapper SHA256: 6869152a0ee5b692ca519772b8fe38141a70ae0991e5903514b2b172fe8492e3.

The direct-score count reproduced 660 coefficients, 3654 row triples, 135/180 ordered state triples, 17/20 compatible head triples and 122/64 head bounds; all 24 price and 18 spectral inequalities and finite-dimension recurrences matched; raised-target and raised-price controls rejected. The full Appendix C table/CLI replay and 25-module Lean compilation remain outstanding. This is an author-side reproduction of a conventional proof certificate using Lu's Lemma 5.1 and geometry as prior results, not an independent proof of them. Human contributor verification required by the catalogue remains unestablished. No catalogue PR is claimed or authorized by this evidence alone. The current listed comparator on 2026-12-12 is Linge >2.2296496059* (https://teorth.github.io/optimizationproblems/constants/4a.html). NSF category remains conditional candidate.
