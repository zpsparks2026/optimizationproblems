# Prior-art clarification — exact D5 overlap exclusions

2026-12-15 UTC — Zach Sparks, falsIF.ai; GPT-6.2 research assistance.

Uchral Nyam-Osor's preprint [A formally verified three-point bound](https://zenodo.org/records/24286088), dated 16 November 2026 (version 6; DOI 10.5281/zenodo.24286088), reports a Lean-kernel-checked theorem stating that any kissing configuration in dimension five of size at least 43 has at most five exact antipodal pairs.

The 40 roots of D5 split into 20 antipodal pairs. If a configuration contains m distinct roots of an orthogonal copy of D5, at least m-20 of these pairs must be wholly contained in the configuration. In particular, m >= 26 gives at least six antipodal pairs. Therefore, conditional only on the cited external theorem, a kissing configuration with at least 26 exact common roots has size at most 42.

This simple corollary of Nyam-Osor's earlier result subsumes the size-43 exclusions in our exact 30-root and higher-overlap geometric research notes. The detailed geometric methods and enumerations are preserved for reproducibility, not claimed as new unrestricted bounds or as priority over the earlier antipodal theorem. The narrower bounds of 40 or 41 in certain geometries require separate comparison; this corollary does not establish or refute them. The cited formal project was not independently rebuilt by us. The 176 residual classes in the most recent signed-star note describe the residual of its particular geometric method, not the residual of the stronger published antipodal constraint.

No new unrestricted record, new kernel certification, or new native falsIF.ai validation is claimed by this clarification. Research aimed at an unrestricted upper bound of 42 should address the configurations with zero to five exact antipodal pairs, rather than further size-43 exclusions for 26 or more exact common D5 roots.

