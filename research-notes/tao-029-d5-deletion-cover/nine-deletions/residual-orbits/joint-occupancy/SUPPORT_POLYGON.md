# Support-polygon extension: 33 residual orbits

Date: 2026-12-15 UTC. Zach Sparks / falsIF.ai, GPT-assisted exact computation. Scoped structural theorem only. Native admission, execution, external review and full kernel proof remain pending.

Under the hypotheses of JOINT_OCCUPANCY.md, the 38 residual masks reduce to 33, explicitly listed in RESIDUAL_33.json. The five additional excluded indices in the original 73-orbit list are 8, 25, 26, 52, 54 (zero-based), representing 216 normalized masks. Combined with the first joint occupancy step, 40 of the 73 orbits (1,290 of 2,732 normalized masks) are excluded. No unrestricted kissing-number improvement is claimed.

## Exact saturated centroid

For k disjoint assigned points in cap v=n/d, the sum S satisfies v·S>=2k and ||S||²<=k(k+1). If (k+1)||n||²=4 k d², both inequalities and Cauchy are equalities, so S=2kd n/||n||². Every other point y has S·y<=k, hence
2d n·y <= ||n||².
This includes a saturated three-point triangle cap, whose sum is 2v. It requires disjoint assignments, not disjoint geometric regions.

## Support polygons

In a saturated q=0 high star group each of its two points has a support pair among the complementary matched leaves, as proved in the preceding note. In a saturated q=1 high group the zero-free point has one pair of constrained leaves; the other two points both use the remaining constrained leaf and the free leaf, with opposite free signs. To see the latter, all a=1 and each remaining point's projection is unit, vanishes on the zero-free support by orthogonality, and has its designated nonzero free coordinate. A projection on the free leaf only is a root, which is excluded; thus the remaining constrained coordinate is strictly positive in its oriented sign. Each high point is consequently s e_i+B t_j e_j+C t_k e_k with B,C>0 and B²+C²=1.

For each proposed support, substitute this expression into every retained-root inequality, each exact saturated centroid inequality from a different assigned group, and 0<=B,C<=1. This defines a compact polygon in the plane. It includes every possible high point of the specified support. Enumerate all pairs of independent boundary equations; solve their two-dimensional integer Cramer determinants, filter all inequalities by exact cross multiplication, and test squared norm. If all feasible vertices have norm²<1, or norm²=1 only on a coordinate axis, then no strictly positive point of norm²=1 belongs to the polygon. Indeed strict convexity of squared norm implies equality in a convex combination only when the constituent vertices coincide. Empty polygons are also impossible. The test may retain polygons that do not actually contain a positive unit point, so it is conservative.

For every possible matching/pair in a saturated high group, either the preceding support exclusion forbids an occupied low cap, or a necessary high point has an impossible polygon. This contradicts that group occupancy. All five closed masks have total capacity twelve and thus only one possible full occupancy pattern; the independent checker reconstructs the exact geometry and BigInt polygon determinants and verifies each. The previous proof's cap count and joint occupancy framework is unchanged.

Replay: run node replay-support.js in this directory after the first package replay. It reconstructs the 38 input masks from the pinned parent RESIDUAL_73.json and RESIDUAL_38.json, runs the search and audit, and compares exact outputs. The public source is derived from the author's previous public proof code; no third-party source data are redistributed. This is internal independent arithmetic replay, not external verification or a Governor disposition.
