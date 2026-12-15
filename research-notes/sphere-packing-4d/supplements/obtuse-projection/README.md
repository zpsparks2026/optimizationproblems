# Obtuse-simplex projection: shorter universal ridge/edge area proof

December 15, 2026 — Zach Sparks, falsIF.ai, with GPT-6.2 derivation and independent exact computation. Inherited crop certificates credited to Kevin Li; ridge geometry to Alexey Kravatskiy. This is a geometric proof simplification for the [single-share cubic candidate](../single-share-cubic/README.md), not a new numerical record or catalogue submission.

## Projection lemma (continuous, no excess-norm estimate)

At a short Voronoi vertex x, translate x to zero. The five tied site vectors v_i have common squared norm r <= T=1027/625 < 2 and v_i dot v_j <= r-2 < 0 for i != j, by separation >=2. There are exactly five affinely independent tied sites, by the previously proved rank and pairwise-obtuse argument. Also r >= 8/5 by the centroid identity.

For any nonempty subset I, minimize squared norm over conv{v_i:i in I}, obtaining w. If any barycentric coefficient is zero, say for v_j, then w is a convex combination of other vectors, so w dot v_j < 0. But the first-order projection inequality gives w dot v_j >= ||w||^2 >= 0, a contradiction. Thus w lies in the relative interior of this simplex and is the orthogonal projection of zero onto its affine hull. Since all v_i have equal norm, w is their circumcenter in that hull and its squared circumradius is r-||w||^2. This replaces the previous centered Gram/imbalance calculation for barycentric positivity.

Let J be the complement of I, of size k (we use k=1,2). For each j in J, w dot v_j <= r-2 because w is a convex combination of v_i. Put V=sum_{j in J} v_j. Then

    w dot V <= -k(2-r),
    ||V||^2 <= k r + k(k-1)(r-2) = k^2(r-2+2/k).

In particular V is nonzero and the displayed upper denominator is positive. Cauchy-Schwarz gives ||w||^2 >= (2-r)^2/(r-2+2/k). Hence the subset squared circumradius is at most

    r - (2-r)^2/(r-2+2/k)
      = 2+2/k - (4/k^2)/(r-2+2/k).

This expression increases with r on the positive-denominator domain. For a ridge triangle (k=2) and edge tetrahedron (k=1), the centroid lower bounds and this upper bound give

    4/3 <= b <= 3-1/(T-1) = 581/402 < 3/2,
    3/2 <= c <= 4-4/T     = 1608/1027 < 8/5.

These bounds prove interior pivots in the actual ridge/edge, even in the presence of other sites: any additional site tying or beating the three or four tied sites at their foot would violate the four- or five-site centroid inequality, respectively. The omitted-site argument removes the previous centered-imbalance estimate for b, the tetrahedral coefficient lower bound, and the bound 2c-b>=T from the area proof. The separate analytic turning-angle argument is retained unchanged.

## Same area share with simpler bounds

For X=(c-b)/(T-b), monotonicity in c and b (c<T) gives

    13750/49729 <= X <= 447500/596687.

Both endpoints satisfy X(1-X) > (433/1000)^2, by exact rational comparison. Concavity gives the same strict inequality throughout the full continuous interval. Thus the half-triangle at a long endpoint of a short-long edge has area greater than (433/1000)(T-b)/2, since its squared vertex radius exceeds T. The paired short half has no more area than this long half; every short half has area <=(T-b)/4 by AM-GM.

Use the retained projected-normal turning bound (>72 degrees), so a ridge has at most four short vertices and, if any, at least two distinct short-long transitions. The two long halves total at least z(T-b), z=433/1000. The other at most six short halves contribute at most 3(T-b)/2. Thus long area fraction >= z/(3/2+2z)=433/2366; all-long ridges have fraction one. Recursive coning, boundary-pivot handling and weighting by actual flag volumes are unchanged. This proves the same universal single-share statement with no new radial or angle assumptions.

## Exact independent checks and sharp radius controls

The independent Python Fraction script uses a reference-point Gram solve and exact positive pivots, rather than the analytic projection proof. It checks 33 realizable short five-site simplexes, 495 triangle/tetrahedron subfaces and 660 nested area cases. Two realizable extremal examples have all squared edges 4 except, respectively, the three edges inside the distinguished ridge triangle (3b_max) or the six edges inside the distinguished tetrahedron (8c_max/3). Both have full squared circumradius exactly T, positive-definite reference Gram, and attain the indicated subface bound. These are genuine exact controls against decreasing either universal radius maximum; an inflated z=434/1000 also fails the endpoint certificate, which is not a counterexample to a stronger geometric theorem. Finite cases are falsification checks; the proof is the continuous argument above.

The 1,728 exact assertions also reproduce the existing cubic moment transfer, eta=433/2366, and the unchanged exact conditional density endpoint <0.627821604210. No coefficient or endpoint tuning, new crop sign execution, human full review, native admission, receipt, Governor release, or Lean proof is claimed. Full common retained continuous crop/host replay and contributor review are still outstanding. The public executable 35-shard route is [here](../cross-count/HOST_REPLAY.md). Original coefficient inputs are not redistributed.
