# Strict-height strengthening by fractional orthant occupancy
Zach Sparks, falsIF.ai. GPT-6.2 mathematical derivation and internal exact regression, 2026-12-15. Companion to README.md at 5f151146edb4403287fcbc1bc50d795a581b2d7a. Scoped theorem, not unrestricted record or native-certified result.

## Theorem
Under the four orthogonal antipodal anchor hypotheses of Parts I–II, let S be the number of residual points with squared normal height strictly greater than 1/2. Then

    |C| <= 40 + S.

Thus any 43-point code with these anchors requires at least THREE STRICT high points, not just three exceptional or weakly high points. In particular the entire class with at most two strict high points is excluded.

Furthermore if |C|=40+S and S>0, every nonstrict residual has all five coordinates nonzero. In the 43-point, S=3 case there must be exactly one nonstrict residual in each open full sign orthant. If equality holds and any nonstrict residual has a zero coordinate, then S=0.

## Proof
Ignore the S strict high points. Use the 32 CLOSED full sign orthants as bins; a point can be compatible with more than one bin at zero coordinates. The pair restrictions proved in Part II apply to any closed common orthant (not just an arbitrary half-open assignment). In particular:
(a) two nonstrict low points (squared height <1/2) cannot share a compatible bin;
(b) a boundary-height point (squared height=1/2) can share a bin with a low point only if the low is equatorial (normal height zero), and then the boundary point must be sparse: exactly two anchor coordinates of magnitude 1/2;
(c) two boundary-height points can share a bin only if they are both sparse with complementary supports;
(d) at most two sparse boundary points can be compatible with a bin.

Assign each equatorial residual mass 1/2 to each of its two compatible bins (its four anchor magnitudes are all 1/2). Assign each sparse boundary residual mass 1/4 to each of its four compatible bins. Assign every other nonstrict residual mass 1 to one compatible bin of its choice. By (a)-(c) every bin compatible with a point of this last kind is incompatible with every other nonstrict residual. Thus a bin containing such a point receives mass <=1. Every other bin receives at most 1/2 from an equator point plus at most twice 1/4 from sparse boundary points, also <=1. Each nonstrict residual contributes mass exactly one. Hence their number is <=32. Adding eight anchors and the ignored S strict high points proves the theorem. No discretization of real coordinates is assumed.

For equality the 32 bin masses all equal one. Any bin compatible with an equatorial or sparse boundary point must therefore have exactly one equatorial point and two complementary sparse boundary points. Suppose a sparse boundary point exists, with support J of size two and fixed signs on J in a given normal hemisphere. Its four compatible bins require four distinct complementary sparse points with all possible signs on the complementary support. Each such point in turn has four compatible bins with all signs on J, and all these bins require equatorial points. Therefore all 16 sign vectors of equatorial residuals occur. An equatorial residual requires saturation in both hemispheres; hence all 16 bins in each hemisphere have two sparse boundary points. Each sparse point contributes to four bins in its hemisphere; double-counting gives exactly eight sparse boundary points in each hemisphere. By Part III no strict high point can coexist in either hemisphere with eight boundary-high points, so S=0. The same conclusion follows if an equatorial point exists to start with, since its bins require sparse points.

If S>0, no equatorial or sparse boundary point exists at equality. Every nonstrict point is of the last kind and is incompatible with all other nonstrict points in all its compatible bins. If it had a zero coordinate, it would have at least two compatible bins, one of which receives no mass. This contradicts saturation. Hence all five coordinates are nonzero, and all 32 nonstrict points occupy distinct open orthants.

## Exact boundary control
The 40-point construction consists of the eight anchors, all 16 equatorial sign vectors (±1/2)^4, and in each normal hemisphere all four sign variants on support {1,2} and all four on support {3,4}, with magnitudes 1/2 and height ±1/sqrt(2). The attached verification checks all 780 pair dots exactly by representing a point as (a_1/2,...,a_4/2,b/sqrt(2)), so four times a dot is sum a_i c_i+2bd. It also independently tests all 32 bins have mass exactly one in this boundary example. This is an internally reconstructed known-size configuration, not a new lower-bound witness. It shows the nonstrict occupancy cap 32 is attained. No general four-orthogonal-anchor existence theorem or bound on S<=2 has been proved. In unrestricted 43-code research the previously cited Tomar and Nyam-Osor comparators remain the frontier. No claim of novelty relative to all conditional packing literature. Actual native admission, kernel certification and independent review outstanding.
