# Sharp two-anchor negative-cap codegrees in five dimensions

Zach Sparks — falsIF.ai — 2026-12-19.

Research note; mathematical derivation and computational diagnostics produced with GPT-6.2. Native falsIF.ai theorem-level admission, execution, and independent external review are pending. This is a scoped local geometric theorem and four-point inequality, **not** an improved unrestricted kissing number bound, not a catalogue submission, and not a novelty assertion.

## Theorem (ordinary mathematical proof)

Let C be a finite set of unit vectors in R^5, with inner products at most 1/2 between distinct vectors. Fix distinct anchors u,v in C with t = u·v, and h in [3/5,1]. Count the other points z with u·z <= -h and v·z <= -h. If t=-1 the count is zero. Otherwise put q=2h^2/(1+t). The exact largest possible count, over codes with these two anchors, is

* 6 if q <= 1/2;
* otherwise max({0} union {k in {1,2,3,4}: q <= (k+1)/(2k)}).

In the strict version (both cross products < -h), replace the two displayed weak comparisons by strict ones. In particular at strict h=3/5, 13/20, 7/10, 18/25 and 73/100, the uniform codegree caps are respectively 6,4,3,2,2. The anchor-specific caps are often smaller. The theorem does not assume that the two anchors are adjacent in the negative-edge graph.

### Proof

If t=-1, opposite anchors cannot both have negative dot product with z. Otherwise their span has dimension two, Gram matrix G=[[1,t],[t,1]], and orthogonal complement dimension three. For a common neighbor write a=(-u·z,-v·z), and similarly b for another neighbor w. Each coordinate lies in [h,1]. Let A=a^T G^-1 a, B=b^T G^-1 b, P=a^T G^-1 b. These are the squared lengths and dot product of their orthogonal projections onto the anchor span (both projection coordinate vectors have negative sign). Residual squared lengths are 1-A and 1-B, and residual dot product is z·w-P <= 1/2-P.

For every vector a in [3/5,1]^2 both coordinates of G^-1 a are positive: the numerator a_i-t a_j is positive since t<=1/2 (when t<0 this is immediate). Thus P is increasing in each coordinate of a and b throughout this rectangle. In particular P>=2h^2/(1+t)=q. If P<=1/2 then also
P >= (3/5)(a_1+a_2)/(1+t) and P >= (3/5)(b_1+b_2)/(1+t).
Consequently t>=11/25, both coordinate sums <=5/4, and all coordinates <=13/20. The exact identity
A=(a_1+a_2)^2/[2(1+t)]+(a_1-a_2)^2/[2(1-t)]
gives A<=625/1152+1/400<3/5; likewise B. These conclusions also hold along any coordinatewise decreasing path from (a,b) to ((3/5,3/5),(3/5,3/5)), since P stays <=1/2.

If two common neighbors exist, no residual can vanish: otherwise A=1 or B=1, and the pairwise inner product equals P<=1/2, contradicting the preceding estimate. Therefore when there are at least two neighbors, normalize all residuals to unit vectors in R^3. If P>1/2 the normalized dot product is negative. For P<=1/2 put
F=(1/2-P)/sqrt((1-A)(1-B)).
For its derivative in a_i the sign is the sign of
-(G^-1 b)_i(1-A)+(1/2-P)(G^-1 a)_i.
After multiplication by 1-t^2 this is at most
-(11/40)(2/5)+(1/50)(13/20)=-97/1000<0:
indeed b_i-t b_j>=3/5-(1/2)(13/20)=11/40,
a_i-t a_j<=13/20, and P>=12/25. The same argument applies in b_i. Along the decreasing path F therefore does not decrease. Its value at the lower corner is (1/2-Q)/(1-Q), Q=18/[25(1+t)]>=12/25, so F<=1/26. Every pair of normalized residuals thus has dot product <=1/26.

For completeness, the elementary degree-two spherical-code bound in R^3 follows from f(s)=(s+1)(s-1/26). For m unit vectors r_i, the all-pairs dot-product sum is nonnegative and the sum of squared dot products is at least m^2/3: apply Cauchy-Schwarz to the three eigenvalues of the frame operator sum r_i r_i^T, whose trace is m. Hence sum f(r_i·r_j)>=(1/3-1/26)m^2. All off-diagonal summands are nonpositive, so m<=2(1-1/26)/(1/3-1/26)=150/23<7. This proves the universal cap 6 without an external numerical bound.

If q>1/2, each residual pair has negative dot product. More than four vectors in R^3 have a nontrivial affine dependence. Moving its negative coefficients to the other side expresses the same vector as two positive combinations on disjoint supports; their dot product is strictly negative, contradicting its squared norm. Thus at most four neighbors. For any positive count m, writing Z for their sum, (u+v)·Z<=-2hm, Cauchy-Schwarz and the pairwise dot bound give
4h^2 m^2 <= 2(1+t)||Z||^2 <= (1+t)m(m+1).
Equivalently q<= (m+1)/(2m). This also covers m=1 with no residual normalization required. Together these facts prove the stated upper bounds.

For sharpness choose the common anchor-plane projection p=-h(u+v)/(1+t), of squared norm q. If q<=1/2, take the six signed orthogonal unit directions in the 3-dimensional complement and form z_i=p+sqrt(1-q)r_i; distinct z_i have dot <=q<=1/2. For q>1/2 and an admissible k>=2, take a regular simplex of k unit residual directions (dimension k-1<=3). The neighbor-neighbor products are q-(1-q)/(k-1)<=1/2 precisely when q<=(k+1)/(2k). For k=1 simply choose a unit residual direction (or p alone if q=1). The constructed code consists of the anchors and these neighbors, all unit, and achieves the bound. When there are no admissible neighbors the anchor pair alone suffices. For strict inequalities, a nonempty finite set of common neighbors has a minimum height h'>h, so apply the weak theorem at h'. Conversely each strict comparison allows a sufficiently small height increment h'>h for the same construction. At h=1 no strict neighbor is possible. This proves the exact strict formula too.

## Four-point transfer

For a fixed strict negative threshold h, let e_{ij} indicate g_{ij}<-h in an N-point code, N>=4. For any unordered anchor pair p={i,j}, let c_p=sum_{z not in p} e_{iz}e_{jz}, and let M_p be the strict cap above with t=g_{ij}. For any nonnegative weight w_p=w(t) (including an interval indicator), the exact inequality w_p[(M_p-1)c_p-c_p(c_p-1)]>=0 holds; if M_p=0 then c_p=0.

For each unordered 4-subset Q and pair p in Q, let x,y be its complementary pair; a=e_{ix}e_{jx}, b=e_{iy}e_{jy}. Then the sum over Q and its six anchor pairs of
w_p[(M_p-1)(a+b)-2(N-3)ab]
is nonnegative. Indeed each common-neighbor incidence occurs in N-3 quartets, while each unordered pair of common neighbors occurs once. The sum equals (N-3) times the preceding nonnegative sum over anchor pairs. This is a valid exact four-point linear row for a physical configuration measure with unordered-quartet convention. Refine any continuous inner-product partition at the exact threshold boundaries; do not apply a sampled-bin coefficient outside its proved domain. It is not by itself a separating dual or a proof excluding a 43-point code.

For strict h=3/5, the anchor boundaries for caps 6,4,3,2,1 are respectively t>11/25, 19/125, 2/25, -1/25, -7/25. For general h use t>4h^2-1 for cap 6 and t>4h^2 k/(k+1)-1 for cap k in {1,2,3,4}, with the maximum admissible cap. Endpoints are strict; t=-1 has cap zero.

## Reproduction and provenance

Run `python3 check.py` (standard library only); compare to observed.json. The exact rational grid and rank/graph checks are diagnostics and mutation/dimension controls, not the justification of the universal theorem. The proof above is the justification. The checker was executed locally on 2026-12-19; SHA-256 of its exact source ed2af0bbe157e9c2c4a079f62c98d52e6b8525eb3eede50e47c6202847576620, output 26165ba35012e03da9ae3b5aa7e013ad54283b9ebe12db742ade53d4c48fad9a. No third-party dataset redistributed. The method is related to classical Rankin simplex/orthoplex arguments (Rankin, 1955) and Delsarte's LP method (Delsarte, Goethals and Seidel, 1977), and uses the campaign's earlier negative-edge and common-neighbor graph approach. Related earlier in-campaign scoped note: [K3,4 and four-point transfer](https://github.com/zpsparks2026/optimizationproblems/commit/715f03034ccee748714cc263d057253f821399c5). For the actual unrestricted benchmark see [Tao catalogue](https://teorth.github.io/optimizationproblems/constants/29a.html) (lists 40–44 at intake) and [Tomar's reported exact bound 43](https://www.mefyi.com/papers/kissing-numbers-five-seven/). Target remains 42; no global improvement established.
