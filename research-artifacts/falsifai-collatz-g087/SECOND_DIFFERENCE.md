# G087B — a second-order companion signal and exact power-denominator binding
December 12, 2026. Zach Sparks / falsIF.ai; GPT-6.2 source-level candidate. Depends on G087A and inherited G086A/G077/G078 geometry; not a new native receipt or record.

## A tighter elementary return guard
For the same clock, 41/100<s/m<42/100. Indeed 2^158<3^100<2^159 (exact integer checks), and if k/m>=159/100 then Lambda>=m/100 ln(2^159/3^100)>=m/(100*2^159)>m^(-7/5). For |t|=1,...,7, the distance of t*s/m to the nearest integer is at least 1/20, by checking these seven rational intervals. As ell1/m<m^(-3/8)<1/100, the primitive first return has r1>=8. The asymmetric companion of G087A therefore satisfies
  ell2/m <= 1/r1 + ell1/(2m) < 13/100,
  ell2/m > 1/(2r1), |t2|<=r1/2.
In particular 2ell2/m<26/100<153/500; every wrap source of BOTH displacements ell2 and 2ell2 is unmarked.

## Positive, strictly ordered, narrow second difference
For any integer displacement 0<L<m, define U_L y at terminal rank j as 2^[j<L] y_((j-L) mod m), and Delta_L=U_L-I. U_ell^2=U_(2ell) when 2ell<m, and the exact G086A clock commutation holds for all these shifts:
  2^d_j (U_L y)_rho(j)=3(U_L y)_j+(U_L f)_j.
Set ell=ell2, r=|t2|, h=Delta_ell^2 y. Then
  2^d_j h_rho(j)=3h_j+E_j,
  E=U_(2ell) f-2U_ell f+f.
If j<ell, both wrap sources are unmarked and E_j=f_j-2 in {-1,0}. If ell<=j<2ell, E_j=2-2f_(j-ell)+f_j in {-1,0,1,2}. Else E_j=e_(j-2ell)-2e_(j-ell)+e_j in {-2,-1,0,1,2}. Also sum_j U_L f=sum_j f+L for each L=ell,2ell because the wrap sources are unmarked. Therefore sum_j E_j=0 EXACTLY.

Let c=2^(ell/m), B2=X0(c-1)^2. Under the G086A z assumptions the second difference is
  h_j=2^(-j/m)[c^2 z_(j-2ell mod m)-2c z_(j-ell mod m)+z_j].
Since one backwards shift is r actual temporal edges in a signed direction, the one- and two-shift z changes have magnitude <=r and <=2r. The error against B2*2^(-j/m) is at most
  Q2=(m/2)(c-1)^2+2c(c+1)r
     <= (m/2)(c-1)^2+6r1,
using c<2 and r<=r1/2. Because c-1>=ell/(2m)>1/(4r1), X0>m/(2A Lambda)>m^(12/5)/(2A), and r1<=m^(3/8), each of the following is strict:
  B2/(8m)>m(c-1)^2,
  B2/(8m)>m^(7/5)/(256 A r1^2)>12r1.
For the first, m^(2/5)>16A; for the second, m^(11/40)>3072 A. Both follow from m>=2^32768 and A<=97/20. Therefore B2/(4m)>2Q2. As in G086A, ideal adjacent gaps exceed B2/(4m), twice the ideal minimum minus the ideal maximum is at least B2/(2m), and the ideal minimum exceeds B2/2. It follows that
  h_0>h_1>...>h_(m-1)>0, max(h)/min(h)<2.
This is a positive, strictly rank-ordered, narrow auxiliary cycle with bounded mixed forcing and ZERO total forcing. For delta=1 its m values are distinct integers. It is not the original Collatz cycle and does not itself yield contradiction.

The companion relation gives ell/m<3/(2r1) and c-1<=ell/m. With the inherited X0<(97/90)m/Lambda,
  B2<(97/40)m/(Lambda*r1^2).
Moreover Q2/(m/(Lambda*r1^2)) <= (9/8)Lambda+6 Lambda*r1^3/m < 1/2 (use Lambda<m^-7/5, r1<=m^3/8, m>=2^32768). Thus the exact convenient height bound max h<3m/(Lambda*r1^2) holds. No claim that this height is below m.

## Exact integrality test at arbitrary stencil power
For a return pair, use the pointwise signed coefficient S and positive M from G087A: M Delta_ell y = S y + I, where I is an integer vector, |S|=C=|2^B-3^r|, and M is a power of 2 or 3. Delta_ell has integer coefficients, so for every positive integer q, induction gives
  M^q Delta_ell^q y = S^q y + I_q, I_q an integer vector.
The common denominator delta is coprime to M. The exact reduced denominator of each component of Delta_ell^q y is therefore
  delta_q = delta/gcd(delta,C^q).
This identity is valid for all q independently of any geometry or size guarantee. The two G087A coefficients C1,C2 are coprime; for any positive q1,q2, gcd(C1^q1,C2^q2)=1 and lcm(delta_(q1,1),delta_(q2,2))=delta. Thus integrality at a single common terminal rank of the FIRST gap in direction 1 and the SECOND difference in direction 2 is equivalent to full original integrality, while both signals are positive strictly decreasing with ratio<2 under the inherited assumptions. The same exact binding holds for higher powers but higher-order strict ordering is not asserted. This is not merely a small-divisor test.

## Scope and limitations
No new original amplitude endpoint, exceptional clock existence, cycle exclusion, divergent orbit result or record. The standard lattice completion and shift-operator induction are not novelty claims. G086A/G077/G078 geometric inputs remain unqualified; native full-project certification is still needed. Supplementary toy controls intentionally include clocks far from the exceptional-rate regime; they test exact algebra, not the universal geometric bound. The use of repeated differences is related to rank stencils of Woods et al., aiXiv:2612.00005v1, and denominator relation lattices in rStation paper245 v3 (https://rstation.ai/problems/collatz/papers/245/v3); no claim that these prior works proved or did not prove the specific conclusion. For 3x-1 and 5x+1 the physical lift and logarithmic height hypotheses require separate proofs. Next: exploit simultaneous first/second integral narrow signals with zero signed forcing in the second signal; do not assert that zero forcing sum alone proves nonexistence.