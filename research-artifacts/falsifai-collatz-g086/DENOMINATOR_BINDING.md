# G086B — exact denominator retention and two-stride lattice binding
Zach Sparks, falsIF.ai; GPT-6.2 candidate generation. 2026-12-12 UTC. Conditional structural deduction; not a native receipt or an amplitude record.

## 1. Exact local-time denominator identity

Use the rational lift and rank notation of G086A; in particular every y_i has the same reduced denominator delta, coprime to 6. For any 1<=ell<m, choose signed t nonzero with ell congruent to t*s mod m, put r=|t|, and let b=(r*k+sign(t)*ell)/m, an integer. For t>0, j=rho^r(i) with j=i+ell-m*sigma_i. Iteration of the lifted recurrence gives 2^K y_j=3^r y_i+F for an integer F and K=(rk+j-i)/m. Thus K+sigma_i=b and
  2^K g_j=(2^b-3^r)y_i-F.
For t<0, i=rho^r(j), K=(rk+i-j)/m=b+sigma_i and
  2^b g_j=(3^r-2^b)y_j+F.
Here 1<=b<=2r since 3/2<k/m<2 and 0<ell/m<1. The integer C=|2^b-3^r| is nonzero and <4^r. Multiplication by powers of two and addition of an integer cannot change an odd reduced denominator. Multiplication by C reduces a denominator delta exactly by gcd(delta,C). Consequently every g_j has the same reduced denominator
  delta_g=delta/gcd(delta,C) > delta/4^r.
No independence, height bound, ordering, or probabilistic assumption is used. In particular this holds for every qualifying short return in G086A, even if some gap is zero.

## 2. Full-shift inverse and a second exact divisibility constraint
Put h=gcd(m,ell), n=m/h and w=ell/h. Each of the h orbits of the backwards shift j -> j-ell mod m has n positions and w wraps. Write j_0=j, j_{v+1}=j_v-ell mod m and S_v=sum_{u<v}1_[j_u<ell]. Iterating 2^[j_v<ell] y_{j_{v+1}}=y_{j_v}+g_{j_v} gives
  (2^w-1)y_j=sum_{v=0}^{n-1}2^S_v g_{j_v}.
The shift inverse is unique over rationals. For integer g, integrality of this quotient for one anchor in each orbit is necessary and sufficient for every y to be integral: the inverse denominator divides the odd 2^w-1 and propagation by powers of two preserves integrality in that ring. For rational g, multiplying by delta_g proves delta/delta_g divides 2^w-1. The physical lift return also gives delta divides D=2^k-3^m, so
  delta/delta_g divides gcd(D,2^w-1,C).
This is an exact full-lattice binding, not merely parity or small-prime testing. A factor-free exclusion of hidden denominators is gcd(D,C)=1, computed via modular exponentiation modulo C, without constructing D. If g is integral under this condition then y is integral. The reverse implication is automatic; a reconstructed integer y must still meet all physical f_i=1+e_i, valuation, eligibility and least-period constraints.

## 3. Two independent short returns bind the entire denominator
For two qualifying short returns (ell_i,t_i), put b'_i=(t_i*k+ell_i)/m, signed. If a positive divisor q of delta divides both C_i then 2^(b'_i)=3^(t_i) mod q, using inverses for negative powers (q coprime to 6). Eliminating both bases gives 2^Delta=3^Delta=1 mod q where
  Delta=b'_1*t_2-b'_2*t_1=(ell_1*t_2-ell_2*t_1)/m.
The bounds ell_i<m^(5/8), |t_i|<=m^(3/8) imply |Delta|<2, and Delta is integer. If the two pairs are nonparallel, Delta=+/-1, hence q=1. Prime-power comparison using section 1 therefore gives
  lcm(delta_g1,delta_g2)=delta.
Thus simultaneous integrality of the two independent stride signals is equivalent to full lifted integrality, with no omitted prime factors. A single qualifying return is guaranteed by G086A; TWO independent ones are not guaranteed. If all available pairs are parallel, the determinant argument does not apply. Do not assume a second short independent return or make a universal integer-cycle claim.

## 4. Quantitative barrier for the rational family
G085 constructs a conditional exponentially large rational family at a hypothetical exceptional clock and shows, under Lambda>(2m)^(-14), that a fraction less than 2^(-m/64) has delta<=2^floor(7m/16). For every remaining family member, section 1 and r<=m^(3/8) imply for ALL qualifying strides simultaneously
  delta_g>2^(floor(7m/16)-2r)>2^(3m/8)
at m>=2^32768, because m/16>1+2m^(3/8). Thus even the strict ordered gap geometry of G086A can coexist with exponential reduced denominators; those rational members cannot mimic integer stride integrality. This does not exclude the exceptional small-denominator portion, nor prove the clock exists. No stronger logarithmic premise than G085 is needed for this particular retention bound. It is a barrier and binding theorem, not a closure proof.

## 5. Review scope
These are exact elementary consequences of the rational return and shift identity; compare Lagarias 1990, Halbeisen–Hungerbuehler 1997, G080 shift norm and the credited Woods et al. rank stencils. No novelty claim. G086A's structural estimates and G077/G085 dependencies remain conditional pending native admission and external review. Section 1–3 algebra does not require the exceptional logarithmic rate except where the short-return bounds are used to force determinant +/-1. A mixed-sign ordered integer gap orbit alone is not necessarily a physical Collatz orbit; retain the m=5 countercontrol in G086A. For 3x-1 and 5x+1 the affine forcing and/or multiplier differ, so the physical application is not asserted. No divergent-orbit conclusion. Next seek an actual integer-specific constraint on the bounded-residual lift after this exact denominator binding, not another geometric-only exclusion.
