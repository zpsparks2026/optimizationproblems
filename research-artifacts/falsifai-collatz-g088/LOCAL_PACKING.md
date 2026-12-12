# G088D — two-sided local arithmetic packing of physical second-stencil signatures
2026-12-12 UTC. Zach Sparks / falsIF.ai; GPT-6.2 candidate. Elementary exact congruence packing, with a separate conditional geometric corollary. Not native execution or a record.

Let h be any rank signal satisfying 2^d_j h_rho(j)=3h_j+E_j with integer E, common reduced denominator delta_h coprime to 6, and h_j positive and strictly decreasing in rank. Write H_j=delta_h*h_j, distinct positive integers. For integers a,b>=0, consider an anchor j and the two-sided length n=a+b departure word over the ranks rho^(-a)(j),...,rho^(b-1)(j). Its exact signature consists of the d clock and the E forcing at all these positions, with the same anchor offset a.

If two anchors i,j have identical signatures, subtract the two recurrences. For the a past steps, 2^Kminus*(H_i-H_j)=3^a*(past difference), hence 3^a divides H_i-H_j. For the b future steps, 2^Kplus*(future difference)=3^b*(H_i-H_j), hence 2^Kplus divides the anchor difference. The factors are coprime. The exact signature modulus is M=3^a*2^Kplus. In the fixed rank clock, Kplus=(bk+rho^b(j)-j)/m is either floor(bk/m) or ceil(bk/m), so every matching class also has uniform modulus
  M0=3^a 2^floor(bk/m).
No probabilistic argument or independence. If k/m>log2 3 then M0>3^n/2 (for b=0, M0=3^n). If a=b=0 the statement is just integer spacing.

For any rank interval I=[u,v] of width w=v-u and any signature class containing q>=2 anchors in I, strict ordering and the arithmetic progression modulo M give
  (q-1) M <= H_u-H_v.
Use min/max occupied ranks instead for a sharper exact test. Thus this is a local packing condition, not just a global count of distinct words. If the complete signature is all zero forcing but clocks vary, each anchor itself is divisible by M0: use the same homogeneous past/future identities with zero reference state. Therefore for any upper height Hmax with all h_j < Hmax, the number Z_(a,b) of all-zero windows satisfies
  Z_(a,b) M0 < delta_h Hmax
(including Z=0). The bound applies to the full distribution of zero windows, not just the maximal zero-run length. It is nontrivial even when signed forcing has high overall density. If Z>=1, delta_h > Z M0/Hmax. No multiplication of denominator lower bounds from separate signals without an independent coprimality statement.

## G087B conditional second-signal application
Use G087B's exact conditional second difference h=Delta_ell^2 y for the asymmetric companion ell=ell2, with first return r1 and c=2^(ell/m), B2=X0(c-1)^2 and Q2=(m/2)(c-1)^2+2c(c+1)|t2|. There h is strictly decreasing positive with |h_j-B2*2^(-j/m)|<=Q2 and max h<3m/(Lambda*r1^2). This geometry inherits G077/G078 and remains unqualified. For any q>=2 identical signatures in rank interval width w>0,
  (q-1) M <= delta_h (h_u-h_v) < delta_h (B2*w/m+2Q2).
The strict last step follows from 1-exp(-x)<x, ln2<1 and w>0. Therefore
  delta >= delta_h > (q-1)M/(B2*w/m+2Q2).
For an integer original lift, delta_h=1, so a repeated local signature whose exact modulus exceeds the local available diameter is impossible, even if the global mask has large entropy or satisfies the earlier Hamming-density restrictions. All-zero-window bound becomes
  Z_(a,b) M0 < 3 delta_h m/(Lambda*r1^2).
In particular a cluster of many homogeneous two-sided windows forces a quantitative denominator lower bound on the original cycle. This is not an all-integer-mask exclusion.

The signature is determined by original binary f and the rank geometry: E=V^2 f-2Vf+f; hence in a fixed common d/seam configuration, equality of the three binary forcing traces (rank j, j-ell, j-2ell, all taken modulo m with exact wrap weights) implies equality of E. Outside the seam when 2ell<m, E=e_(j-2ell)-2e_(j-ell)+e_j, so E=0 iff the three actual binary marks agree. At the seam use the exact V^2 expression, not the nonwrap triple rule. The parity decoder in G088B enforces these actual binary traces; an arbitrary small zero-sum E need not correspond to them. Thus the test supplies a new local restriction on repeated or clustered actual binary patterns, including masks with many global defects. It is not a proof that every physically admissible mask violates it. We preserve finite exact checks of the congruences and nonvacuous repeated-word/zero-window controls separately.

Classical repeated-factor divisibility and G086/G084 global signature counting are related; no novelty claim. The new use here is the local rank-diameter and multiplicity restriction with both 2-adic and 3-adic factors on the actual second stencil; scope and hypotheses explicit. For 3x-1 and 5x+1 the rank geometry and forcing must be separately derived; the abstract packing arithmetic is portable only with appropriate coprime multipliers. No divergent-orbit result.
