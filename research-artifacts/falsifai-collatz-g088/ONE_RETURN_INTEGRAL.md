# G088C — full integer recognition with one local affine return
2026-12-12 UTC, Zach Sparks / falsIF.ai, GPT-6.2 source-level candidate. This is a completion of G088B's recognition test, not an existence proof. The identities require only the physical rank clock, not an exceptional-rate estimate.

After the parity and exact binary forcing/valuation checks of G088B, write h=Delta_ell^2 y, Ay=f, with y positive rational. Assume h is an integer vector. Choose any nonzero signed t with ell=t*s mod m, r=|t|, b=(kt+ell)/m integer, B=|b|. Such a t exists since gcd(s,m)=1. Because 1<k/m<2 and 0<ell/m<1, b has the sign of t and 1<=B<=2r. For the short companion in G087, r<=m^(3/8); the following exact test does not require that bound.

For a temporal segment of r steps starting at rank u, define its affine return numerator
  F(u,r)=sum_(q=0..r-1) 3^(r-1-q) 2^(K_q(u)) f_(rho^q(u)),
  K_q(u)=sum_(v=0..q-1) d_(rho^v(u)).
Then 2^(K_r(u)) y_(rho^r(u))=3^r y_u+F(u,r). This follows by induction; no huge D needs to be formed.

At rank j let i=(j-ell) mod m, sigma=[j<ell]. For positive t, rho^r(i)=j, K_r(i)+sigma=b, and
  M=3^r, S=2^B-3^r, I_j=-2^sigma F(i,r).
For negative t, rho^r(j)=i, K_r(j)=B+sigma, and
  M=2^B, S=3^r-2^B, I_j=F(j,r).
In both cases exact substitution into the affine identity gives
  M Delta y_j = S y_j + I_j.
The sign of S is NOT assumed positive. S is a nonzero odd integer coprime to 3. In particular for t<0 the wrap is added to K, not subtracted. All I_j integers since the already decoded original forcing is f in {1,2}.

Apply Delta to this vector identity, multiply by M, and substitute the same first-order identity:
  M^2 h = S^2 y + S I + M Delta I.
Therefore, for ANY ONE selected rank j,
  y_j = (M^2 h_j - S I_j - M(2^sigma I_i-I_j))/S^2.
All quantities in this numerator are exact integers. Hence the complete original positive integer cycle recognition condition is:
  (a) positive integer h;
  (b) G088B's unique binary parity decode, exact Ah=Delta^2 f and v>=1;
  (c) S^2 divides M^2 h_j - S I_j - M(2^sigma I_i-I_j) at ONE rank j.
For the G077 scope also require the stated rank eligibility and all remaining geometric/period/amplitude hypotheses independently; these are not implied by (a)-(c).

Necessity is immediate for an integer physical lift. For sufficiency G088B reconstructs a positive rational physical lift, whose common reduced denominator divides D=2^k-3^m and is coprime to 6. Because the recurrence has integer f and multipliers 2,3 coprime to that denominator, each coordinate has the same reduced denominator. The single divisibility test makes y_j integer and thus all y coordinates integer. Their odd-state quotients are integer by the valuation guard and parity proof. Conversely, if (c) fails, the uniquely reconstructed physical rational lift is noninteger. This is a necessary-and-sufficient *recognition test*, not a necessary-and-sufficient existence theorem without the h witness. The actual cyclic period of the integer states must be checked if a least-period claim is made.

The local test needs two r-step return numerators, one for rank j and one for its shifted source i. Their bit lengths are O(r), since f<=2, d<=2 and r terms. It does not construct D or the global inverse of Delta. For a supplied G087 short-return h, the whole recognition pass is O(m) local parity/forcing/valuation operations plus O(r) local-return recurrence operations at a single rank with O(r) bits (plus the input h bit length). This is not a claim of a feasible astronomical-period scan. It eliminates the need for a *second supplied gap witness* merely to bind integrality: the second difference plus decoded original forcing and one exact affine congruence suffice. It does not replace G087's geometric two-return theorem, nor prove that any h passes.

The original G088B 17-clock exact audit tested 114304 shift cases, 1202032 parity/forcing and commutation checks each, 22084 positive physical rational signals, and 22426 positive signals with invalid valuations. G087C relaxed integer control correctly fails binary forcing. A raw binary example m=3,k=5,ell=2,mask=4 has y=(53,41,32)/5, h=(17,19,8)/5, e=(0,0,1) and v=(2,3,0): positive h and exact binary recurrence but fails (ii). The random integer h probe had 960 rejections, zero acceptances; it is a negative-control probe only. The small audited clocks found zero cases of integer h with positive physical noninteger inverse; this is NOT a proof that (c) is redundant. The local affine congruence is independent of that empirical observation. Exact local return check and denominator controls will be recorded separately.

Prior art: standard affine Collatz cycle identities (Lagarias 1990), G087B's power-denominator calculation, Woods et al. aiXiv:2612.00005v1 rank reconstruction; the substantive combination here is a direct full physical/integral recognition algorithm on the second stencil alone. No novelty claim or comparison of unmatched amplitude scopes. Not native execution. 3x-1 and 5x+1 need separate physical forcing and parity derivations; no divergence implication.
