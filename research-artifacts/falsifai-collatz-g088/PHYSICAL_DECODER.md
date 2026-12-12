# G088B — exact binary physical recognition from a second stencil
2026-12-12 UTC, Zach Sparks / falsIF.ai, GPT-6.2 source-level theorem candidate. No native execution or record. Unlike G087's conditional narrow geometry, the recognition theorem itself is elementary and does not require an exceptional rate, height estimate or Rhin.

Let m>=2, 1<=s<m, gcd(m,s)=1, rho(j)=j+s mod m, k=2m-s, d_j=(k+rho(j)-j)/m in {1,2}. For 1<=ell<m define V=U_ell, (Vx)_j=2^[j<ell] x_(j-ell mod m), Delta=V-I, and (Ax)_j=2^d_j x_rho(j)-3x_j. These operators on m-vectors over Q satisfy AV=VA. The exact identity is d_j+[rho(j)<ell]=[j<ell]+d_(j-ell mod m). This last equality is the one used in the calculation A(Vx)_j=2^(d_j+[rho(j)<ell]) x_(rho(j)-ell mod m)-3*2^[j<ell]x_(j-ell mod m)=(VAx)_j. No dependence on sign or size of the temporal return.

Work in the ring R of rationals with odd denominator, and interpret residues mod 2 in R. V^m=2^ell I, so Delta has exact inverse
  Delta^(-1)=(I+V+...+V^(m-1))/(2^ell-1).
It preserves R, has nonnegative entries, and maps strictly positive vectors to strictly positive vectors. For any h in R^m with h>0, there is exactly one y=Delta^(-2)h in R^m, positive. No enormous cycle denominator D is needed to test the physical forcing.

## Linear-time parity decoder
For j increasing from 0 to m-1, define p_j in {0,1} by
  p_j = ( h_j mod 2 + (p_(j-2ell) if j>=2ell else 0) ) mod 2.
Put e_j=1-p_j and f_j=2-p_j=1+e_j.

The following are NECESSARY AND SUFFICIENT for y=Delta^(-2)h to be the positive rational physical lift with odd states x_j=y_j/2^e_j and exact accelerated 3x+1 exponents v_j=d_j+e_rho(j)-e_j:
  (i) Ah=Delta^2 f exactly over Q at every rank;
  (ii) v_j>=1 at every rank.
If the G077 physical eligibility scope is required, also impose e_0=0 and e_j=0 for j>=347m/500. These are additional guards, not necessary for arbitrary rational physical cycles. The theorem does not assert least integer period if the rational orbit is repeated; gcd(m,s)=1 makes rho a single cyclic clock, and least period of the states is a separate check.

Proof: modulo 2 the wrap multiplication by 2 vanishes, and Delta^2=(V-I)^2 is I+V^2. Thus h_j mod2=y_j mod2+(y_(j-2ell) mod2 if j>=2ell else 0). This triangular identity uniquely recovers y parity p_j, without any assumption that y is integer. A physical lift has y=2^e x with x odd in R, so y parity is 1-e; this makes the decoded binary f mandatory. If physical, Ay=f and commutation give (i); v>=1 gives (ii).

Conversely decode p, and take the unique positive y=Delta^(-2)h. Its parity equals p by the same triangular identity. By AV=VA and invertibility, (i) implies Ay=f exactly. For e_j=0, y_j is odd, so x_j=y_j odd. For e_j=1, y_j is even; condition (ii) gives d_j+e_rho(j)>=2. Since y_rho(j) is divisible by 2^e_rho(j) in R, Ay=f gives 3y_j+2=2^d_j y_rho(j)=0 mod4, hence y_j=2 mod4. Therefore x_j=y_j/2 is odd in R. Dividing Ay=f=2^e_j by 2^e_j yields
  2^v_j x_rho(j)=3x_j+1.
As x_rho(j) is odd and v_j>=1, v_j is precisely the 2-adic valuation of 3x_j+1 in R, not just a chosen exponent. This proves the equivalence. By iteration, the common reduced denominator of y divides 2^k-3^m (nonzero since k,m positive), hence is odd and coprime to 3. No false claim that a rational physical lift is integral. 

Explicitly Delta^2 f=V^2 f-2Vf+f. For 2ell<m and unmarked wrap sources this gives G087B's narrow forcing, but the test works for ANY ell, including 2ell>=m: compute V twice (possibly two wraps), not a single-wrap assumption. Runtime O(m) local parity and exact bounded-coefficient arithmetic operations on the supplied h; O(m) bits for p, no factorization or 2^k-3^m construction. This is an exact complete rejection test for binary physical forcing directly on the second signal, not a new proof of existence or integrality. If h is integer and ell=1, Delta inverse is integral because 2^ell-1=1, hence a passing h really would produce a positive integer cycle. For general ell, integer h can have rational inverse: integer y iff any one reconstructed y coordinate is integer once (i) holds (common denominator); equivalently check divisibility of [(I+...+V^(m-1))^2 h]_j by (2^ell-1)^2 for one j. Or use G087's coprime two-return multipliers and simultaneous first-gap integrality. Neither is implied by (i)/(ii) alone.

## Why this matters / exact controls
G087C's relaxed integer h=(11,10,8,7,6), m=5,k=8,ell=1, has true inverse y=(489,426,371,323,281) and forcing (17,14,11,9,9). The parity decoder yields e=(0,1,0,0,0), f=(1,2,1,1,1), so Ah != Delta^2 f and it is rejected. This directly closes the *recognition* gap identified in G087C, not the conjecture. A distinct rejection for (ii) alone must be found/tested: raw affine binary lift f with parity but invalid v can have y even divisible by 4, e=1 then x not odd. Such cases must not pass. Positive rational examples do not establish exceptional integer clocks. A passing integer h at ell>1 is not an integer-cycle proof unless the explicit denominator test passes. We will preserve these negative controls and exact same-actor local tests.

Prior art: elementary inverse of a cyclic weighted shift and 2-adic parity are standard. Related G087A/B and Woods et al. aiXiv:2612.00005v1 rank stencils and reconstruction. No novelty or priority claim. For 3x-1, 5x+1 the congruence and f relation must be rederived; a passing signal under the present theorem refers only to this physical positive 3x+1 lift. No divergent-orbit implication. 
