# Necessary operator mixing for the companion feedback witness

Zach Sparks, falsIF.ai; analytical derivation and deterministic finite algebra regressions with GPT-6.2, 2026-12-16. Amendment C scoped negative result, not a catalogue bound or independent/native/kernel certification. Continues the [full selfadjoint dual and terminal-column witness](https://github.com/zpsparks2026/optimizationproblems/tree/735beb544ba841f55984a03e97746326768bee0b/falsifai-research/c85a-exponent-two/full-selfadjoint-dual). No claim of novelty.

## 1. Set-up

Use the same fast Pythagorean profile and G=S^(-1) F S as the preceding note. Thus G_(1,j)=c_j U_j, G_(j+1,j)=I for j<n, G V_n=0, c_j=a_j p_j, p_j=product_(h<j)s_h. The U_j are orthogonal isometries, with no completeness assumption. In particular c_j<=4^(-j), c_1<=1/4, c_2<=1/16, and, since q_j>=8,
c_j/c_(j+1)=(16q_j^2+1)/(4(q_j^2-1))=4+17/(4(q_j^2-1))<41/10.  (A)
Let D be any bounded block operator, E=[D,G]-I, eta=||E||, b_i=D_(i,1), x_j=D_(1,j). We make no exact nonterminal-column assumption.

## 2. Exact residual and cross-inheritance equations

For j<n the full matrix identity is
D_(i,j+1)=(GD)_ij+1_(i=j)I-c_j b_i U_j+E_ij.              (B)
For i>=2, (GD)_ij=D_(i-1,j); for i=1 it is sum_(k<n)c_k U_k D_kj. The terminal column gives E_(i,n)=-D_(i-1,n)-1_(i=n)I for i>=2.

Follow the second upper diagonal from x_3 to D_(n-2,n). This yields, including the n=3 empty sum,
x_3=-E_(n-1,n)-sum_(k=2)^(n-2) E_(k,k+1)
       +sum_(k=2)^(n-2)c_(k+1)b_k U_(k+1).                 (C)
Also (B) gives D_(i,2)=b_(i-1)-c_1 b_i U_1+E_(i,1) for 2<=i<n. Substituting into the top row at j=2 gives
x_3=c_1 U_1 x_2+sum_(i=2)^(n-1)c_i U_i
        (b_(i-1)-c_1 b_i U_1+E_(i,1))-c_2 b_1 U_2+E_(1,2). (D)
Summing (B) along the first upper diagonal, and using E_nn=-D_(n-1,n)-I, gives
sum_(i=1)^(n-1)c_i[b_i,U_i]=n I+sum_(i=1)^n E_ii.         (E)
In particular
n(1-eta)<=2 sum_(i=1)^(n-1)c_i ||b_i||.                   (F)
These are full operator identities; no commutation of the b_i or U_j has been assumed.

## 3. Robust exclusion of right-supported first-column coefficients

Assume only b_i U_j=0 for i!=j and 1<=i,j<n. The b_i can otherwise be arbitrary operators, not scalar coefficients. No condition on b_n is needed.

By (C), ||x_3||<=(n-2)eta. Multiply (D) on the left by U_i* for 2<=i<n. Orthogonality and the assumed vanishing cross terms give
c_i ||b_(i-1)|| <= ||x_3||+(1+c_i)eta <=n eta.
By (A) and (F),
n(1-eta) <= (41/5)n(n-2)eta+2 c_(n-1)||D||.
Consequently, if eta<=1/(20n), then
||D||>=n/(4c_(n-1)).                                    (G)
The estimate uses 1-[1+(41/5)(n-2)]/(20n)>1/2. If the nonterminal columns are exact, the sharper bound c_i||b_(i-1)||<=eta follows directly from (C),(D).

Transfer back to F. A witness D_F on the original profile transforms to D=S^(-1)D_F S, and eta<= (25/24)||[D_F,F]-I||. Right-support vanishing is unchanged by scalar similarity. For n>=8 and error <=2^(-n), the hypothesis of (G) holds. Therefore
||D_F|| ||F|| = ||D_F|| >= (6/25)n/c_(n-1) >= (6/25)n 4^(n-1).
This excludes every right-supported first-column construction at the desired linear norm scale, even when the b_i are general operators and all columns are approximate. It is not a bound on unrestricted D.

For the specific explicit witness in the preceding note, b_1=n Z U_1*/(2c_1), b_2=n Z U_2*/(2c_2), b_i=0 for i>=3, Z>=I. Its exact nonterminal columns imply U_2* x_3=c_2 b_1, and E_(n-1,n)=-x_3. Thus its residual is not merely uncontrolled: the original F residual is at least
c_2||b_1||>=n c_2/(2c_1)=126n/1025.
The scalar similarity factor on this row is 1/s_(n-1)>=1. This is a deliberate negative control for the otherwise valid partial witness.

## 4. Quantitative mixing required at any fixed linear budget

For general b_i define
L=max( ||b_1 U_2||, max_(2<=i<n)||b_i U_1||,
                         max_(2<=k<=n-2)||b_k U_(k+1)|| ),
where an empty maximum is zero. By (C),
||x_3||<=(n-2)eta+L/48,
because sum_(j>=3)c_j<=1/48. Multiply (D) by U_i*, i>=2, and bound the remaining terms:
c_i||b_(i-1)|| <= n eta+(1/48+c_1 c_i+c_2)L
                <= n eta+(19/192)L.                     (H)
Here c_i<=1/16 for i>=2. Assume ||D||<=C n with C>=0, and choose an integer J with 1<=J<=n-2, 4^J>=(8/3)C. The tail contribution to (F) from i>J is <=(2 C n/3)4^(-J)<=n/4. Use (A),(H) on the first J terms:
n(1-eta) <= (41/5)J[n eta+(19/192)L]+n/4.
For eta<=1/(40J), the remaining numerator is >=n/2, so
L >= (480/779)n/J > n/(2J).                              (I)
Thus at a fixed linear norm budget and exponentially small error, some cross-inheritance must be of order n. Equation (I) by itself does not identify the row attaining L.

Early-row localization: choose a fixed integer K>=J+1 with 4^(K+1)>=(328/15) C J and K<=n-1. Let L_K be the same maximum as L but restrict i,k to <=K. The contribution to (C) of k>K is <=(C n/3)4^(-(K+1)). For i<=J+1, all other cross terms in (D) are controlled by L_K. Thus (H) for these i becomes
c_i||b_(i-1)|| <= n eta+(19/192)L_K+(C n/3)4^(-(K+1)).
The new contribution to the first-J source sum is <=n/8 by the choice of K. If eta<=1/(80J), then
n(1-eta) <= (41/5)J[n eta+(19/192)L_K]+n/4+n/8.
The residual numerator is >=n/2 (since 1-1/80-41/400-1/4-1/8=51/100). Hence L_K>=480n/(779J)>n/(2J). For every fixed C the choices J,K are independent of n, and the conclusion holds for sufficiently large n. This establishes genuine early-row localization rather than inferring it from (I) alone.

Small o(n) perturbations of a right-supported first column cannot close the witness. These necessary conditions are independent of Fock locality and apply to arbitrary orthogonal-isometry representations. They do not prove that the required mixing suffices.

## 5. Evidence and next obligation

Run node mixing_check.js. Exact arithmetic over F1009 checks the full noncommuting identities (C),(D),(E) on deterministic arbitrary matrices and the first-column recurrence, with a deliberately omitted residual term as negative control. Exact integer inequalities check constants (A),(G),(I) and the target-error transfer. These finite calculations do not pretend to exhibit a finite-dimensional identity commutator or independently validate the Hilbert-space proof.

The accompanying prior note gives the 110n cap on all selfadjoint duals and a 42n exact partial witness. The result here excludes its simple right-supported extension and identifies required genuinely cross-supported b_i. Next investigate a bounded coupled first-column solution with order-n cross-inheritance, or use the terminal-range trace dual cap from that note. No new A-eligible universal bound, native receipt, independent verification, kernel certification, Governor release, or additional NSF record. Historical C030 2* and open Roehrig PR803 remain separate.
