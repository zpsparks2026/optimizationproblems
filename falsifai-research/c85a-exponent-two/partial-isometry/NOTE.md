# Fixed partial-isometry obstruction and a variable-source lift

Zach Sparks (falsIF.ai), 15 December 2026. Developed with GPT-6.2. Scoped analytical research note, not a new catalogue exponent or an independently certified result. Claim-specific native admission, execution, and kernel certification pending. The finite checker is supplementary, not a proof of infinite-dimensional claims.

## 1. Deflation theorem

Let V be any fixed partial isometry on a nonzero complex Hilbert space. Then
```
inf_D ||[D,V]-I|| > 0.
```
This is a fixed-source statement, not a uniform lower bound over varying V.

Write K=ker V, M=K^perp, L=ker V*, P=P_M, Q=P_K. In M⊕K write V=[T 0; S 0], with C=(T,S)^transpose:M→H an isometry. For an integer k>=0 and E=[D,V]-I-kQ, compression of the K-column to L gives
```
||E|| >= (k+1)||P_L P_K||.
```
Indeed V annihilates K and its range is orthogonal to L, so the corresponding block of [D,V] is zero. This is a dual obstruction for arbitrary D.

If P_L P_K=0, then K is contained in ran V (closed). Since CC*=P_ran V, applying CC* to the inclusion of K gives TS*=0 and SS*=I_K. Hence T*T=I_M-S*S is a projection, T is a partial isometry and S*S=P_ker T. In particular ||S||<=1. If D=[A B; C_D D_22], then E|K=-C B-(k+1)incl_K. Premultiplication by C* yields B=-(k+1)S*-C*E|K. The M,M block of the commutator is [A,T]+BS, so exactly
```
[A,T]-I_M-(k+1)P_ker T = E_MM+C* (E|K) S.
```
Its norm is <=2||E||, regardless of ||D||. (C is the isometric column of V, not the bottom-left block of D.)

Starting at k=0, repeat on the successive initial spaces whenever the angle delta_k=||P_ker(V_k*)P_ker(V_k)|| is zero. If the first nonzero angle is at stage k, every D satisfies
```
||[D,V]-I|| >= (k+1) delta_k / 2^k > 0.
```
All compression maps and angles are determined by the fixed V, not D. A zero source on a nonzero space has angle one, so the iteration cannot discard the whole space before the first nonzero angle. If an isometric compression is reached, it may be repeated unchanged.

If all angles vanish, all positive powers of V are partial isometries. Indeed V^m=C T^(m-1) P (P here denotes the coordinate map to M); left multiplication by an isometry and extension by zero preserve partial-isometry status, giving the assertion by induction on m and the successive compressions. If V is nilpotent of least index m, the expansion [D,V^m]=sum_{j=0}^{m-1}V^j [D,V] V^(m-1-j) yields 0>=m(1-epsilon) for epsilon=||[D,V]-I||, because ||V^(m-1)||=1 (also when V=0 and m=1), and every power is a contraction. If V is not nilpotent, each power has norm one; the same expansion gives 2||D||>=m(1-epsilon) for all m. Thus epsilon>=1 in either case. This completes the fixed-source theorem, including nonseparable spaces. The argument does not require the Halmos–Wallen structural classification.

The conclusion also holds for a fixed operator similar to a scalar multiple of a partial isometry (scalar nonzero): similarity transfers the residual with at most its condition number; the zero case is immediate.

## 2. Indefinite-source consequences

For X=JH with J a selfadjoint unitary and H selfadjoint, X*X=H^2. If spectrum(H) is contained in {-a,0,a} for a>0, X/a is a partial isometry and Section 1 excludes a fixed such source. This does not exclude a varying sequence of three-valued H.

A stronger uniform result holds if H has at most two spectral values: for any D, ||[D,JH]-I||>=1. In fact H=aP+bI for an orthogonal projection P; J=2Q-I for another. Use the classical two-projection decomposition (Halmos; see Sinclair–Smith, below). On the four commuting intersections there are scalar blocks; a nonzero such block supplies a rank-one reducing compression. Otherwise on the nonzero generic summand the projections are unitarily equivalent to
```
P=[I 0;0 0],  Q=[C^2 CS; CS S^2],  S=(I-C^2)^(1/2)
```
on K⊕K, with C a positive contraction and C,S commuting. Pick unit approximate eigenvectors x_l of C for any point of its spectrum. Continuous functional calculus gives approximate eigenvectors of C^2, CS and S^2 for the corresponding scalars. The rank-two projections F_l onto span{(x_l,0),(0,x_l)} have [F_l,P]=0 and ||[F_l,Q]||→0, hence ||[F_l,X]||→0. For each fixed D, the normalized trace on F_l H of F_l[D,X]F_l tends to zero: the two internal compressed products have equal trace, and the two cross terms each have normalized trace magnitude at most ||D|| ||[F_l,X]||. The normalized trace of F_l I F_l is one. This proves the bound. The argument works with arbitrary D, not only D in the two-projection algebra.

Consequently if spectrum(H) lies within distance d of a set of two real numbers, Borel spectral calculus rounds H to a two-valued H0 with ||H-H0||<=d. The perturbation estimate gives
```
epsilon + 2||D|| d >= 1.
```
For a normalized X of norm one, this says its signed source must remain at least (1-epsilon)/(2Pcost) from every two-point spectral set, Pcost=||D||||X||. The conclusion is uniform and permits varying J,H. It is a screening criterion, not a universal improved exponent.

## 3. Constructive variable partial-isometry lift

The fixed-source obstruction must not be mistaken for a uniform error gap. Let (D0,X0) be any feasible pair at error eta<=epsilon/4, 0<epsilon<=1/2, with Pcost=||D0||||X0||. Normalize T=X0/||X0|| and B0=||X0||D0. Put t=epsilon/2, Y=tT, S=(I-Y*Y)^(1/2), A=2B0/t. Then S is invertible, ||S||<=1, ||S^-1||<=1/sqrt(1-t^2). Define on H⊕H
```
V=[Y 0; S 0],   D1=[A -S^-1; 0 S A S^-1].
```
V*V=diag(I,0) so ||V||=1. Direct multiplication, without assuming S commutes with A or Y, gives
```
[D1,V]-I=[2E0 Y S^-1; 0 0],   E0=[B0,T]-I.
```
The norm of this row is at most sqrt(4 eta^2 + t^2/(1-t^2))<=epsilon because t<=1/4, eta<=epsilon/4. Also
```
||D1||||V|| <= (4Pcost/epsilon+1)/sqrt(1-t^2) <= 5Pcost/epsilon+2.
```
Identifying H⊕H with H for any infinite cardinal gives the explicit restricted-cost upper bound m_PI(epsilon)<=5 m_H(epsilon/4)/epsilon+2 by taking the infimum. The lift proves varying partial-isometry sources can attain arbitrarily small error, but with a polynomial overhead; it does not establish polylogarithmic cost. Doubling V with its adjoint yields an indefinite signed source with spectrum contained in {-1,0,1} (swap J), without increasing its norm product or error, via the prior symmetric-unitary reduction. Thus the three-point class is not uniformly excluded in error, unlike the two-point class.

## 4. Evidence and references

Run node check.js. The original modular matrix checker tests the deflation identities, rank-one angle annihilator, and the block lift on noncommuting examples; negative controls mutate signs and incorrectly commute the bottom block. These checks are finite exact algebra controls only. The proofs above supply the operator-norm and infinite-dimensional arguments. No independent review or native receipt yet.

- Tao, *Commutators close to the identity*, JOT 82 (2019), 369–382, https://arxiv.org/abs/1805.11131 (problem and block approach).
- J. P. Williams, *Finite operators*, Proc. AMS 26 (1970), 129–136 (related derivation-range obstructions; no novelty claim).
- Sinclair and Smith, *Finite von Neumann Algebras and Masas*, chapter 5 (2008; online 2010), https://www.cambridge.org/core/books/abs/finite-von-neumann-algebras-and-masas/projections-and-partial-isometries/AE43BCEC6A9088175DB28D87BBFC928F (classical two-projection decomposition).
- Sparks, prior symmetric-unitary reduction, https://github.com/zpsparks2026/optimizationproblems/tree/32e5c5c093067223d788a2159d2142a48aae6ab7/falsifai-research/c85a-exponent-two/symmetric-unitary-rd .
- Catalogue https://teorth.github.io/optimizationproblems/constants/85a.html : own C030 exponent 2* already listed; competing Röhrig PR 803 claims exponent one, but leaves exact O(log) endpoint open. Neither these scoped results nor this lift changes the catalogue exponent.
