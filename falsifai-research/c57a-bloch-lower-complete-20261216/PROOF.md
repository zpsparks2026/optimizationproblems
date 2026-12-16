# Conventional computational proof

## 1. Statement and normalization

For a holomorphic function f on the unit disk with f'(0)=1, let b(f) be the supremum of radii of disks contained in f(U) with U an open subdomain on which f is injective. We prove inf_f b(f) >= R, where R=4520815247/10^10. We first treat G with G(0)=0, G'(0)=1 and sup (1-|z|²)|G'(z)| <= 1.

Write H=G'=sum a_k z^k. Then a_0=1, a_1=0, |a_2|<=1: evaluate the growth constraint on a small ray where the first nonzero coefficient term is positive real, compare coefficients with 1/(1-r²), and let r tend to zero. More explicitly, a nonzero a_1 would give 1+|a_1|r+O(r²)<=1+r²+O(r^4), a contradiction; then 1+|a_2|r²+O(r³)<=1+r²+O(r^4). Cauchy's estimate at radius sqrt(k/(k+2)) gives |a_k|² <= (k+2)^(k+2)/(4 k^k) for k>=1, hence |a_k|<=e(k+2)/2.

We use Bonk's distortion theorem in its classical scalar form: if the normalized Bloch seminorm is one and G'(0)=1, then Re G'(z)>0 on |z|<1/sqrt(3). In fact its lower bound is (1-sqrt(3)|z|)/(1-|z|/sqrt(3))³. See Liu and Minda, *Distortion theorems for Bloch functions*, Trans. AMS 333 (1992), pp. 325–338, p. 326, where this theorem is explicitly stated; and Bonk, *On Bloch's constant*, Proc. AMS 110 (1990), 889–894, DOI 10.1090/S0002-9939-1990-0979048-8. No extension of the theorem to unnormalized functions is assumed. The straight-segment integral of G' has positive real average in the disk of radius r0=1/sqrt(3); thus G is injective there.

## 2. Dual certificates

Let Q=2^36, P=2^120. The original Du data, cited in README, provide finite rational certificates. We treat them as untrusted numerical proposals and check them directly, without relying on their Lean theorems.

For each sample tuple (l,zx,zy,ux,uy,r) define lambda=l/Q, z=(zx+i zy)/Q, u=(ux+i uy)/Q, s=r/Q, w=lambda(1-|z|²). The checks ensure lambda>=0, |z|<=s<1, |u|<=1. Therefore Re(w u H(z))<=lambda. For one certificate define D_k=sum w u z^k and Lambda=sum lambda. Truncating at its supplied degree K, summing the inequalities yields

Re sum_{k=0}^K D_k a_k <= Lambda+T_D,

where T_D=sum w E' s^(K+1)[(K+3)/(1-s)+s/(1-s)^2] and E'=1359140915/10^9 > e/2. This tail follows from the Cauchy bound above and geometric series differentiation. The verifier checks E' by the factorial sum through 16 plus an upper geometric tail 18/(289*16!), and checks each B_k/Q used for k=4,...,112 by 4 k^k B_k² >= (k+2)^(k+2) Q².

Here is the finite arithmetic enclosure used in direct-dual.cjs. Represent complex values in integer units P^-1; each multiplication of an approximate power by exact z floors both coordinates. Since |z|<=1, its Euclidean error grows by at most 2/P per multiplication. The initial u and sample weight w are exact at this scale (Q³ divides P). Multiplication by w and coordinate flooring incurs at most (2+ceil(2k w))/P, after k powers. Sum those bounds over samples; the third component of each computed mode is this radius in P units. All square-root norm bounds are integer square-root ceilings. All sample tails are rounded upward by exact integer division. No approximate floating-point transcendental is used; the only small JS number operations are bounded integer indexes and bit-length bookkeeping.

### Caps, including the global a3 cap

A cap tuple (c2,c3r,c3i,rhs,c3rUnc,rhsUnc) is scaled by Q. The truncated dual inequality, a_0=1 and a_1=0 imply

Re(D_2 a_2 + D_3 a_3) <= Lambda-Re D_0+T_D+sum_{k=4}^K |D_k| B_k/Q.

Use upper norm estimates on the right. For the uncapped inequality, rotate G to make a_3 nonnegative real. Since |a_2|<=1, replacing the D_2 term by -|D_2| is valid. The code checks the lower bound Re D_3>=c3rUnc/Q and the right-hand bound rhsUnc/Q after adding |D_2|. For cap 0 the uncapped coefficient is strictly positive and 331*c3rUnc>=100*rhsUnc. Consequently |a_3|<=331/100 for every normalized G; this argument never presupposes that cap.

With a_2 real and this established a_3 cap, replace Re D_2 by c2/Q, and the real vector (Re D_3,-Im D_3) by (c3r,c3i)/Q. The replacement errors are bounded by the coefficient distance (including enclosure errors), times 1 and 331/100 respectively. All ten checked caps thus imply c2*a_2+c3r*Re a_3+c3i*Im a_3<=rhs. Units Q cancel on both sides. These inequalities also apply with either sign of the two a_3 components flipped: a rotation by pi negates a_3 while preserving a_2, and conjugation changes the sign of Im a_3; compositions generate both signs independently.

Normalize a_2 to a nonpositive real using rotation (if zero no restriction), then use rotation by pi and conjugation to make Re a_3 and Im a_3 nonnegative. These transformations preserve disk radii and the normalized class. The resulting coefficient vector lies in [-1,0] x [0,331/100]^2.

### Minorants

A minorant tuple (cd,sd,e0,p2,q2,p3,q3,p2n,p3n) has units Q^-1. Set d=(cd-i sd)/Q. The checks ensure |d|<=1, norms of (p2,q2) and (p3,q3) bounded by p2n,p3n respectively. Let W_k=d r0^(k+1)/(k+1). We have Re(d G(r0))=Re sum W_k a_k. Add the truncated dual sum and subtract its upper bound. The terms of degrees >=4 through K have total absolute bound sum |D_k+W_k| B_k/Q. The objective tail beyond K has upper bound E' (K+3)/(K+2) r0^(K+2)/(1-r0), by the Cauchy estimate divided by k+1. Both tails are included in the lower estimate.

The code brackets r0 between L/P and (L+1)/P by integer squaring, advances powers with outward rounding, and encloses W_k by multiplying the floor of the lower amplitude by the exact direction and flooring coordinates. Its error radius is the amplitude interval width plus 2/P (|d|<=1). Adding the mode radii yields a bound for D_k+W_k. Replace its low coefficient vectors at degrees 2 and 3 by (p2,q2)/Q and (p3,q3)/Q, using the negative imaginary component convention and errors times |a_2|<=1 and |a_3|<=331/100. The constant term is rounded down with every error and both tails subtracted. The 223 checks thereby prove, for every normalized G,

[e0 + p2 Re a_2 + q2 Im a_2 + p3 Re a_3 + q3 Im a_3]/Q <= Re(d G(r0)).

This uses no assumption on the arguments of a_2,a_3. The proof of all caps and minorants is given by these elementary enclosures and the actual nonnegative integer margins in result.json.

## 3. Finite geometry and full-circle coverage

The exact-geometry.cjs verifier binds every certificate to the same indexed tables. The binary partition recursively splits the whole normalized coefficient box at interior rational points; each child is verified, both branches cover their parent, and every terminal box contains the appropriate child. All 14 pruned boxes have a strict lower bound for a sign-adjusted cap's left side greater than its RHS, computed by minimizing each linear term at interval endpoints. Therefore no admissible coefficient lies in a pruned box. The 137 surviving boxes cover all admissible vectors.

Minorant 187 has direction one and gives Re G(r0) >= (e0-p2n-ceil(331*p3n/100))/Q >= rho0=4268/10000. Apply this to e^(-i theta) G(e^(i theta) z) to obtain |G(r0 e^(i theta))|>=rho0 for all theta. Every leaf's rational center c=(cx+i cy)/10000 has |c|<rho0, verified by squaring.

For a leaf with a_2 real and a_3=u+i v, at angle theta rotate G as above. The kth derivative coefficient becomes e^(ik theta) a_k. Conjugating the rotated G if the arc reference is odd flips sd,q2,q3 in the minorant. Write these possibly sign-flipped values as sd',q2',q3'. Subtract the projection of c in the same direction. This proves |G(r0 e^(i theta))-c|>=g(theta), where

Q g(theta)=e0 + (p2 cos(2theta)+q2' sin(2theta)) a_2
 + (p3 cos(3theta)+q3' sin(3theta))u
 + (-p3 sin(3theta)+q3' cos(3theta))v
 - [cx(cd cos(theta)-sd' sin(theta))+cy(cd sin(theta)+sd' cos(theta))]/10000.

The projection inequality follows because the direction has modulus at most one. By Cauchy-Schwarz and differentiating each harmonic twice,

|g''| <= |c| + 4 |a_2| p2n/Q + 9 |a_3| p3n/Q.

For each leaf the integer k2 in the verifier is an upper bound for Q times this expression, from box maxima and upward-rounded norms.

The grid consists of rational unit circle points ((D²-t²),2Dt)/(D²+t²), D=10000, t the checked strictly increasing table from 0 to D, rotated by four successive quarter-turns. Its unwrapped angles are increasing from zero to 2pi. Every leaf uses a stride in {1,2,4} and precisely 360/stride contiguous arcs, so the entire circle is covered. Each arc is shorter than pi (stride<=4, quarter grid with 90 points), and the checked positive dot product implies its length delta is in (0,pi/2).

At both endpoints the verifier evaluates Qg by exact rational arithmetic with every linear term minimized over the coefficient box, flooring each term and subtracting a ceiling for the center term. Second and third harmonics are evaluated by exact complex powers of the rational unit points. For any interior angle, the linear-interpolation error for a function with |g''|<=M is <=M delta²/8 <=M tan²(delta/2)/2. The half-angle square equals (dd-dot)/(dd+dot) where dd is the product of endpoint denominators and dot the integer numerator of their scalar product. Subtract the upward-rounded integer penalty ceil(k2*(dd-dot)/(2*(dd+dot))) from the smaller endpoint lower bound. This proves a lower bound on Qg throughout each closed arc for all vectors in its box.

The actual exact replay of all 25,740 arcs, with the single reference substitution 251->291 at leaf 32 arc 183, gives minimum 31,066,806,036. Since ceil(Q R)=31,066,805,820, the entire boundary of the radius-r0 disk satisfies |G(z)-c|>=R for the center of whichever surviving box contains the coefficient vector. The finite assertions and exact outputs are reproducible without trusting the source's formal theorem. No sampling of intermediate angles is required.

## 4. From the boundary to the universal Bloch constant

Since G(0)=0 and |G(z)|>=rho0 on |z|=r0, Rouche's theorem comparing G and G-c gives a zero of G-c inside |z|<r0 whenever |c|<rho0. For |y-c|<R, apply Rouche again comparing G-c with G-y: on the boundary |G-c|>=R>|y-c|. There is a root of G-y inside. Together with Bonk's univalence consequence, this means the full open disk of radius R centered at c is covered schlichtly (take its inverse image within |z|<r0). Thus b(G)>=R for every normalized G.

Finally let f be arbitrary holomorphic on the unit disk with f'(0)=1. For any 0<rho<1 put f_rho(z)=f(rho z)/rho, holomorphic on a larger disk. Its Bloch seminorm M is attained at an interior a because the continuous weighted derivative vanishes at the unit circle and is at least 1 at zero. Set phi_a(w)=(a+w)/(1+conj(a)w) and

G(w)=[f_rho(phi_a(w))-f_rho(a)]/[(1-|a|²)f_rho'(a)].

The denominator has modulus M>=1; G(0)=0, G'(0)=1, and the disk automorphism identity (1-|w|²)|phi_a'(w)|=1-|phi_a(w)|² gives normalized seminorm <=1. The normalized theorem provides a schlicht disk of radius R; undoing the transformations yields one for f of radius rho M R>=rho R. Since rho may approach one, b(f)>=R. Taking the infimum proves the stated universal lower bound.

This conventional proof uses standard complex analysis and an exact finite certificate computation. It is not a claim of independently reviewed or Lean-certified theorem, nor of native falsIF.ai or Governor verification. The original construction and data are Du's; the arc change and independent arithmetic implementation are the contribution here. 
