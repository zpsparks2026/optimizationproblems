# Uniform interval polynomial calculus for the actual C030 terminal operator

Zach Sparks (falsIF.ai), GPT-6.2 derivation and same-agent exact controls, December 21, 2026. Amendment C scoped analytical companion, not an improved universal exponent, independent review, native execution, kernel certificate or Governor release. Inherits [C030](../PROOF.md), [terminal spectrum and measure](../kms-first-wrap/PROOF.md), [orthogonal separation](../kms-terminal-evaluation/PROOF.md) and [terminal power growth](../kms-terminal-power-growth/PROOF.md) at parent 1f3f10b549ba9ffcb89b6c52d77e292811a17e1b. Standard resolvent calculus, interval counting, Bernstein ellipse and Markov inequality; no novelty assertion.

## 1. An interval-distance resolvent estimate

For the actual nonlinear C030 solution and every n>=3, let Z=(3x_n-4nI)/(8n). The inherited proof gives spectrum [0,1], ||Z||<=515/64 and, in the (v*,u*) decomposition,

    Z = [[U(Z),0],[B,V(Z)]],  U(z)=1/4+3z/4, V(z)=z/4, ||B||<=1449/256.

For lambda outside [0,1], put R(lambda)=||(lambda I-Z)^(-1)|| and F=1+R. Define lambda_U=(4lambda-1)/3, lambda_V=4lambda. The triangular inverse has diagonal norms bounded by (4/3)R(lambda_U) and 4R(lambda_V); its offdiagonal is bounded by (16/3)||B||R(lambda_U)R(lambda_V). Both inverse arguments are outside [0,1]. Thus

    F(lambda) <= 31 F(lambda_U) F(lambda_V),

since 1,4/3,4,(16/3)(1449/256) are all <=31. When dist(lambda,[0,1])>=10, |lambda|>=10, so a Neumann inverse gives R<=1/(10-515/64)<1, F<=2.

Iterate on the binary affine cylinder tree. A word w defines the interval I_w=f_w([0,1]), length l_w, and inverse argument f_w^(-1)(lambda), where f_w is the ordered composition of U,V. The two children partition I_w, with lengths (3/4)l_w and l_w/4. Stop at any node with dist(lambda,I_w)>=10 l_w. With s=dist(lambda,[0,1])>0, every internal node has l_w>s/10, and all lengths are <=(3/4)^depth; the tree terminates. For s<=10, set k=ceil(log_(4/3)(10/s)). Group internal intervals by length in ((3/4)^(j+1),(3/4)^j], j>=0. Within a group no two can be ancestor/descendant, since any child is at most 3/4 of its parent's length. They have disjoint interiors. Writing L=(3/4)^j, every such interval lies in [Re lambda-11L, Re lambda+11L], because its distance to lambda is <10 l_w and its length <=L. Each interval has length >3L/4. The number is <=30 (in fact <=29). There are at most k+1 groups by l_w>s/10. Hence the number N of internal nodes is <=30(k+1). The full finite binary tree has N+1 leaves. Multiplying the recursion, F<=31^N 2^(N+1)=2*62^N. Since 62^30<(4/3)^450 and k<=1+log_(4/3)(10/s),

    R(lambda) <= 2*62^60*(10/s)^450  (0<s<=10).

For s>=10 use the direct Neumann bound. All constants are independent of n and the Hilbert space. This argument controls resolvents near the *interior* of the interval, not only outside the unit disk. No normality or spectral theorem for Z has been assumed.

## 2. Polynomial sup-norm calculus

For any complex polynomial p of degree <=m and m>=0, set r=1+1/(m+1). On the ellipse z=(2+w+w^(-1))/4, |w|=r, the maximum modulus principle applied to w^(-m)p((2+w+w^(-1))/4) on the exterior disk (including infinity) gives |p(z)|<=r^m sup_[0,1]|p|<3 sup_[0,1]|p|. The ellipse semiaxes are a=(r+r^(-1))/4, b=(r-r^(-1))/4, center 1/2. Its distance to [0,1] is at least a-1/2=(r-1)^2/(4r): when the real part is beyond an endpoint use |z-1|=|w-1|^2/(4r) or |z|=|w+1|^2/(4r); over the segment, |Im z|>=b sqrt(1-1/(4a^2))=b^2/a>=a-1/2, because a^2-b^2=1/4. Thus minimum distance >=1/(8(m+1)^2), and the contour length <=2 pi a<=2 pi. All contour distances are <10. Holomorphic functional calculus now gives

    ||p(Z)|| <= C (m+1)^900 sup_[0,1]|p|,   C=6*62^60*80^450.

This is a degree-dependent uniform polynomial calculus, not bounded continuous functional calculus. Constants are coarse and not optimized. It eliminates exponential coefficient-l1 losses in direct terminal evaluation, including cancellation-heavy polynomials.

## 3. Actual monic orthogonal probe norm

Let mu be the normalized terminal law of the inherited spectrum note; its cylinder weights are t=(sqrt(5)-1)/2 and t^2, with contraction lengths 3/4 and 1/4. Both weights exceed the square of their respective length ratios. Therefore any cylinder has mass >=length^2. Every interval J of length eta in [0,1] contains a cylinder of length >eta/8: choose an itinerary containing its midpoint and stop at the first length <=eta/2. That cylinder is inside J and its parent length exceeds eta/2, so its length exceeds eta/8. Thus mu(J)>=(eta/8)^2.

For the monic degree-m real orthogonal polynomial p_m (m>=1), let M=sup_[0,1]|p_m| and H_m=int |p_m|^2 dmu. Markov's inequality on [0,1] gives ||p_m'||_infty<=2m^2 M. Choose an interval of length eta=1/(4m^2) containing a maximizer, with all points within eta of it (one-sided at an endpoint); |p_m|>=M/2 there. Consequently H_m>=(M^2/4)(eta/8)^2, or M<=64 m^2 sqrt(H_m). The shifted monic Chebyshev polynomial has sup norm 2*4^(-m); orthogonal minimization gives H_m<=4*16^(-m). The Chebyshev minimax lower bound also gives M>=2*4^(-m). Spectral mapping and section 2 now imply for every n>=3

    2*4^(-m) <= ||p_m(Z)|| <= 128 C m^2 (m+1)^900 4^(-m).

In particular lim_(m->infty) ||p_m(Z)||^(1/m)=1/4 uniformly in n. This concerns actual uncorrected terminal polynomial insertions, not yet the corrected mixed-coordinate probe or the outer trace. The earlier n=3 correction was bounded in coefficient l1, not this sup norm, and cannot simply be substituted in this new estimate with the same constants. No universal commutator exponent improvement follows.

## 4. Exact checks and release boundary

Run node check.js. Exact integer controls check majorant constants, rational cylinder tree counts on a grid with nonreal rational arguments, disjoint intervals within each length group, ellipse algebra, and mass/Markov scalar factors. These supplement the universal proof; no independent/native replay is claimed. C030 conventional proof re-read: weighted right inverse, invariant 32n ball, contraction 1040/4096, operator norm/error estimates and arbitrary infinite-H transfer are consistent. Catalogue 2*, unstarred 4; PR681 merged December 11; PR803 open claims exponent one by fixed K, not the exact logarithmic endpoint. Targeted Feng PR search empty, nonexhaustive. No new amendment-A bound. Source-specific independent admission, measured full-project host and included allowance remain unconfirmed for C100/C039 and C048.
