# Commutators close to the identity in properly infinite unital C*-algebras

Zach Sparks (falsIF.ai), 11 December 2026. Derived with GPT-6.2.

**Provisional analytical companion note, for review.** This extends the domain of the December 10 exponent-two construction, not the numerical exponent in Tao catalogue 85a. No independent external review, full native falsIF.ai validation, Lean certification, Governor release, or novelty/priority claim. Native certification of the original Hilbert-space theorem is still in progress. The argument is mathematical, not a finite-dimensional approximation to the identity commutator.

## Theorem

Let A be a nonzero unital C*-algebra with properly infinite unit, i.e. there exist u,v in A with u*u=v*v=1 and u*v=v*u=0. We do not require uu*+vv*=1. For every 0<epsilon<=1/2 there exist D,X in A such that

    ||[D,X]-1|| <= epsilon,
    ||D|| ||X|| <= 25,312,500 (log(1/epsilon))^2.

The logarithm is natural. In particular this covers the infinite Cuntz algebra O_infinity, not just algebras containing a unital copy of O_2. The bound for B(H) already in catalogue 85a is unchanged (and has a smaller explicit constant).

## 1. Matrix lemma with nonexhaustive isometries

If B is a nonzero unital C*-algebra with two orthogonal isometries relative to its own unit, for every integer m>=3 there exist D_m,X_m in M_m(B) with

    ||[D_m,X_m]-1|| <= 65 m 2^{-(m-1)},
    ||D_m|| ||X_m|| <= 50000 m^2.

Here and below, adjoints are denoted by stars. We verify that the weighted lift proof in [the original note](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) only needs orthogonality, not exhaustion.

Use a faithful unital Hilbert-space representation of B, so operator and matrix norms are the C*-norms. Set h=1/(4m), a_i=1/2+ih, c_i=1-a_(i+1) for i<m, c_m=0. In tuples set x_1=x_(m+1)=0. Define (Tb)_i=[v,b_i]+[u,b_(i-1)] for 2<=i<=m, and (Lx)_i=-a_i x_i v* -c_i x_(i+1) u*. Direct expansion using v*v=u*u=1 and orthogonality gives TL=I-E with

    E_i = W* [[a_i x_i, c_i x_(i+1)],
              [a_(i-1) x_(i-1), c_(i-1) x_i]] W,
    W eta=(v* eta,u* eta).

The new point is that WW*=I on the doubled Hilbert space even if W*W is merely a projection. Thus W is a coisometry of norm one; every block norm estimate survives, and no part of E acts on the unused complement. L is the row [-a_i x_i,-c_i x_(i+1)] composed with W, again requiring only the norm-one property. These formulas describe elements of B, not an operation that leaves B.

Put d_m=1, d_i/d_(i+1)=sqrt(a_i/c_i), and ||z||_d=max_i d_i||z_i||. Every d_i>=1, every adjacent ratio is <=2. The finite tuple spaces are complete. In weighted row i, the squared sum of the block-norm coefficients is at most

    a_i^2+(1-a_i)^2+a_i(1-a_i-h)+(a_i-h)(1-a_i)=1-h,

dropping the missing boundary terms. The scalar Cauchy-Schwarz inequality for a block matrix therefore yields ||E||_d<=sqrt(1-h)<=1-1/(8m). For L the squared row coefficient sum is <=a_i^2+a_i c_i<=1. Hence the Neumann series defines R=L(I-E)^(-1) within B, TR=I and ||R||_d<=8m.

For the source s with s_m=m1 and other entries zero, the last E row has squared coefficient sum 13/16-h/4 <=(15/16)^2. The map x -> s+Ex preserves the radius-16m ball: other rows contract, and the last is bounded by m+(15/16)16m=16m. Starting at zero and taking the Neumann limit proves ||Rs||_d<=16m.

Set b_(m+1)=0, N_i(b)=-i b_(i+1)-b_i[u,b_m], M=32m, delta=1/(4096m^2). On the radius-M weighted ball,

    ||N(b)||_d <= 2mM+2M^2=2112m^2,
    ||N(b)-N(c)||_d <= (2m+4M)||b-c||_d=130m||b-c||_d.

These follow from the adjacent weight ratio and ||[u,z]||<=2||z||, using d_m=1. The map b -> Rs+delta R N(b) preserves the closed ball since (16+8*2112/4096)m<32m, and is Lipschitz with constant at most 1040/4096<1. Banach's theorem inside the complete tuple space of B supplies b with Tb=s+delta N(b) and max||b_i||<=M.

Use the original matrix notation: J lower identity shift, J_u lower u shift, V diagonal v, U upper shift U_(i,i+1)=i1, C_b last column b, C_(bu) last column b_i u. Let

    X_0=J+delta C_b,  D_0=delta^(-1)(J_u+V)+U+C_(bu).

Multiplication in the associative matrix algebra gives [D_0,X_0]=I+C_r, with

    r_i=[v,b_i]+[u,b_(i-1)]+delta i b_(i+1)
        +delta b_i[u,b_m]-m1 1_{i=m},

where b_0=0. Indeed [J_u+V,J]=0, [U,J]=I-m E_mm, and the two penultimate-column terms in [J_u,C_b]+[C_(bu),J] cancel. The other terms are in the last column. Rows 2..m vanish by the fixed-point equation; row one has norm <=2M+delta M+2delta M^2<=65m.

With S diagonal 2^{i-m}1, take D_m=2 S D_0 S^(-1) and X_m=(1/2)S X_0 S^(-1). The lower shift scales by 2 under conjugation, the upper by 1/2, and the last-column factors have sum <2. Consequently ||X_m||<=1+delta M<=2, ||D_m||<=6/delta+m+4M. The product is <=49152m^2+258m<=50000m^2 for m>=3; the remaining error block has norm <=65m 2^{-(m-1)}. All constructions are in M_m(B). This proves the lemma without assuming a unital M_m(B) embedding back into B.

## 2. Explicit unital two-size corner partition

In A choose orthogonal isometries u,v as in the theorem. For j>=1 let s_j=u^{j-1}v and e_j=s_j s_j*. The s_j are isometries with pairwise orthogonal ranges (cancel common powers of u, then use v*u=0). For any n>=3 put

    q=1-e_1-e_2,  e_0=1-sum_{j=1}^{n-1}e_j.

The corner qAq has two orthogonal isometries with unit q: s_3 u q and s_3 v q. Their range projections are under e_3<=q, their initial projections equal q, and their cross inner product is zero. Thus q is nonzero and properly infinite.

For j=1,...,n-1 split e_j into the three orthogonal projections

    p_j=s_j q s_j*,  f_{j,1}=s_j e_1 s_j*,  f_{j,2}=s_j e_2 s_j*.

There are 2(n-1) projections f, each the range projection of the isometry t=s_j s_k (k=1 or 2). Order them lexicographically by (j,k); take the first n+1 as F and the remaining n-3 as G, possible since n>=3. Define p_n=e_0+sum_{f in G} f. The p_j and all projections in F are pairwise orthogonal and sum to 1. For j<n, w_j=s_j q satisfies w_j*w_j=q and w_j w_j*=p_j. Since q=e_0+sum_{j=3}^{n-1} e_j, biject the n-3 remaining words t in G with j=3,...,n-1, and set

    w_n=e_0+sum_{(t,j)} t s_j*.

The source projections e_0,e_3,...,e_(n-1) are orthogonal, as are the target projections e_0 and the f in G. Thus w_n*w_n=q and w_n w_n*=p_n, including n=3 (empty sums). All p_j are equivalent to q. The isometries t for F all have initial projection 1, and mutually orthogonal ranges.

Consequently the map

    Phi: M_n(qAq) direct_sum M_(n+1)(A) -> A
    Phi((a_ij),(b_kl))=sum_ij w_i a_ij w_j* + sum_kl t_k b_kl t_l*

is a unital injective *-homomorphism. To see multiplicativity, use w_i*w_j=delta_ij q, t_k*t_l=delta_kl 1 and all mixed terms zero. Recover any input entry by multiplying on the left and right by the corresponding adjoints/isometries. Hence Phi is isometric for the maximum norm on the two summands. This is an explicit construction using only isometry relations; no K-theory or projection-classification assumptions are required.

A single subunital matrix embedding would NOT suffice: its unit is a proper projection and the error on the omitted complement is at least one. The two-size partition is what removes this obstruction.

## 3. Norm and error transfer

Let k=ceil(log_2(1/epsilon))>=1 and n=2k+10. Apply Section 1 with B=qAq,m=n and with B=A,m=n+1. Since 65(2k+10)<=2^{k+9} (base 780<=1024, followed by induction), the first residual is <=2^{-k}<=epsilon. The function m 2^{-(m-1)} decreases for m>=2, so the other residual is also <=epsilon.

Before combining the pairs, rescale each by positive reciprocal scalars to equalize the individual norms: D -> lambda D, X -> lambda^{-1}X with lambda=sqrt(||X||/||D||). Neither original norm is zero because residual<1. The commutator is unchanged and both rescaled norms equal the square root of the original product. Therefore the product of the two direct-sum norms is the maximum of the two original products, at most 50000(n+1)^2. (Without equalizing, the product of maxima need not equal the maximum of products.) Apply the unital isometric Phi to both. The commutator residual is the maximum of the two original residuals and the norm product is unchanged.

For L=log(1/epsilon)>=log 2,

    n+1 <= 2 L/log 2+13 <= 15 L/log 2 < (45/2)L,

using log 2>2/3 (e.g. integrate 1/t on [1,2] and use strict convexity). Multiplying the squared estimate by 50000 gives 25,312,500 L^2. This completes the analytical argument.

## 4. Checks, attribution and scope

The companion original JavaScript file implements exact integer multiplication of the words s_a s_b* in the two-isometry algebra without imposing exhaustive ranges. It checks the partition, projection, orthogonality, partial-isometry, corner-isometry and matrix-unit identities for finite index ranges, plus the scalar endpoint estimates. Negative controls reject incomplete partitions and an incorrect partial-isometry target. These are supporting checks only; the universal proof is Sections 1--3. No independent external or native verification is inferred from them.

Earlier work: Terence Tao, *Commutators close to the identity*, J. Operator Theory 82 (2019), 369--382, https://arxiv.org/abs/1805.11131 (matrix template and fixed-point strategy); K. Mahesh Krishna and P. Sam Johnson, *Commutators close to the identity in unital C*-algebras*, Proc. Math. Sci. 132 (2022), 11, https://arxiv.org/abs/2104.02035 (notably their equation (3) assumes exhaustive ranges; Theorem 2.12 gives logarithmic exponent five under that hypothesis); Boris Bilich and Jacob as credited in catalogue https://teorth.github.io/optimizationproblems/constants/85a.html. The weighted contraction is from the December 10 Sparks note; the nonexhaustive-range observation and two-size partition are the present derivation. No third-party source code or data is redistributed. Targeted literature review is not an exhaustive priority audit.

This is a separate scope extension, not a second record on the Hilbert-space catalogue. The prior catalogue entry 2* is not independently verified or kernel-certified. No change to it is requested here.
