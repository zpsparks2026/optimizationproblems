# Uniform obstruction for mixed orthogonal creation–annihilation couplings

Zach Sparks (falsIF.ai), December 15, 2026. Analytical derivation and exact controls with GPT-6.2. Scoped research note under amendment C; no new catalogue bound, independent review, full native certification, kernel certification or Governor release. No third-party code or data redistributed.

## Theorem
Let U,V be isometries on a nonzero complex Hilbert space, V*U=0, and X=aU+bV* with complex a,b, not both zero. Put r=max(|a|,|b|) and W_k=(sum_{j=0}^k |a|^(2j)|b|^(2(k-j)))^(1/2). For every k>=0,
 
    W_k <= ||X^k|| <= 2W_k.
 
For arbitrary bounded D with ||[D,X]-I||<=epsilon, 0<epsilon<=1/8,
 
    ||D||||X|| >= 1/(1024 sqrt(2) epsilon^2).
 
The constant is uniform even when a,b,U,V vary with epsilon. If t=min(|a|,|b|)/r<1, a further necessary condition is epsilon>=sqrt(1-t^2)/4. The zero operator has error one. This excludes all polylogarithmic-cost witnesses in this mixed scalar orthogonal class, not general mixed matrix coefficients or general B(H).

## Proof
Normal ordering follows by induction using V*U=0:
 
    X^k=sum_{j=0}^k c_j U^j (V*)^(k-j),  c_j=a^j b^(k-j).
 
For the lower bound choose a unit vector xi in VH, and apply X^k to V^k xi. Its j-th term is c_j U^j V^j xi, belonging to U^j VH. These subspaces are mutually orthogonal, because V*U=0. Thus the output norm is W_k. In particular ||X||>=r.

For the upper bound split each term at the projection Q=VV*: T_j=U^j(I-Q)(V*)^(k-j), R_j=U^j Q(V*)^(k-j). The initial projections of T_j are V^(k-j)(I-Q)(V*)^(k-j), mutually orthogonal over j. Therefore for any vector z, triangle and Cauchy-Schwarz give ||sum c_j T_j z||<=W_k||z||. The R_j ranges lie in mutually orthogonal U^j VH, and each R_j is a contraction, so ||sum c_j R_j z||^2<=W_k^2||z||^2. Adding gives the upper bound. No completeness of the isometry ranges or fixed representation is needed.

Let E=[D,X]-I and A_k=||X^k||. The elementary ordered Leibniz rule gives
 
    k A_(k-1) <= 2||D|| A_k + epsilon sum_{j=0}^{k-1} A_j A_(k-1-j).
 
Write W_k=r^k f_k with f_k^2=sum_{j=0}^k t^(2j), 0<=t<=1, including the t=0 convention. Then f_k is nondecreasing, f_k<=sqrt(k+1), and f_k<=sqrt(2) f_(k-1) for k>=1. Thus W_k<=sqrt(2)r W_(k-1) and W_j W_(k-1-j)<=sqrt(k) W_(k-1). Using the norm bounds and dividing by the positive W_(k-1) gives
 
    k <= 4sqrt(2) ||D|| r + 4epsilon k sqrt(k)
      <= 4sqrt(2) P + 4epsilon k sqrt(k), P=||D||||X||.
 
Take k=floor(1/(64epsilon^2)), at least one for epsilon<=1/8. Then 4epsilon sqrt(k)<=1/2 and k>=1/(128epsilon^2). Consequently P>=k/(8sqrt(2))>=1/(1024sqrt(2)epsilon^2). For t<1, f_j<=1/sqrt(1-t^2), so the same calculation with that factor instead of sqrt(k), then k->infinity, gives the stated error floor. These estimates hold for arbitrary D, not just a weighted shift or a polynomial correction.

For comparison, the equal-coefficient free Fock circular model is related to the strong Haagerup inequality; the above elementary argument is representation-independent and no novelty priority is claimed. See Kemp and Miyagawa, The strong Haagerup inequality for q-circular systems, https://mathweb.ucsd.edu/~tkemp/KM-q-Haagerup.pdf, and Tao, Commutators close to the identity, https://arxiv.org/abs/1805.11131. This extends our preceding homogeneous-power screening to a genuinely mixed but restricted family. It does not exclude V*U nonzero or arbitrary matrix-valued coefficients.

## Checks and catalogue
Run node check.js. Exact finite Fock word actions verify the normal ordering and projection support, and exact integer squared weight inequalities verify the profile estimates; these are not finite-dimensional commutator witnesses. The analytical proof above is the universal transfer. The public C030 proof was reread, including the actual weighted inverse, invariant ball, contraction 1040/4096, residual and scaling; no new gap found. Catalogue https://teorth.github.io/optimizationproblems/constants/85a.html still lists historical 2* on December 15. PR803 https://github.com/teorth/optimizationproblems/pull/803 remains open with exponent one, not the exact O(log) endpoint. No new catalogue entry or NSF record. Next: nonorthogonal mixed scalar couplings V*U=tI or matrix-valued mixtures, with uniform profile tests before actual all-column witnesses. Preserve independent projection-shift allocation. Native review request separate; no receipt asserted.
