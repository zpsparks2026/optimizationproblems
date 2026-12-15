# Matrix-valued mixed orthogonal couplings: fixed finite-state obstruction

Zach Sparks (falsIF.ai), December 15, 2026. Analytical derivation and exact finite controls with GPT-6.2. Amendment C scoped research note, not a universal bound, new catalogue record, independent/native certification, kernel proof or Governor release. No third-party code/data redistributed.

Let U,V be isometries on a nonzero Hilbert space H with V*U=0; let A,B be complex d-by-d matrices of fixed finite dimension. Put X=A tensor U+B tensor V*. Define C_(k,j)=A^j B^(k-j), and

    L_k=sum_(j=0)^k C_(k,j) C_(k,j)*,
    R_k=sum_(j=0)^k C_(k,j)* C_(k,j),
    M_k=max(sqrt(||L_k||),sqrt(||R_k||)).

Then M_k <= ||X^k|| <= 2M_k in every such representation, with constants independent of d,A,B,k. If the fixed matrices A,B are nilpotent, X is nilpotent. Otherwise there are constants c,C,r>0 and a nonnegative half-integer p such that

    c (k+1)^p r^k <= ||X^k|| <= C (k+1)^p r^k,  k>=0.

Consequently for any bounded D and error epsilon=||[D,X]-I||, either p=0 and epsilon is bounded away from zero, or p>0 and ||D||||X||=Omega(epsilon^(-1/p)) as epsilon->0, by the power-profile lemma in homogeneous-power-gate/NOTE.md. No fixed finite matrix-valued mixed orthogonal coupling achieves polylogarithmic cost. The asymptotic constants are not uniform for varying matrices or dimension; the finite-k profile is uniform.

Proof of finite-k profile. Since V*U=0, expand X^k by normal ordering as sum C_(k,j) tensor U^j(V*)^(k-j). As in mixed-orthogonal/NOTE.md, take a unit vector xi in VH and test on z tensor V^k xi. The outputs U^j V^j xi belong to orthogonal U^j VH, so their Gram sum is R_k; taking the supremum over unit z proves ||X^k||>=sqrt(||R_k||). Applying the same argument to X*=B* tensor V + A* tensor U* gives the lower bound sqrt(||L_k||).

For the upper bound, split each summand at Q=VV* into T_j=U^j(I-Q)(V*)^(k-j) and S_j=U^j Q(V*)^(k-j). The T_j initial projections are pairwise orthogonal; the map z->((I tensor T_j)z)_j is contractive. Applying the row operator [C_(k,0) tensor I,...,C_(k,k) tensor I] to that vector bounds the first sum by sqrt(||L_k||). The S_j ranges are orthogonal, and S_j*S_j<=I. Thus the square of the norm of the second sum is at most ||sum C_(k,j)*C_(k,j)||=||R_k||. Adding proves the stated factor two. This works without a finite-dimensional approximation of H or a particular Fock representation.

Proof of polynomial power profile. Write Phi_A(G)=A* G A and Phi_B(G)=B* G B. Define a completely positive linear map on the finite-dimensional C*-algebra M_d direct sum M_d by

    T(G,H)=(Phi_A(G), Phi_B(H)+Phi_A(G)).

Iteration from (I,I) gives G_k=Phi_A^k(I) and H_k=R_k=sum_(j=0)^k Phi_B^(k-j) Phi_A^j(I). Induction establishes this recurrence including k=0. Since H_k>=G_k>=0, the norm of T^k(I,I) is ||R_k||; complete positivity gives ||T^k||=||T^k(I,I)||, via the positive 2-by-2 block argument from homogeneous-power-gate/NOTE.md. Apply the same construction to B*,A* (in that order) to get a map T' with ||(T')^k||=||L_k||. Therefore for the direct sum linear map Z=T direct sum T',

    M_k^2=||Z^k||.

The spectral radius of T is max(r(A)^2,r(B)^2) because it is block triangular and the diagonal blocks are Phi_A,Phi_B. The equality r(Phi_A)=r(A)^2 follows either from ||Phi_A^k||=||(A^k)* A^k||=||A^k||^2 and the spectral-radius formula or from eigenvalues of the Kronecker product; likewise for B. The same radius holds for T'. If that radius is zero then A,B are nilpotent and every coefficient A^j B^(k-j) is zero for sufficiently large k. Otherwise take h the largest Jordan-block size of Z at its peripheral eigenvalues. Finite-dimensional Jordan bounds give ||Z^k|| comparable to (k+1)^(h-1) rho(Z)^k uniformly in k with constants depending on the fixed Z. Taking square roots proves the assertion with p=(h-1)/2 and r=max(r(A),r(B)). The power-profile lemma yields the commutator obstruction. In particular the argument does not require A,B to commute or be diagonalizable.

Run node check.js for exact finite matrix recurrence checks, including negative controls for reversing A^j B^(k-j). This does not test or certify the infinite-dimensional norm transfer itself, which is analytical above. This result extends the preceding homogeneous creation-only and scalar orthogonal mixed screens; it leaves nonorthogonal mixtures (V*U nonzero), several interlaced creation/annihilation terms with nonzero cross products, and varying matrix coefficients/dimension open. No novelty priority claimed; standard CP positivity and Jordan theory used. Catalogue 85a remains 2* historical, PR803 exponent-one open (December 15, 2026); no new catalogue record. No independent admission or native execution obtained.
