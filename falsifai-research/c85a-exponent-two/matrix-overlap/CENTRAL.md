# Uniform obstruction with central operator-valued overlap

Zach Sparks (falsIF.ai), 15 December 2026 (Central), developed with GPT-6.2. Amendment C scoped analytical note. Extends NOTE.md and UNIFORM.md pinned at 63c7331fa1ccb2ed5922d6e4a89db3084b493d0c. No universal catalogue improvement, native execution, independent review, kernel certification, Governor release or novelty claim.

## Theorem

Fix d>=1. Let U,V be isometries on a nonzero complex Hilbert space E such that V*U lies in the center of the unital C*-algebra C*(I,U,V); in particular it can be any scalar overlap gamma I with |gamma|<=1. Let A,B be arbitrary d-by-d complex matrices, X=A tensor U+B tensor V*. For sufficiently small epsilon>0, every bounded D satisfying ||[D,X]-I||<=epsilon obeys

  ||D||||X|| >= c_d epsilon^(-1/(9*6^(d*d)+2)),

where c_d>0 and the small-error threshold depend only on d. There is no restriction on how the matrices, overlap, isometries or representation vary with epsilon. The result is scoped to this central-overlap two-term class, not arbitrary mixed operators or the universal C85 problem.

## Proof

Normalize ||X||=1, compensating D. Write r for its spectral radius. We first extend UNIFORM.md to all scalar overlaps and to an exterior circle of a possibly larger radius r_bar in [r,1]. In the proof of UNIFORM.md use r_bar in the definitions R=1/(r_bar+t/2), alpha=(r_bar+t/2)/(r_bar+t), beta=(r_bar+t/2)/4. The analytic functions remain holomorphic on |w|<R since r_bar>=r, and the same uniform estimate holds on |z|=r_bar+t, 0<t<=1. It also holds for an operator with norm at most 1 instead of exactly 1, since the only required normalization bounds are ||A||,||B||<=1 (obtained by coefficient extraction) and ||H(w)||<=|w|/(1-|w|). A zero operator has inverse norm 1/|z|<=1/t.

If |gamma|=1, then U=gamma V: (U-gamma V)*(U-gamma V)=0 by the given relation and the isometry identities.

If V is not unitary, select a unit vector xi in ker V*. Since V is an isometry, V^k xi (k>=0) are orthonormal, hence U^k xi are also orthonormal. The same vector state serves as both extraction states in NOTE.md. No division by sqrt(1-|gamma|^2) is needed. All the remaining ordered factorization, stability, bounded algebraic valency, growth and unitary-dilation steps in UNIFORM.md are unchanged. Thus the same uniform polynomial radial bound applies, including this degenerate overlap.

If V is unitary, X=gamma A tensor V+B tensor V*. Continuous functional calculus identifies it with the matrix-valued Laurent function M(lambda)=gamma lambda A+conj(lambda) B on sigma(V) subset of the unit circle. The norm of M(lambda) is at most ||X||<=1 for every lambda, and each matrix spectrum is contained in sigma(X) by evaluation. Thus for |z|=r_bar+t, every eigenvalue of M(lambda) has distance at least t from z. The determinant of zI-M(lambda) has modulus at least t^d. Its largest d-1 singular values are at most |z|+||M(lambda)||<=3; their product times the smallest singular value equals the determinant modulus. Therefore

  ||(zI-M(lambda))^(-1)|| <= 3^(d-1) t^(-d).

Taking the supremum over lambda gives the desired polynomial radial bound for the actual X. Individual A,B may be large in the unitary case due to cancellation, so we do not use coefficient normalization there. Since d<=P_d=9*6^(d*d)+3, the bound is no worse than C_d t^(-P_d).

Finally set C=C*(I,U,V) in the central-overlap setting and use the faithful direct sum of irreducible representations pi of this unital C*-algebra. In each representation Schur's lemma gives pi(V*U)=gamma_pi I, |gamma_pi|<=1. The represented U,V are isometries. For X_pi=(id tensor pi)(X), the norm is at most 1, and sigma(X_pi) subset sigma(X), so r_pi<=r. The already proved scalar case, with exterior radius r_bar=r, gives for every pi and |z|=r+t

  ||(zI-X_pi)^(-1)|| <= C_d t^(-P_d).

The inverse of zI-X lies in M_d(C) by inverse closedness. Taking the supremum over pi (the direct sum amplification is faithful and isometric) yields the same bound for ||(zI-X)^(-1)||. This avoids choosing measurable direct-integral fields or assuming continuity of the overlap parameters. Apply the reciprocal-resolvent differential inequality of NOTE.md along an outward ray from a maximal-modulus spectral point of X. As in UNIFORM.md this gives the displayed lower bound with uniform constants. Undo normalization. QED.

## Scope, reproducibility and limitations

Run node central_check.js for exact word-prefix controls on the two-state proof and diagonal determinant grid controls. The matrix determinant/singular-value transfer and C*-representation argument are analytical; these finite tests do not certify them. Prior checker uniform_check.js included 780 trivial coefficient-normalization identity entries (H_1=I), which should not be described as an independent state extraction test; the universal extraction proof is via the states in NOTE.md. The new prefix checker tests the actual orthogonality condition independently at finite word lengths. The small degree/constant from the uniform note are conservative; no effective value of c_d is supplied because Biernacki's constant has not been made explicit here.

The remaining route is genuinely noncentral overlap, more than two creation/annihilation terms, or growing internal dimension. Uniform bounded d with central overlap is now excluded even as gamma approaches or equals modulus one. Preserve previous proof and catalogue status; not a new grant record. Full source-specific native admission and independent review remain pending.
