# Normalized differential gauge invariants and the exact cost of diagonal correction

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, 15 December 2026. Scoped research note under publication-first amendment C; not a new universal commutator bound or catalogue record. Independent external review, substantive native execution and kernel certification pending. Credit Terence Tao's block template and André Röhrig's cycle matching ([PR803](https://github.com/teorth/optimizationproblems/pull/803)); standard formal gauge covariance and harmonic coefficient bounds are not asserted novel. Original derivation, no third-party code redistributed. Read the [rooted-walk recurrence](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md), [reciprocal-phase note](https://github.com/zpsparks2026/optimizationproblems/blob/305a542b9d8762521bc7f017063ed233545240f9/falsifai-research/c85a-exponent-two/affine-reciprocal-phase/NOTE.md), and [split diagonal tail](https://github.com/zpsparks2026/optimizationproblems/blob/9a76450e2d7e02b2cd615dcd3f58bf50ff84e797/falsifai-research/c85a-exponent-two/path-balanced/TAIL.md).

## 1. Exact normalized differential covariance (not a commuting scalar approximation)

On a finite block with distinct scalar labels a_x, let A=diag(a_x), P=A+O(z), and let G=I+O(z) have diagonal identically I. Let Lambda=A+O(z) be diagonal. Use the actual equation

    tau z^3 G' = P G - G Lambda.                         (1)

It has a unique normalized formal solution, even with arbitrary operator coefficients on block summands: equate coefficients; each off-diagonal entry has invertible scalar leading gap a_y-a_x, and each diagonal equation determines the next coefficient of Lambda. Derivatives raise degree by two. Work modulo z^(L+1) if desired.

Let H(z) be any formal invertible block matrix with H(0)=I (or an invertible scalar diagonal at zero), possibly depending on tau. Define

    P# = H^(-1) P H - tau z^3 H^(-1) H',
    d  = diag(H^(-1)G),
    G# = H^(-1)G d^(-1).

When the blocks are scalar, d is diagonal and invertible and differentiation gives exactly

    Lambda# = Lambda + tau z^3 d' d^(-1).                (2)

For operator-valued blocks this formula with Lambda on the right additionally requires d and Lambda commute; without that assumption the correct formula is d Lambda d^(-1) + tau z^3 d' d^(-1). The scalar case is sufficient for the stated cycle model. Equation (2) follows by the product rule with the ordered factors intact, and uniqueness identifies the resulting normalized solution of (1) with the transformed system. For scalar diagonal H, d=H^(-1), so equivalently G#=H^(-1)GH and Lambda#=Lambda-tau z^3 H^(-1)H'. In particular every genuine nonsingular scalar gauge, even tau-dependent and non-diagonal, preserves the first and second diagonal Taylor coefficients. This is an exact formal invariant, not a bound obtained by ignoring derivative insertions. A monomial Laurent gauge h=z^m u(z), u(0)!=0, contributes tau m z^2 to tau z^3 h'/h; the only such gauge bounded invertible at zero has m=0. At tau=1/n, changing the second diagonal coefficient by one via this device would require a nonzero order of magnitude n, hence a singularity or noninvertibility at zero. Conjugating P without its connection term is a change of the differential equation, not an equivalent gauge.

## 2. Actual ordered insertion with the common root correction

Fix a rooted simple directed cycle of N>=2 distinct unit-circle labels, root a_y, ordered visits a_(j_k), k=1,...,N-1. Let g_k(z)=a_y-a_(j_k)+O(z); edge factors z e_k(z) have e_k(0)!=0. Allow arbitrary fixed formal positive-degree gap and edge deformations. In the actual root recurrence use w_y(z)=w_2 z^2+O(z^3) and the ordered inverses

    f_0=1,
    f_k=(g_k(z)+w_y(z)+tau z^3 d/dz)^(-1)(z e_k(z) f_(k-1)),
    Q=z e_N(z) f_(N-1).

Let Q0 be the *same* gap and edge data with w_y and derivative insertions removed, and C=prod_(k=1)^N e_k(0)/prod_(k=1)^(N-1) g_k(0). Then

    [z^N]Q=[z^N]Q0=C,
    [z^(N+1)](Q-Q0)=0,
    R := [z^(N+2)](Q-Q0)/C
       = -sum_(k=1)^(N-1) (w_2+tau k)/(a_y-a_(j_k)).   (3)

Proof: both perturbation insertions raise degree by at least two, so a contribution at relative degree two contains exactly one insertion, acting on the leading degree-k monomial at its actual vertex. Multiplication by w_2 z^2 and differentiation by tau z^3 d/dz supply w_2 and tau k, respectively, with one additional reciprocal gap and a minus sign. Positive-degree gap/edge factors or further insertions raise degree above N+2. No assumption that w_2 is independent of tau is used. The baseline keeps all gap and edge coefficients fixed, including any dependence on tau. Under a nonsingular diagonal gauge the edge multipliers h_source/h_destination telescope in the baseline cycle product; constant factors telescope as well. The diagonal connection changes the gaps only at degree >=3, and the root correction's second coefficient is unchanged by (2). Thus (3) and its relative degree-two dynamic term are invariant under a genuine analytic diagonal gauge, even tau-dependent. An arbitrary additional scalar factor applied to the output without satisfying (1) is not such a gauge.

For a complete rotated regular N-gon, reciprocal pairing gives sum_(k) a_y/(a_y-a_(j_k))=(N-1)/2. For every distinct unit-circle pair Re(a_y/(a_y-a_j))=1/2. For real tau, taking the real part of (3) therefore yields

    Re(a_y R) = -(N-1)/2 * (Re(w_2) + tau N/2).         (4)

This controls the *actual* common-root term, not just the fixed-w derivative of the earlier note. Suppose at one common root two partitions each contain such a nonzero-weight full regular-polygon cycle, lengths N_v,N_w in [2,K+1], and their actual root corrections satisfy w_(v,2)-w_(w,2)=-1 (the required second-order matching in the pinned transfer). Write tau=1/n with n>=K+1. The two real quantities Re(w_(i,2))+tau N_i/2 differ in magnitude by at least 1-|N_v-N_w|/(2n)>=1/2. Hence at least one cycle i satisfies |R_i| >= (N_i-1)/8. For equal lengths the sharper bound max(|R_v|,|R_w|)>=(N-1)/4 holds. This statement is about individual cycle contributions under these precise hypotheses. It does not assert that the actual two-arm prefix graphs contain such polygons for all prefixes, does not constrain signed sums of distinct cycle contributions, and does not forbid compensating *new* gap/edge data that change the baseline. It excludes only eliminating these dynamic terms by equivalent nonsingular diagonal gauges.

## 3. Necessary analytic conditioning for diagonal-tail correction

Let h be scalar, holomorphic and nonvanishing on |z|<r, h(0)=1, sup |h|<=M<infty. Suppose it satisfies a diagonal correction identity (or the corresponding exact Taylor coefficient through degree j)

    tau z^3 h'/h = Delta(z),       tau=1/n>0.

For j>=3 set m=j-2. The holomorphic log f=log h with f(0)=0 exists on the disk, and [z^m]f=n Delta_j/m. On every circle radius R<r the nonnegative function u=log M-Re(f) has mean log M. Fourier extraction gives [z^m]f * R^m = -2 mean(u exp(-im theta)), hence

    |Delta_j| <= (2m log M)/(n r^m),
    M >= exp(n |Delta_j| r^(j-2)/(2(j-2))).            (5)

Pass R upward to r; no boundary extension assumption. The bound needs no uniform lower modulus beyond nonvanishing. It applies separately to every scalar diagonal entry of a bounded invertible diagonal correction. If h is a ratio of two gauges with both norms and inverse norms <=M, its own norm is <=M^2, so the necessary lower bound on M has denominator 4(j-2). For a sole monomial Delta_j z^j the exact normalized correction is exp(n Delta_j z^(j-2)/(j-2)); its supremum is exp(n |Delta_j| r^(j-2)/(j-2)), demonstrating the exponential conditioning phenomenon up to the universal factor two. Singular gauge and unbounded inverse are not admissible analytic transfers at zero. In particular at fixed radius and bounded gauge norm a uniform O(1/n) condition is necessary on every fixed higher diagonal defect coefficient; the previous split-tail construction deliberately raises the first possible nonzero degree with n. This analytic result does not preclude truncated polynomial transfers without a zero-free disk or cancellations making Delta_j small.

## 4. Reproduction, prior claim and next obligation

Run node check.js. Original exact arithmetic over F_1009 verifies direct normalized coefficient recursion versus the gauge-transformed recursion (arbitrary nonconstant P and nonzero tau), the exact second coefficient, rejection of omission of the connection term, ordered cycle coefficients with independent variable gaps and edges, edge-ratio telescoping, and the regular-polygon identities using inversion as a formal conjugation surrogate. These are finite algebraic checks, not complex norm inequalities by sampling, a native observation, or a kernel certificate. The inequality (5) is proved above by a Fourier integral, not by numerical inference.

The historical [C030 exponent-two proof](https://github.com/zpsparks2026/optimizationproblems/blob/8c5434b0dcdcebb1643a5a5bbbdc24d02e2682a9/falsifai-research/c85a-exponent-two/PROOF.md) was reread, including TL=I-E, weighted complete norm, special boundary-source invariant ball, nonlinear Lipschitz 1040/4096, actual matrix residual and arbitrary-H transfer. No contradiction identified; same-agent conventional review only. Its historical 2* entry is already in the catalogue, not a new submission. Röhrig's PR803 dated December 14 is open claiming exponent one; the exact O(log(1/epsilon)) endpoint remains open. Targeted Feng same-scope PR search returned zero, not exhaustive. Prior provisional quantitative bound O(s(log s)^2/log log s), s=log_2(1/epsilon), unchanged. The new statements supply a scoped obstruction to the proposed gauge-only escape, not a general lower bound. Next: use non-equivalent source/edge changes, joint multi-cycle cancellation with actual operator order and norm controls, or an alternative transfer without a large scalar diagonal gauge. Preserve C048/C039 native replay priority and independent admission; no new record, spend, Governor release or schedule change.
