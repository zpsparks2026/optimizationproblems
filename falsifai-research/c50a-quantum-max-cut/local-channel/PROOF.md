# Exact two-qubit reduced channel for the commuting circuit — 2026-12-12

Zach Sparks, falsIF.ai; GPT-6.2 author-side proof supplement. Frozen proposed general ratio 62569/100000. This provides a different, compositional arbitrary-n proof of section 3 of the original manuscript (aa55de27443cece02055c1c319b74a828cb6213d), a tractable exact density-matrix interface for future kernel formalization, and a local simulator. Not a new bound, independent review, native validation, or full kernel result.

## Local reduction theorem

Write U_ij = exp(i beta_ij X_i X_j), with beta=0 for absent edges. Fix distinct a,b, and let R={a,b} and K=V minus R. Every gate commutes. Factor U=U_K U_ab product_{k in K}(U_ak U_bk), where U_K acts only on K. Partial trace over K is unchanged by conjugation by U_K (expand in any orthonormal environment basis and use unitarity). Thus no gate between outside vertices affects the reduced state on a,b. This holds for all graph sizes; no independence assumption on the final outside state is needed.

Each outside vertex k begins in |0>=(|+>+|->)/sqrt(2). Its incident pair of gates is diagonal in the X basis on k:
  U_ak U_bk = sum_{r=+-1} |r><r|_k tensor V_k(r),
  V_k(r)=exp(i r beta_ak X_a) tensor exp(i r beta_bk X_b).
Tracing k removes the off-diagonal |r><r'| terms. Its exact action on any pair density matrix sigma (possibly after earlier channels) is the completely positive trace-preserving map
  Phi_k(sigma)=(V_k(+) sigma V_k(+)† + V_k(-) sigma V_k(-)†)/2.
Since each distinct environment qubit begins independently and no remaining gates couple two outside qubits, tracing one at a time gives the exact reduced state
  rho_ab = (product_{k in K} Phi_k)(U_ab |00><00| U_ab†).
The sign for the two rotations at a common neighbor is SHARED, not two independent signs. The order of channels is irrelevant since all V_k(r) commute. These are analytical mixture channels used to compute a reduced state, not a change to the actual prepared n-qubit circuit. The CPTP proof is immediate from the two Kraus matrices V_k(±)/sqrt(2), whose adjoint products sum to I.

## Pauli recurrence, with all signs explicit

Let c_a=cos(2 beta_ak), s_a=sin(2 beta_ak), and c_b,s_b similarly. Direct multiplication using X²=I, XZ=-iY, XY=iZ gives
  exp(-i r beta X) Z exp(i r beta X)=c Z-r s Y,
  exp(-i r beta X) Y exp(i r beta X)=c Y+r s Z,
  exp(-i r beta X) X exp(i r beta X)=X.
Averaging over r=±1 removes odd terms. Therefore the dual channel on (ZZ,YY) is the symmetric two-by-two block
  [[c_a c_b, s_a s_b],[s_a s_b,c_a c_b]].
On (ZY,YZ) it is [[c_a c_b,-s_a s_b],[-s_a s_b,c_a c_b]]. On XZ and XY it scales by c_b; on ZX and YX by c_a; XX is unchanged. These nine observables form an invariant subspace. The initial pair state is cos(beta_ab)|00>+i sin(beta_ab)|11>. Its expectations are ZZ=1, YY=0, XY=YX=sin(2 beta_ab), and the other five are zero (direct four-dimensional Pauli multiplication). In particular the positive crossed sign corresponds to the +i gate convention.

Each symmetric two-by-two block has eigenvectors (1,1),(1,-1); the corresponding first-block eigenvalues are c_a c_b+s_a s_b=cos(2 beta_ak-2 beta_bk) and c_a c_b-s_a s_b=cos(2 beta_ak+2 beta_bk). Multiplying the blocks gives ZZ=(A0+B0)/2, YY=(A0-B0)/2, XY=sin(2 beta_ab) C_b, YX=sin(2 beta_ab) C_a, all other five zero, exactly as in section 3. For nonnegative small angles of the theorem, both eigenvalues are nonnegative, and the positive-product/telescoping bounds of section 3 follow unchanged. This proof requires no enumeration of 2^n basis amplitudes or infinite analytic series. It establishes the universal local observable identities; the existing Gaussian, physical SDP, scalar certificate and finite bit-model transfer are separate obligations.

## Exact local computation and formal linkage

If cos(beta) and sin(beta) are rational a/d,b/d with a²+b²=d², each rotation has Gaussian-integer entries divided by d. Store a 4 by 4 Gaussian-integer density numerator and a positive integer denominator. Each Phi updates it with two integer left-right multiplications by tensor products of aI±i bX and denominator multiplier 2 d_a² d_b². This takes O(n) fixed-size matrix updates per queried pair, with numerator/denominator bit lengths O(sum of the input gate bit lengths + n), since at each step matrix entries grow by at most a fixed factor times the denominator multiplier. The doubled-angle parameters are (a²-b²)/d² and 2ab/d². The two-by-two recurrence also computes the nine ideal expectations without storing the pair density. This is an exact rational-gate local simulator, not a claim to simulate arbitrary compiled noncommuting H/T/CNOT circuits or the global state efficiently. Actual theorem gates may be transcendental; the universal analytic channel identities apply to them, and existing finite synthesis still applies.

The finite-dimensional proof can be formalized in stages: (1) partial trace invariance under environment unitaries by an orthonormal-basis sum, (2) X-basis projector decomposition and trace of |r><r'|, (3) list induction on the completely positive channel composition, (4) the nine Pauli conjugation identities and two-by-two recurrence, (5) bounds and energy transfer. This is a concrete arbitrary-n linkage route rather than a proposal to use finite test graphs as proof. Matrix/complex and tensor imports beyond the qualified S192 real scalar profile need scoped qualification; no new native plan or admission is asserted.

## Reproducibility and controls

Run node verify.cjs; compare RESULT.json (execution label records the original V8 run). Exact diagnostics use two separate constructions: full Gaussian-integer state vectors and partial trace versus direct four-dimensional channel composition, then an independent integer recurrence for all nine Pauli expectations. All graph subsets through n=4 at a fixed rational nonidentity gate, and deterministic seeded mixed-gate cases through n=7, include identity, signed and large-angle controls outside the theorem's small-angle domain (the channel identity is valid for them as well). An outside-only gate cancellation is separately checked. A common-neighbor example rejects the independent-sign channel, a nonzero crossed expectation rejects the reversed sign, and deleting one incident coupling eliminates the YY term as required. No diagnostic is a universal proof; the preceding partial-trace/channel argument is.

Existing original public proof and hosted replay unchanged. No new endpoint, no human-contributor attestation, no independent native receipt, no Governor release, no kernel certification. Review issue #191 remains the independently admitted operator route; actual human review remains the upstream submission gate. No third-party code or data reproduced.
