# Universal star and pair-conditioned sum-of-squares transfer

2026-12-12 — Zach Sparks, falsIF.ai; GPT-6.2 author-side derivation. Frozen proposed 62569/100000 general-graph endpoint unchanged. This supplement provides an arbitrary-degree algebraic physical inequality and a smaller SOS for the same five-qubit operator in the public proof. It is not a native observation, human review, kernel proof or new record.

Let S_ij be the swap on two distinct qubits, h_ij=I-S_ij. All operators below act on the full n-qubit space with other factors untouched. Adjoint is *. S_ij is a Hermitian involution, so h_ij*=h_ij and h_ij^2=2h_ij; hence h_ij is PSD without spectral diagonalization.

For three distinct qubits i,j,k the alternating sum of the six permutations vanishes: each computational basis string on these three sites has two equal bits, and right multiplication by the transposition of those positions pairs every term with its opposite sign without changing its image on the string. This is an operator equality on every basis string, hence on the entire complex Hilbert space, with any outside bits fixed. Expanding the alternating sum gives
  h_ij h_ik + h_ik h_ij = h_ij + h_ik - h_jk.
Also T=S_ij+S_ik+S_jk satisfies T^2=3T: on each of the two one-dimensional weight sectors it acts by 3, and on either three-dimensional sector by the all-ones matrix. Thus T=(1/3)T*T is PSD, proving the triangle constraint 3I-sum h>=0.

For a center i and a set K of m distinct other sites write a=m+1, Q_i=sum_{k in K} h_ik, W=sum_{k<l in K} h_kl, A_i=aI-Q_i. Expanding the square using the preceding anticommutator gives Q_i^2=a Q_i-W. Consequently

  a A_i = A_i*A_i + W = A_i*A_i + (1/2) sum_{k<l} h_kl*h_kl.

This is a universal direct SOS, not an eigenvalue or finite sampling argument. Since a>0, A_i is PSD for every m>=0. Taking expectation over an arbitrary density operator proves the star bound. Choosing the subset of edges with expected h>1 proves the positive-part monogamy inequality.

For two distinct centers i,j and K disjoint from both, put D=Q_i+Q_j, C=A_i+A_j=2aI-D, R=2I-h_ij=I+S_ij, and M_m=2C-(m+2)h_ij. Swap conjugation exchanges the two summands in D, so D commutes with h_ij. The anticommutator identity above, applied to each h_ik and h_jk, gives h_ij(h_ik+h_jk)+(h_ik+h_jk)h_ij=2h_ij. Commutation therefore gives D h_ij=m h_ij and C h_ij=(m+2)h_ij. As R^2=2R, we obtain R C R=2 C R=2 M_m. (Here 2 C R=4C-2(m+2)h_ij.)

Add the two star SOS identities to get a C=A_i^2+A_j^2+2W. Multiply on the left and right by R and use 2W=sum h_kl^2. The result is the compact all-m certificate

  2(m+1) M_m = (A_i R)*(A_i R) + (A_j R)*(A_j R)
                 + sum_{k<l in K}(h_kl R)*(h_kl R).

All terms are literal adjoint squares; no division until the final positive scalar. It implies
  D <= (2m+2)I - ((m+2)/2)h_ij.
In particular m=3 gives M_3=16I-2D-5h_ij and scale 8, versus the earlier spectral-projector scale 691200. For m=0 the same formulas hold. This identity directly covers arbitrary-dimensional outside tensor factors; the local dimension must be 2. Taking density expectations yields exactly the pair-conditioned affine constraint in the published relaxation, without any spectral theorem or five-qubit eigenvalue list. It does not replace the Gaussian, circuit, SDP or bit-complexity parts of the approximation proof.

Diagnostic: verify.cjs checks exact integer sparse computational-basis columns for m=1..7, all three-site identities, star equality on a one-excitation vector, singlet nullspace, and rejects strengthened star/pair inequalities and tampered SOS scales. The symbolic derivation, not finite testing, proves the universal statement. For the star sharpness vector m|1 at i> - sum_{k in K}|1 at k>, Q_i acts by m+1. For the pair singlet |01>-|10> with all other bits zero, M_m vanishes and subtracting h_ij gives a negative form.

Formal route: use the previously prepared S191 local anticommutator and swap-square checks, bind them to full tensor permutations via the basis argument above, then in a Mathlib matrix algebra derive the displayed identities by finite-sum expansion and conclude PSD from adjoint squares. The current S191 plan does not prove the all-m matrix statement; no claim of admission or elaboration. No change to native plan bytes or resource allocation.
