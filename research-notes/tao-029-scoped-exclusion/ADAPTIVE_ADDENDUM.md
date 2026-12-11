# Addendum: a parameterized Gram-matrix exclusion criterion

Zach Sparks — falsIF.ai, December 10, 2026 (Central). Derivation and exact replay assisted by GPT-6.2. This is a scoped strengthening of the [original research note](./README.md), not a new unrestricted kissing bound or a catalogue submission. No priority claim. Native and full Lean certification, and independent external verification, remain pending. Earlier GPT/Claude contributions and Bachoc–Vallentin harmonic methods are credited in the original note.

## Theorem

Use exactly the original note's hypotheses and notation (18 signed unit representatives and five unit residuals in dimension five). In particular E,T,U,W, V, P,Q, d,e,m and the harmonic budget are defined there. For every real s>0 put

    A_s = 20+19s, D_s = 20(1+1/s),
    B_s = (3/5)(35-U) - (21/5) A_s T - (8/5) D_s E,
    C_s = (3/5)(W+A_s T).

Then necessarily E>=0 and B_s <= C_s^2 / ((8/3) D_s) whenever W>=0 and W^2>=U-5. Thus a strict positive gap for ANY s>0 excludes the residual Gram matrix. The published earlier criterion is s=2. The original fixed radius 43/1000 is not changed.

## Proof

The original self-contained traceless-tensor positivity proof and quantization imply (5/12)d^2+(5/8)e^2<=E. Its ternary projection estimate gives a<=cb+cw+u, where a=||QV||, b=||PV||, u=||Q(V-Z)||, w=||P(V-Z)||, c=sqrt(19), e^2=u^2+w^2 and m=a^2+b^2. All norms are Frobenius. For L=cw+u, 20e^2-L^2=(w-cu)^2. The exact identity

    (1+s)c^2 b^2 + 20(1+1/s)e^2 - (cb+L)^2
      = (s cb-L)^2/s + (1+1/s)(w-cu)^2

has nonnegative right side. Therefore m<=A_s b^2+D_s e^2. From the frame estimate b^2<=(3/5)(7+d)T and the harmonic budget e^2<=(8/5)E-(2/3)d^2, obtain

    m <= (3/5) A_s (7+d)T + (8/5) D_s E - (2/3) D_s d^2.

The original lower frame estimate m >= (3/5)(35-U-dW) now gives B_s <= C_s d - (2/3) D_s d^2 <= C_s^2/((8/3)D_s), by completing the square. This proves the universal assertion; finite tests are controls only.

## Strict coverage extension, including all signed relabelings

Take p_i = k_i/1000 for k=(-11,687,3234,-2359,-697), q_i=((1-p_i^2)/(1+p_i^2),2p_i/(1+p_i^2)), and G=(991/1000)(q_i dot q_j) + (9/1000)I. This exact rational matrix has diagonal one, is positive definite (its quadratic form is at least 9/1000 times the squared norm), and all ten original off-diagonal entries are <=1/2. Hence it is a realizable rank-five residual Gram, not a full kissing configuration.

The accompanying standard-library Python replay uses rational interval endpoints 2236067977499/10^12 < sqrt(5) < 2236067977500/10^12 and checks every signed permutation (5! * 2^5 = 3840). It verifies 0<E<1/500, (27/10)^2<U-5<9, and the following strict bounds:
* for s=2, every signed permutation has gap less than -9/100 even using the lower W=27/10 and a lower T enclosure. Both T and W are nonnegative, and the gap decreases in them, so no permissible W can rescue the old criterion;
* for s=1/2 in the given ordering, with W=3 and an upper T enclosure, the gap exceeds 13/2. The actual conservative approximate gap is 6.51264842458.

E and U are invariant under signs and permutations. This establishes strict enlargement of the original Gram predicate, even after all signed relabelings; it does not prove improvement beyond the union of all other campaign predicates. The original s=2 remains available as one parameter choice. The sharp scalar control uses b=40/sqrt(19), w=sqrt(19), u=1, a=60 at s=1/2; either a smaller A_s or smaller D_s alone fails at equality. No numerical infeasibility is being presented as a proof.

Run `python3 adaptive_replay.py` (standard library only). It independently repeats the published ternary cone and cut checks, verifies D5's 40-point lower construction, checks the exact signed permutation separation and rejects two corrupted coefficients. No third-party data redistributed.

## Scope and validation status

Tao's current catalogue lists 40–44 (https://teorth.github.io/optimizationproblems/constants/29a.html); Tomar's October 27, 2026 preprint reports exact rational unrestricted <=43, with Lean proofs assuming zonal kernel PSD (https://www.mefyi.com/papers/kissing-numbers-five-seven/). This is a restricted theorem only. No catalogue entry, unrestricted improvement, independent external review, or complete native/Lean proof claimed. The actual native campaign observations remain finite arithmetic only; S192's existing route qualification is not a claim-specific receipt. No Governor release claimed. This addendum is an owner-authorized research note.
