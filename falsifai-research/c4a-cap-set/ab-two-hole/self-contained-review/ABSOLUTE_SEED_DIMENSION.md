# Absolute finite seed and dimension supplement

Zach Sparks / falsIF.ai, mathematical derivation and exact local checks by GPT-6.2, December 14, 2026. A citation-dependent proof supplement to EFFECTIVE_FILLING_CONSTANT.md and DIRECT_FINITE_TRANSFER.md. Not a catalogue submission, native receipt, independent human verification, or kernel certificate. No new capacity digits.

## 1. Remove the unspecified starting dimension

Use ZeHua Lu's arXiv:2611.30110v1 (https://arxiv.org/html/2611.30110v1), Proposition 2.3, Proposition 3.2, Lemma 5.1, Section 5.1, Theorem 4.1 and Appendix A, including its reported strict integer certificate tests. The precise original rational prices and simultaneous rates come from the author's pinned ancillary data at https://arxiv.org/src/2611.30110v1/anc/appendix_a_data.json, not redistributed here.

The three-dimensional paraboloid of nine points is a cap with root greater than 2. Set m0=3. The construction in EFFECTIVE_FILLING_CONSTANT.md applies also at z=2, where C_z=1. For each of Lu's first five rounds (0 through 4), retain the original prices and take a common chain length d=10^40, relative slack epsilon=10^-35, alpha=1/2. The supplementary checker recomputes all twenty original-price certificates using the four matrices of that proof: for r=h(1+epsilon), it checks a>=alpha*r and ar+bc>r^2. It also checks 1<s,v,p,q<2 and the seed links. Bernoulli gives alpha*(1+d*epsilon)>1, so the finite nonzero-chain mass exceeds h^d. The earlier explicit uniform-loss derivation applies unchanged, and every cone-compatible record has physical filling size at least 2^(-E) X^A Y^B, where

    E=(8*d+1)*m+3154*d,

and m is the available strict seed dimension. This includes z=2. No source rate is assumed larger than the actual exact simultaneous rate.

## 2. Quantitative finite extraction for the five source rounds

In Lu's notation let f=5573/2500, S=10^28, M=K0/f^1000, and normalize the two tilted matrices in the same way. By Theorem 4.1's record construction and the color recovery propositions, for all positive integer n there is a genuine cap in F_3^(1000*n) of size at least 2^(-E) f^(1000*n) times the difference of the (0,0) entries of the three normalized matrix powers. This uses the now explicit filling factor, not an unspecified asymptotic constant.

Set B=10^1000. Each main entry is at least 3^(-1000)>1/B, because Section 4.2 supplies a blocking path for all four entries, and all unnormalized weights are at least one. Each entry is at most 352^14*(4*2000^10)^14<B: the original prices satisfy s,v,p,q<2, hence D<100, N<448, X<896 and 64+Y<320; this overestimates the number of row words and all weights. Write rho for the positive Perron root of M. Thus rho<=2B. For a positive Perron eigenvector normalized to v0=1, v1<=rho/M01<=2B^2. Componentwise Me0 >= (1/(2B^3))*v, so for n>=1

    (M^n)00 >= (1/(2B^3))*rho^(n-1) >= B^(-5)*rho^n.

Now use the reported source tests A.4/A.5: J is the floor of the lower integer main root; each upper integer tail Q has J greater than both diagonal entries and det(JI-Q)>0. Since the determinant is a positive integer, it is >=1. If lambda+ and lambda- are the two real eigenvalues of Q, then |lambda-|<=lambda+<J. Consequently (J-lambda+)*(J-lambda-)>=1 implies J-lambda+>=1/(2J). Entrywise monotonicity gives each normalized tail root at most (J-1/(2J))/S. Let H=J/S. Since J<10^29, the relative gap is greater than gamma=10^-60. The actual tilted matrices are positive (the same blocking paths have strictly positive tilted weights), and their positive eigenvectors normalized to first coordinate one dominate e0. Therefore each (0,0) entry of a normalized tail power is at most [H*(1-gamma)]^n. The main root is at least H.

For n>=10^6000, Bernoulli applied to (1-gamma)^(-n) gives (1-gamma)^n <=1/(1+n*gamma). Hence the combined two tails are <= (1/2)*B^(-5)*H^n. The good record mass is at least (1/2)*B^(-5)*H^n.

The supplementary checker replays both strict integer comparisons A.6 for the first five reported Table 3 root floors and additionally verifies H/(tau/f)^1000>1+10^-30 for each reported decimal target tau. Thus for n=10^6000*2^(E+2) the cap cardinality divided by tau^(1000*n) is at least

    2^(-E) * (1/2) * B^(-5) * (1+10^-30)^n
    >= 2^(-E-1)*B^(-5)*(1+n*10^-30) > 1.

All inequalities are uniform, including at the boundary of the cone. This is a finite dimension witness existence argument, not a purported computation of the astronomically large cap. It relies on Lu's published universal node law, geometry, synchronization and reported exact source walk certificate. The latter walk recurrence and tail matrices have not been independently replayed by this new checker.

## 3. Explicit closed seed-to-candidate dimension

Define for any positive integer m

    L(m)=1000*10^6000*2^((8*10^40+1)*m+3154*10^40+2).

Apply L five times to m0=3, producing m5=L(L(L(L(L(3))))). Section 2 inductively supplies a cap at each exact dimension with root strictly exceeding its source round target. Round 0 supplies the seed 2.20 for round 1; rounds 1-3 supply the successive source seeds. Round 4 gives a root above 2.229206468135561908393216, strictly above our first seed 2.229206468135.

For the two frozen new rounds use d0=2*10^16 and

    F(m)=994*100000*(4+2^((8*d0+1)*m+3154*d0+1)).

The previous effective filling and finite-transfer proof gives a cap at dimension F(m5) with root strictly above 2.2296877, providing the second seed 2.229673076. A cap at dimension F(F(m5)) has root strictly above 2.2296884. This removes the unknown dimension parameter: both dimension expressions are definite positive integers, without rounding or any unbounded search for the seed dimension. Enumeration is wholly infeasible at these sizes, but a finite construction/exhaustive selection recipe exists. No point list, human attestation, independent source-law proof or native kernel execution is claimed.

## Reproduction and scope

Run python3 absolute_seed.py /path/to/appendix_a_data.json, with the official pinned ancillary file downloaded by the reviewer. The local execution used a manually transcribed subset containing the exact five source rate pairs and first five source price rows, read from the pinned ancillary URL. It is not the full file, and it is not redistributed. The checker computes a canonical SHA256 of only the fields consumed, allowing the original file to be compared to the local transcription. It checks twenty finite price inequalities, five pairs of A.6 integer inequalities, twenty inflated-price adversarial controls and five incremented-grid controls. It does not validate the actual source point tables, original source walk counts or the universal node law; those are cited and remain subject to human review and independent certification. The source contribution is credited to Lu, and the current work adds an explicit finite dimension/loss supplement, not new capacity digits or an independent claimed record.

Under the current upstream AI-use policy the human contributor must actually review and verify AI-provided information before submitting. No such attestation is claimed. Native independent admission and full physical kernel compilation remain separate. No catalogue PR or new NSF record increment results from this posting.
