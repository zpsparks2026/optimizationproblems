# A sign-mode refinement for the Ramsey multiplicity of K4

**Source-custody update (December 11, 2026, US / December 12 UTC):** The pinned upstream graphon and its cited license page cannot currently be retrieved through our available access routes. See [source access, license qualification and replay status](SOURCE_CUSTODY.md). These are historical author-side computational results, not newly independently verified or catalogue-accepted bounds. No upstream data is redistributed.

Zach Sparks — falsIF.ai — December 10, 2026. Author-side exact computational proof, awaiting external human review and full formal certification. Mathematical discovery and original exact book evaluator: GPT-6.2; separately implemented exact vertex-orbit recount and generic walk evaluator, and scoped formal identities: Claude. Research directed by Zach Sparks. No claim of novelty for sign refinement or of a catalogue-accepted record. Full native falsIF.ai witness certification and Governor release have not been obtained.

## Claim

The Ramsey multiplicity constant of K4 satisfies

C89 <= 544415968719034969018282985262847925446787823673 / 18063603610809804744643931800845172819844136960000
= 0.030138834999304349628485106684... < 0.03013883499930435.

This is an exact rational upper bound, not a computation of the constant itself. It improves the exact Iqbal base density by 0.000000000536598790420769768381... (same definition, ordered labels including repetitions).

## Construction and proof

Let n=3840, D=2^20, and R be the symmetric integer red probability numerator matrix from Iqbal, with equal base weights. Let B=D-R. The eight book_witness JSON files specify 1920 symmetric zero-diagonal integer matrices A_r. An entry {a,b,x,tips:[[c,u,v],...]} gives A_ab=x, A_ac=u, A_bc=v, and symmetric entries; all other entries are zero. The indices are zero-based. For every pair i,j the joint capacity sum_r |A_r(i,j)| <= min(R_ij,B_ij) was checked on the actual matrix by both refinement evaluators; thus the following W takes values in [0,1].

Draw i uniformly from n base classes, and a vector s of 1920 independent uniform signs. Set W((i,s),(j,t))=(R_ij+sum_r A_r(i,j)s_r t_r)/D. Symmetry follows from symmetry of the matrices. This is not a 3840-class final graphon: 3840 is the base order. For class i only signs r incident to a nonzero A_r(i,j) matter. Keeping those signs gives exactly 2^d_i labels of weight 1/(n*2^d_i). Each term in W is unchanged under this projection, and the projected signs remain uniform and independent. The actual support has 27,609 active class-mode incidences, max d_i=15, and sum_i 2^d_i=1,859,836 weighted labels (or 125,829,120 equal-weight labels by duplication). No claim of minimality.

For fixed four base labels, expand the six red edge factors and six blue edge factors. Every monomial chooses at most one mode per edge. Independent Rademacher averaging kills a term unless each mode occupies an even-degree subgraph of the four distinct trial vertices. The only nonempty even subgraphs of K4 are its four triangles and three 4-cycles; any two intersect in an edge. Therefore at most one mode can survive in a term. Triangle terms have opposite blue sign, four-cycle terms the same sign. This argument holds when base labels repeat because the four sampled signs are independently drawn at distinct trial vertices.

Write S(M)=sum_{i,j,k,l} M_ij M_ik M_il M_jk M_jl M_kl (all ordered indices). Relabelling the four triangle masks and three cycle masks proves

n^4 D^6 F(W)=S(R)+S(B)+sum_r Delta(A_r),

where F(W) is the monochromatic K4 density and

Delta(A)=4 sum_{i,j,k} A_ij A_jk A_ki sum_l (R_il R_jl R_kl-B_il B_jl B_kl)
+3 sum_{i,j,k,l} A_ij A_jk A_kl A_li (R_ik R_jl+B_ik B_jl).

These are closed walks, not just injective cycles: all repeated labels are included. For the book support, the cubic contribution is 24*x*u*v*q(a,b,c) per tip, where q is the inner sum. For the quartic contribution, write C(ij,kl)=R_ij R_kl+B_ij B_kl. A walk with two distinct labels is a repeated edge (two orientations, giving 6 A_ij^4 C(ii,jj)); three distinct labels form a wedge (four ordered starting/orientation choices, giving 12 A_ij^2 A_ik^2 C(ii,jk)); four distinct labels form a simple cycle (eight starting/orientation choices, giving 24 A_ai A_bi A_aj A_bj C(ab,ij) for each unordered pair of distinct tips). These exhaust closed four-walks in a book. The original BigInt evaluator and the generic closed-walk evaluator compute the same change without relying on the same enumeration.

Finally for any N>=4, independently assign N vertices labels with the specified weights and independently colour each unordered edge red with probability W of its two labels. Every four-element vertex set has expected monochromatic indicator F(W) exactly. The expected normalized monochromatic K4 count is F(W); hence some deterministic colouring attains at most this value for every N. If a_N is the minimum normalized count, uniform subsampling an m-set from any N-colouring gives a_N>=a_m for N>=m>=4. Thus the bounded sequence has a limit C89 and C89<=F(W). This is the mathematical transfer, not a sampled or asymptotic assumption.

## Exact evaluation

All integer quantities below have denominator H=n^4 D^6=289017657772956875914302908813522765117506191360000.

- S(R) = 4347525749574714773367495662280747417382535450880
- S(B) = 4363129905016370302137679359058597051177306312960
- cubic contribution = -177034822693551525242666830093682097307632
- quartic contribution = 21948297122338877985533052432270860722560
- total correction = -155086525571212647257133777661411236585072
- refined numerator = 8710655499504559504292527764205566807148605178768

The two base colours were recounted by the separate vertex-orbit method (all 128 vertex representatives for each colour, all seven automorphisms checked entrywise, exact split-digit binary64 GEMMs with nonnegative integer partial sums <=2^52, int64 digit products and arbitrary-precision final accumulation). This matches Iqbal's pure integer and modular counters. The identity used is S_i=sum_{k,l} M_ik M_il M_kl (M^T diag(M_i) M)_kl; multiply each S_i by its verified vertex orbit size. No subtraction from a target numerator or assumed pair-orbit masses is used. The 1920 mode corrections were independently replayed by the original BigInt book-specific method and the generic ordered-walk method, including joint capacity. All modes were negative. The original method checked 91,115,520 triangle base terms and 557,605 quartic terms; the separate generic evaluator ran literal refined-graphon small-instance controls, wrong-cycle-coefficient and overcapacity controls. The base recount ran 24 literal brute-force colour controls and a full-size all-D overflow control, verified orbit reduction and rejected false automorphisms. Author-side reaggregation of all 256 recorded base orbit rows and all 1920 recorded mode totals was completed December 10, 2026. See observed-results.json.

## Reproduction

Obtain the upstream matrix and automorphisms directly from Rahim Iqbal's pinned certificate, when lawful access is restored, not from this repository. No upstream raw data is republished here.

    pin=7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98
    root=https://raw.githubusercontent.com/abdulrahimiqbal/rsi-library/$pin/examples/erdos_c89a
    curl -fL "$root/c89_stepgraphon_3840_D20.json.gz" -o base.json.gz
    curl -fL "$root/automorphisms.json" -o automorphisms.json
    python3 -m pip install numpy==2.1.3
    python3 recount.py selftest
    python3 recount.py run base.json.gz automorphisms.json base_result.json
    python3 delta.py selftest
    python3 delta.py run base.json.gz . delta_result.json
    node verify_refinement.cjs base.json.gz . > book_result.json
    python3 combine.py base_result.json delta_result.json book_result.json

Run from this directory, using Python without -O and Node >=18. The original BigInt CLI was assembled from previously executed functions, not separately executed as a wrapper; the Python recount and delta scripts were executed on the actual pinned witness in the prior private runs (December 8–9). The new combine.py wrapper is a source-staged cross-check of the actual freshly produced outputs; its exact arithmetic was independently reproduced in December 10 reaggregation. The Python delta script's embedded endpoint uses the prior base values for comparison; combine.py instead uses the freshly computed base_result.json colour totals. The original BigInt script also treats base counts as external; its refinement computation is independently reconciled by combine.py. For a zero-float base count, use Iqbal's pinned verify_int128.py and verify_crt.py (instructions in upstream README). No specialized GPU is required for the vertex-orbit recount.

Inputs SHA-256:
- base: c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e
- automorphisms: 37826c5a19b345c332c3c7c570da2d58328b0b78f8bd0b426af63463ad1d4fa7

All eight book witness files, original per-mode totals and both independent evaluator sources retain their original Git blob identities. The original verifier checks the exact input file Git blob identities.

## Provenance and limits

Base: [Rahim Iqbal, RSI Library, 5 Dec 2026](https://github.com/abdulrahimiqbal/rsi-library/tree/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a), [historically cited subdirectory license (presently inaccessible; applicability not revalidated)](https://github.com/abdulrahimiqbal/rsi-library/blob/7bcba0f1b9a4c98c0a6dc98ffeec8c28388d8d98/examples/erdos_c89a/LICENSE). Credit O. Aslam, J. SK, L. Van Seters and M. Jothimani, O. Parczyk, S. Pokutta, C. Spiegel and T. Szabo; prior balanced sign-refinement work includes Van Seters–Jothimani, D. Koshta and I. Staroselets. See [catalogue history](https://teorth.github.io/optimizationproblems/constants/89a.html).

Prior native falsIF.ai observation runs 48191921858 (finite endpoint arithmetic), 48231016506 (universal per-K4 sign identity) and 48232214068 (universal refinement density identity) reported supported scoped cases; not full actual-witness certification, independent external review, or Governor release. The full dense/mixed kernel evaluations remain ongoing. These private run IDs are provenance, not publicly replayable native receipts. This package is a conventional computational proof offered for review, not an externally independently verified result. Human contributor review of references and submission is still pending. No automated acceptance is asserted.