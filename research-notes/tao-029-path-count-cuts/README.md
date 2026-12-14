# Frame variance and three nested negative-edge counts for 43-point codes on S^4

Zach Sparks — falsIF.ai; mathematical discovery and local exact checking assisted by GPT-6.2. 2026-12-14.

**Scope.** Eighteen exact conventional inequalities for hypothetical 43-point kissing codes in R^5, NOT an improved unrestricted kissing-number bound. No priority or novelty claim. Native falsIF.ai independent admission and execution and full Lean proof remain pending; no Governor release or external verification is claimed. All coefficients were generated for this note; no third-party archive redistributed.

Let x_i be 43 unit vectors in R^5 with x_i dot x_j <= 1/2 for distinct i,j. Define M=sum_i x_i x_i^T and Q=tr((M-(43/5)I)^2). Let K,B,C respectively count unordered pairs with dot <= -539/625, -87/100, -99/100. For every row of certificates.json, with all entries divided by D=10^8, write c0 for intercept, c_k for nonnegative harmonic coefficients, and w=(w_K,w_B,w_C) for the three nonnegative count weights. Then

    Q + w_K K + w_B B + w_C C <= U,
    U = (4/5)*43*(1+sum c_k) + (8/5)*binom(43,2)*c0.

For example row 10 (one-based) gives Q <= 549590999/62500000 = 8.793455984 at K=28,B=C=4, excluding Q>=9 in that stratum.

Proof. The normalized Gegenbauer polynomials on S^4 satisfy P_0=1, P_1=t, P_(k+1)=((2k+3)tP_k-kP_(k-1))/(k+3). The classical spherical-harmonic addition theorem gives H_k=sum_(i,j) P_k(x_i dot x_j)>=0. In particular H_2=5Q/4, since P_2=(5t^2-1)/4 and the sum of squared dots equals tr(M^2). For each row the exact inequality

    c0 - P_2(t) - sum c_k P_k(t)
       - (5/8)*sum w_j 1[t<=threshold_j] > 0

holds for -1<=t<=1/2. The exact checker partitions at the three thresholds; the closed interval immediately to the left includes every bonus active at its right endpoint. Each piece is expanded in the Bernstein basis and recursively subdivided by exact de Casteljau bisection until every coefficient is positive. The basis is nonnegative and partitions unity; hence every piece is strictly positive, including the jumps by the stronger left piece. All 363 leaves and 3993 coefficients pass exact Fraction arithmetic, with one deliberately excessive bonus rejected. A second implementation using derivatives of Legendre polynomials and exact Sturm root counting verifies 72 intervals, positive endpoints and no roots. Thus sum over unordered distinct pairs, use H_k>=0 for k other than 2, and multiply by 8/5 to obtain the displayed theorem. No assumption about path graphs is needed for these inequalities.

## Computational scope and reproducibility

Run python verify.py (standard library only), optionally python independent_sturm.py (SymPy). The coefficients were discovered via a finite linear program (degree search up to 20, final degree 10, grid of 5001 points plus exact threshold values), rounded to rational coefficients with c0 increased by 2e-6. The discovery grid is not the proof. In 14 degree-12 and 18 degree-20 targeted numerical comparisons, an optional bonus for positive length-two path endpoints had zero optimal reported weight; no universal redundancy claim is made.

For the inherited abstract path-forest relaxation only, assume negative-edge graph at K is a union of paths of <=5 vertices, B edges isolated, C<=19. The exact checker enumerates all component multiplicity profiles for 43 vertices and convex-hull vertices of (W,T) at fixed (K,B). W,T count paths of lengths 2,3. Every path count tuple is an abstract relaxation state, not a realized 43-point code. There are 1475 hull vertices, 400 (K,B) fibers. In six branches Q in [0,4], [4,9], [9,U_old] split by C<=5 or C>=6, the new cuts alone remove 0,0,0,402,840,3815 abstract fibers. Against historical 51-cut exclusion counts 0,0,0,239,11,3815 (reference only, not independently reproduced in this public checker), at least 163 additional fibers in branch 3 and 829 in branch 4 must be removed. This count comparison is conditional on the inherited model and historical totals; not a comparison against all 87 later cuts or evidence of physical feasibility. All five surviving global branches still require full continuous separation.

Classical prior art: Delsarte, Goethals and Seidel, Spherical codes and designs (1977); Bachoc and Vallentin, New upper bounds for kissing numbers from semidefinite programming (2008). Tejasvi Singh Tomar's October 27 2026 preprint reports an unrestricted upper bound 43; Tao catalogue lists 40–44. No competitive unrestricted submission is warranted.
