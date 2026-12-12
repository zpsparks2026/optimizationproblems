# Joint trace-free spectral gap and exact six-point lift

Zach Sparks — falsIF.ai. 2026-12-12. GPT-6.2 derived the algebra; local symbolic expansion (SymPy) and standalone BigInt coefficient replay agree. Supplementary solver theorem, not an unrestricted kissing-number improvement, not a claim of novelty. Native certification and external independent review pending.

## Theorem and complete proof

For any real symmetric trace-zero 5 by 5 matrix H define Q=tr(H^2), R=tr(H^3), T=tr(H^4). Then **4QT+2R^2 >= Q^3.**

Order its eigenvalues x_0 <= ... <= x_4. Put a,b,c,d equal to the four successive gaps divided by 5. They are nonnegative. Trace zero uniquely determines x_i=sum_{j=0}^3 (5*1_{j<i}-(4-j))*g_j, with g=(a,b,c,d). Define U=2bc(b-c)+ac(2b-c)+bd(b-2c), V=2bc(a-d). Direct polynomial expansion gives

4QT+2R^2-Q^3=1250*(U^2+V^2+sum_m k_m a^{m0} b^{m1} c^{m2} d^{m3}).

The complete 62-term integer coefficient list k_m>0 is frozen in coefficients.json. The standalone replay.js constructs the left polynomial from the five linear eigenvalues, subtracts the two squares, and verifies every coefficient is a positive multiple of 1250; no floating arithmetic, sampling, optimization or unproved inequality is needed for this identity. Consequently the expression is nonnegative on the entire nonnegative orthant. This is an exact polynomial certificate of the universal statement. The positive pure a^6 and d^6 terms force a=d=0 at equality; then the polynomial inside parentheses reduces to 4b^2 c^2(b-c)^2. Hence equality iff a=d=0 and (b=0 or c=0 or b=c). Spectra proportional to (-3,-3,2,2,2), (-2,-2,-2,3,3), and (-1,-1,0,1,1) attain equality, including the zero spectrum. At R=0 it proves the sharp T>=Q^2/4, improving the inherited global T>=7Q^2/30 on this slice.

## Independence from existing scalar spectral constraints

At Q=1,R=0,T=7/30 the inherited centered matrix diag(1,1/30) and rank matrix diag(3,17/30) are positive, the skew matrix is positive, and the quartic interval [7/30,13/20] holds. The new inequality fails: 4QT+2R^2-Q^3=-1/15. Thus it cuts a pseudo-spectrum admitted by those scalar blocks, not a physical code or a claim of global separation.

For an additional spectral branch |R|<=h Q (h>=0), the theorem implies the quartet-compatible inequality T-Q^2/4+h^2 Q/2>=0. Combine 2R^2<=2h^2Q^2 with the theorem; divide by 4Q when Q>0; Q=0 forces H=0. This strengthens T>=7Q^2/30 whenever Q>30h^2. On Q>=4 with h=1/4, its guaranteed lower-bound improvement is at least 17/120. An exhaustive branching scheme must also include R>=h Q and -R>=h Q; these linear inequalities use the existing q2 and q3 quartet lifts, and cannot be omitted. No actual solver feasibility or infeasibility run has been performed with this partition.

## Exact six-point lift

For a kissing code X of N>=6 unit vectors put A_i=x_i x_i^T-I/5, H=sum_i A_i. Each trace power tr(H^k) expands as a sum over ordered words of k labels of tr(A_{i1}...A_{ik}). Products QT, R^2 and Q^3 have total word length six. For every term involving exactly j distinct labels, its expectation under a uniformly random 6-subset, multiplied by binom(N,j)/binom(6,j), exactly recovers that term in the full-code sum: the inclusion probability is binom(6,j)/binom(N,j). Apply the factor to each term individually, including repeated labels. Summing gives an exact six-point kernel whose expectation equals 4QT+2R^2-Q^3, hence is nonnegative for actual codes. No assertion that the degree-six expression is a four-point marginal is made. The branch-conditioned linear consequence above is the immediate four-point route. The replay checks inclusion multiplicity for every six-label word on seven labels.

## Reproduction and limitations

Run node replay.js to recover coefficients and summary. Finite grid and deliberately false stronger coefficient are supplementary controls, not the universal proof. Initial check expected 63 residual terms (the count before subtracting V^2); corrected to 62, independently confirmed with SymPy, all positive, minimum 2. No new global 43-point exclusion, 41-point construction, unrestricted bound, record or novelty claim. Prior spectral constraint source: pinned owner-authored quartet16.js, private exact-fiber commit 34afb67a658866248c1af7e5e46c1fb3fb8d9706; public solver interface https://github.com/zpsparks2026/optimizationproblems/blob/c76e60c77d688b4e57a1c04244cc5576d3e9a380/research-notes/tao-029-continuum-pricing/README.md . No third-party data copied. Tejasvi Singh Tomar reports upper bound 43 (October 2026, DOI 10.5281/zenodo.23638108); Tao catalogue still lists 40–44. No native execution, Governor release, or external independent verification claimed.
