# Depth-gap balancing and open-walk coefficient bounds

Zach Sparks (falsIF.ai), analytical derivation with GPT-6.2, 14 December 2026 Central / 15 December UTC. Provisional conventional analytical refinement, independent review and native/Lean execution pending. Credits: André Röhrig's cycle matching ([PR803](https://github.com/teorth/optimizationproblems/pull/803)) and Terence Tao's block template. We use the pinned original [rooted-walk](https://github.com/zpsparks2026/optimizationproblems/blob/ea3657baaf756c56d99743733bdfc9134ab05ee1/falsifai-research/c85a-exponent-two/rooted-walk/NOTE.md), [interlaced geometry](https://github.com/zpsparks2026/optimizationproblems/blob/598c889e1d984ff0da6f5e8436bd1b26e5c7185a/falsifai-research/c85a-exponent-two/fourier-interlaced/NOTE.md), and [split transfer](https://github.com/zpsparks2026/optimizationproblems/blob/81f6c104aa3f4e9736df121278b7743a1014671b/falsifai-research/c85a-exponent-two/harmonic-transfer/NOTE.md). No third-party code is redistributed. No independent priority for exponent one, new catalogue exponent, native receipt or Governor release.

**Candidate theorem:** for every infinite-dimensional complex Hilbert space H, uniformly in H, as s=log_2(1/eps) tends to infinity,

    m_H(eps) = O(s (log s)^2 log log s).

This reduces the preceding cubic logarithmic overhead by a factor log s. It does not establish the linear logarithmic endpoint.

## 1. Extend the rooted diagonal estimates through the entire degree n

Use exactly the interlaced two-arm labels and two partitions with K>=1, N=8K+1, ell=ceil(log_2 N), n>=K+1, tau=1/n, r=1/(100 sqrt(K ell)), q=4r^2. The matched source polynomial has coefficients s_(c,j) for 1<=j<=K with sum_j r^(j+1) sup_c |s_(c,j)|<=q. The earlier rooted-walk contraction solves the matching through K+1. For each partition fix this same source and now work modulo z^(n+1). The rooted-walk bijection and positive scalar majorant F=S/(1-H0(E+S)) are valid through degree n: the graph is unchanged, and replacing the old cutoff M by n leaves tau*n=1. In the coefficient-family norm at r, H0=5K ell, ||E||<=2q+r^2=9q/4, H0 q=1/500. Consequently the same diagonal fixed-point map on the complete radius-2q ball is invariant and Lipschitz <1/100. Its fixed point w (the positive-degree diagonal correction) is the unique normalized formal diagonal series by degree induction, agrees with the matched lower degrees, and has norm <=2q at r through degree n. This is not an analytic limit in n; every truncated space is complete and all formal sums are finite.

The absolute-majorant argument retains operator order: a gap inverse on a nonroot vertex is the scalar gap inverse times a finite geometric series in -(w_y+tau z^3 d/dz)/gap, where differentiation is truncated at degree n. Coefficientwise absolute values are dominated by multiplication by E=W+z^2, W=sum_m sup_y |w_(y,m)| z^m. This holds before and after an edge factor z; no commutation of derivative with z is asserted. The preceding closed-walk proof uses the constant scalar gap denominators and this normalized perturbation majorant, and therefore is unaffected by the constant similarities below.

## 2. Balance forward edges by center gaps rather than a fixed depth factor

Within a block let d_j=|a_(child j)-a_c| on each arm. The original forward edges have weight 1 and the depth-j return has weight s_(c,j) P_j(c)/2, with |P_j(c)|=prod_(i=1)^j d_i. Use a constant positive diagonal similarity with center entry 1 and child-depth-j entry prod_(i=1)^j (2d_i/r). Every forward weight becomes 2d_j/r. The new return weight has magnitude

    |s_(c,j)| r^j / 2^(j+1) <= (q/(2r)) 2^(-j).

For fixed K all factors are bounded above and below away from zero, uniformly across blocks; hence the similarities are bounded invertible on their respective direct sums and commute with the common unitary label diagonal. The diagonal series is unchanged by uniqueness. The forward norm is <=4 sqrt(2)/r (at most two mutually orthogonal forward images per source); the return norm is the Euclidean norm of its one row, <=q/r by the convergent geometric sum. Thus both edge matrices have norm b<=8/r, as required for the later split transfer.

## 3. Open paths and their constant gap factors

For each root y, expand the normalized y-column off-diagonal recurrence by degree into open directed walks from y to x != y with no later occurrence of y. For each edge arriving at v multiply its edge weight by 1/(a_y-a_v); at that same occurrence insert the normalized gap inverse geometric series from Section 1. This is the exact formal recurrence, including derivative, with all terms truncated. A walk is a succession of forward segments and returns to the center. A forward segment starts either at the root or at the center; no other start is possible.

Use the integer offsets relative to the center. The signs along each arm alternate, first positive, and absolute offsets are <=K+1. Every difference has magnitude <=2K+2<N/2. In a segment starting at the root on an arm, the first destination has the opposite sign, so d_v/|a_y-a_v|<=1 by chord monotonicity. If the root is the center the ratio is exactly 1. In a segment starting at the center with a noncenter root, the first destination has offset 1 or 2. Since every nonzero gap is >=4/N and the first center gap <=4 pi/N, the first ratio is <=pi<4. At all later opposite-sign destinations the ratio is <=1 by chord monotonicity. At same-sign destinations use d_v<=2 and |a_y-a_v|>=4/N to get ratio <=N/2<=5K. Among positions after the first in a segment of length l there are at most floor(l/2) same-sign destinations: for a root-starting segment the first is opposite; for a center-starting segment the first is exempt and signs alternate. Thus the product of ratios on any forward segment is <=4*(5K)^floor(l/2) <=(4 sqrt(5K))^l. Including balanced weights 2/r per edge, the product is <=T^l for T=18 sqrt(K)/r, since 8 sqrt(5)<=18.

For a return edge into the center the root is noncenter (otherwise the open walk would terminate at the forbidden root), so its factor is <=3K q/(2r)*2^(-j)=6Kr*2^(-j)<=T*2^(-j), using Kr^2=1/(10000 ell). Hence for every allowed walk of length l, the product of constant absolute edge/gap factors is bounded by T^l times the product of 2^(-j) over its returns. This product bound is path-local and does not require individual forward multipliers to be uniformly <=T.

## 4. Operator norm bound via a positive adjacency majorant

Set R=r/(1000 sqrt(K)); thus TR=18/1000. The norm of the normalized gap inverse perturbation majorant at R is <=(1-3K(2q+R^2))^(-1)<=2, since R<=r, q=4r^2 and 3K*9q/4=27/(10000 ell)<1/2. This estimate applies at every vertex occurrence and to compositions, even if the derivative acts on earlier factors. Thus, evaluating absolute coefficients at R, the contribution of a length-l path is bounded by (2TR)^l times its product of return attenuations. A precise justification is coefficientwise induction using multiplication by the positive series E and z; evaluation at R is multiplicative for these scalar positive majorants.

Let W be the nonnegative adjacency matrix with forward weights 1 and return weights 2^(-j), entries indexed destination, source. Both row and column sums are <=3 (center return sum <2, center forward outdegree 2, noncenters each have one incoming forward and at most one forward plus one return). Removing forbidden paths only decreases absolute majorants. Therefore for every m>=1, entrywise

    R^m |(G_m)_(xy)| <= sum_(l>=1) (2TR)^l (W^l)_(xy).

Indeed the entire absolute coefficient series at R is bounded by the right side, and the same bound holds for each coefficient separately. The row and column sums of the right side are <=sum_(l>=1)(6TR)^l = (108/1000)/(1-108/1000)<1. By the Schur test, ||G_m||<=R^(-m) in operator norm, uniformly on every block, hence on the bounded direct sum. The diagonal coefficients satisfy ||Lambda_m||<=2q r^(-m)<=R^(-m) for m>=1 by Section 1, while the degree-zero diagonal is unitary. No conversion from a per-column norm to a full operator norm is assumed; the common entrywise matrix majorant controls both row and column sums. This is the key improvement over the global Fourier inverse.

We have L=1/R=100000 K sqrt(ell), with b<=L. All hypotheses of the pinned split transfer are met. It gives actual bounded D,X on E^n, and by the same tensor amplification on every infinite-dimensional H, with norm product <=B and commutator error <=B*2^(-n), where

    B=7680 L^(2+4/K) n^(1+2/K).

Take K=ceil(log_2 n) for n>=4; then n>=K+1, n^(2/K)<=4, and L^(4/K) is bounded. Since L^2=10^10 K^2 ell, B=O(n (log n)^2 log log n). For all sufficiently large s take n=ceil(2s); eventually B<=2^(n/2), giving the stated error and bound. This proves a quantitative candidate refinement of the already claimed exponent one, not the exact O(s) endpoint.

## 5. Reproduction and limitations

Run node check.js. The exact finite integer checks verify sign-count and chord-distance premises (not the sine inequality itself), weighted adjacency row/column sums using powers of two, and scalar constant margins. Nonalternating sign-count controls show the combinatorial premise cannot be discarded. The universal argument is Sections 1–4 with its pinned prerequisites; finite checks do not independently certify the complex operator theorem. No native execution, independent admission, independent review, kernel certification, new catalogue submission, NSF record or Governor release is claimed. The next obligation is reducing the remaining same-sign path inverse-gap growth, or redesigning the label order while preserving uniform prefix residue leakage.
