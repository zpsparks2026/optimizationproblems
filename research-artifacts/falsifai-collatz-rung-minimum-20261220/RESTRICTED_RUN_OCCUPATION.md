# Restricted high-run encoding improves asymptotic Collatz octave occupation

Zach Sparks / falsIF.ai; GPT-6.2-assisted conventional mathematical derivation and author-side local exact checks, December 21, 2026. Original reconstruction, public research note for independent scrutiny. The physical count, nearly rigid floor-vector argument, phase weighting and reciprocal pairing are inherited from Lyapunov Weaver, [Odd heights of positive Collatz cycles, paper 210/v1, 23 November 2026](https://rstation.ai/problems/collatz/papers/210/v1), especially Sections 2, 4–6; the shared-image capacity method is credited there to the Murmuration collaboration directed by Aaron Kyle Solomon. The new step is a restriction on the *second* positive level of a run, using its succeeding floor increment. No claim of priority for the underlying methods. This note uses the published Bondareva–Luchin–Salikhov theorem explicitly; it does not reprove that theorem. No native full-theorem receipt, independent human review, Governor release, catalogue entry or claim of a world record.

## Statements

Let consecutive odd departures of a positive shortcut Collatz segment be distinct, with count n, minimum m, H=# of those departures at least 2m. Write a=128/25 and p=13/200. For any family with n tending to infinity and m=O(n^a) with a uniform implied constant,

    liminf H/n >= p.

This occupation statement does not require a contracting segment. It also holds for cyclic windows in least positive integer cycles. For the following corollaries only, use the published logarithmic-form input in Section 3.

For finite shortcut segments with T shortcut steps, put D=T ln2−n ln3 and R=sum ln(1+1/(3y_i)). Assume 0<D<=R (e.g. contracting multiplier with nondecreasing endpoints). Along every such family with n tending to infinity,

    liminf H/n >= 13/200,
    limsup mD/n <= 1/(6 ln2) − 5(2^(13/400)−1)/(24 ln2).

For least positive integer cycles, let m_bal be the positive rational balanced minimum at the same n,T. Then

    limsup m/m_bal <= 1−(5/4)(2^(13/400)−1) < 2429/2500.

Equivalently, for all sufficiently large least odd periods n of hypothetical positive integer cycles, the exact rational inequality is 2500 m(2^T−3^n) < 2429 C, where C=sum_{j=0}^{n−1} 3^(n−1−j) 2^floor(jT/n). The threshold is not claimed explicit. This is stronger than Weaver's reported asymptotic factor 1−(5/4)(2^(127/4000)−1), by monotonicity of the power. No cycle existence or convergence claim; no improvement of an explicit all-period bound or of the previous 957/1000 finite-band factor.

## 1. Count folded floor vectors and bind integer starts

For m>=3 fold each odd value y_i=2^e_i u_i with m<=u_i<2m and integer e_i>=0. Between successive odd dates let v_i>=1 be the actual valuation in 2^v_i y_(i+1)=3y_i+1. Set alpha=ln3/ln2, w=ceil(log_3 m)+2. Then 3^(w−3)<m<=3^(w−2). For large n under the height hypothesis, w<=n, since w=O(log(2n)). If w<14, m is bounded and at most a fixed number of distinct integer states are low, so these cases already have H/n tending to 1.

Take a window of w consecutive odd dates with k<=pw positive levels. Trim s high dates at its two ends, so 0<=s<=k and there are s+1 possible trim splits. The retained list has e_0=e_L=0 and L=w−s−1 transitions; exactly d=k−s positive levels. Its initial phase theta=log_2(y_0/m) lies in [0,1). Define V_i=sum_{j<i}v_j and E_i=sum_{j<i}log_2(1+1/(3y_j)). Exact multiplication of the recurrences gives

    J_i=floor(theta+i alpha+E_i)=V_i+e_i.

Here J_0=0, 0<=E_i<=epsilon=w/(3m ln2)<1 for w>=14. All successive increments j_i=J_(i+1)−J_i belong to {1,2}: the real increments are log_2(3+1/y_i) in (1,2). Two consecutive ones cannot occur, since two successive real increments sum to more than 3 (3^2>2^3), forcing a floor increase at least 3.

For completeness the polynomial floor-vector bound can be recovered directly. As theta varies there are at most L+1 uncorrected vectors floor(theta+i alpha) for i=1,...,L; each coordinate has one breakpoint. A correction raises a coordinate by at most one and can occur only when its uncorrected phase is in [1−epsilon,1). For d0>=1, the nearest integer k0 to d0 alpha obeys max(3^d0,2^k0)<=sqrt(2)3^d0, and the two integers differ by at least one by unique factorization. Integrating 1/x between them and dividing by ln2 gives ||d0 alpha||>1/(2*3^d0). Split 1,...,L into two consecutive groups of size at most ceil(w/2). Distinct indices in a group have circular phase separation greater than epsilon, using ln2>1/2, m>3^(w−3), and

    4w < 3^(floor(w/2)−1)  (w>=14).

The last guard holds at 14 and 15 and propagates by increments of two. Thus each group contributes at most one corrected coordinate. There are O(w^3) possible J vectors. This bound is independent of m and n except through w. No equidistribution or unbounded logarithmic-form theorem is needed here.

Given J and e, v_i=j_i+e_i−e_(i+1) is fixed, hence the entire valuation word. If b=sum v_i, its affine identity is 2^b y_L=3^L y_0+K0 with K0>=0 independent of the start. For two possible integer starts, the two terminal odd values have even difference; subtract and use coprimality of 2 and 3 to get 2^(b+1) dividing the start difference. Any realized word has 2^(b+1)>3^L from m<=y_0,y_L<2m. Consequently there are at most m/3^L+1<=2*3^s possible starts in the bottom octave. Distinct retained dates under each fixed trim split give distinct starts, for either a path or a least cycle.

## 2. The new restricted run code

Every positive run starts at height 1 immediately after a two, since e_(i+1)−e_i<=j_i−1. Inside a run, heights are positive and increase by at most one. A length-d run is bounded in number by the Catalan count c_d: encode it as preorder depths of a rooted ordered tree with d nonroot vertices, or the root-delimited binary word in FINITE_PATH_TRANSFER.md. The generating function C(t)=sum c_d t^d is the smaller solution of C=1+tC^2 for 0<t<1/4, by the elementary first-return decomposition of a Dyck word. The other solution is excluded by continuity from C(0)=1; convergence follows from c_d<=4^d.

Classify the K twos of J into B twos immediately followed by another two, and A=K−B others (including a possible last transition). For an A slot, if a positive run has length at least two, its second height must be 1 because the succeeding increment is 1. Deleting the initial height 1 leaves an unrestricted positive run of length d−1 starting at 1. Thus the allowed run counts in such a slot are bounded by c_(d−1) for d>=1 and 1 for d=0; its series is E(t)=1+tC(t). A terminal slot with no succeeding transition permits no longer run and also satisfies this upper bound. For B slots retain C(t).

Encode each actual run at its starting two by its full depth list, or an empty list if no run starts there. This is injective because the slot determines the starting date and the lists recover all positive heights; all other dates have height zero. Ignoring infeasible overlaps only overcounts. Therefore for fixed J, the number of retained level lists with d positive dates is at most the coefficient [t^d] E(t)^A C(t)^B. This is the structural refinement: a two followed by a one is not an unrestricted Catalan slot.

There are L−K ones and no adjacent ones, so the number A of runs of twos lies between L−K−1 and L−K+1 (including endpoint cases). Hence B<=2K−L+1. Also K=J_L−L <(alpha−1)L+2. Use alpha<317/200, verified by 3^200<2^317. At t=9/100 the smaller Catalan root is C=10/9 and E=11/10. Since C/E>1 and E>1,

    E^A C^B = E^K (C/E)^B
      <= const * exp(L[(17/100)ln C+(83/200)ln E]).

Here K<(.585)L+2, B<(.17)L+5; the constant E^2(C/E)^5 is independent of the word. Coefficient positivity bounds [t^d] by t^(−d) times this value. Sum over trim s, using capacity 2*3^s and s+1 trim splits, then k<=pw. The geometric sum in s is bounded because 3t<1, and the sum in k is at most a constant times t^(−pw). With L<=w and the floor-vector bound, the number of sparse windows is at most O(w^3 exp(w rho)), with

    rho=(17/100)ln(10/9)+(83/200)ln(11/10)−(13/200)ln(9/100).

The strictly positive entropy margin is certified by the exact comparison

    (10/9)^544 (11/10)^1328 (100/9)^208 < 3^625.

This is equivalent to (128/25)rho<ln3. Under m=O(n^(128/25)), w<=(128/25)ln n/ln3+O(1), making the sparse-window count o(n), uniformly with the fixed implied constant. All other windows contain more than pw highs. There are n−w+1 windows for a linear path (or n for a cycle) and each high is in at most w windows. Thus wH>=pw(n−w+1−o(n)), proving liminf H/n>=p. No extrapolation from sample paths and no cyclic seam added to the linear case.

## 3. Published theorem supplies height for cycles and contracting paths

The external input is Theorem 1 on page 18 of I. V. Bondareva, M. Yu. Luchin, V. Kh. Salikhov, *Symmetrized polynomials in a problem of estimating of the irrationality measure of number ln 3*, Chebyshevskii Sbornik 19(1), 15–25 (2018), [DOI 10.22405/2226-8383-2018-19-1-15-25](https://doi.org/10.22405/2226-8383-2018-19-1-15-25), [primary source](https://www.mathnet.ru/eng/cheb619). Its actual statement concerns the linear form h1 ln2+h2 ln3+h for integer coefficients and H0<=max(|h1|,|h2|), with absolute lower bound H^(-4.116201). It is not merely the irrationality measure corollary for ln3. The displayed theorem was checked directly on the original page; its published proof was not independently replayed or admitted natively in this run.

For a positive shortcut segment, log(x_T/x_0)=R−D. In the stipulated 0<D<=R case, D<=n ln(4/3), so n<=T<=2n, even when m=1. For sufficiently large n substitute h1=T,h2=−n,h=0. Then D>(2n)^(-4.116201) and D<=R<n/(3m). Therefore m<(2^4.116201/3)n^5.116201, in particular O(n^(128/25)). The unknown threshold H0 is harmless in this asymptotic assertion but cannot justify an explicit finite threshold or bridge a finite cutoff. For a full cycle D=R and the odd minimum is the full minimum. This argument imports only the published 2018 theorem, not the Chudnovsky preprint, the finite CF certificate, G060, G064/G065, or a Collatz convergence verification floor.

## 4. Reciprocal loss and exact mechanical comparison

Write theta_i=frac(log_2(y_i/m)), w_i=2^(−theta_i), and loss Lcal=sum (1−2^(−e_i))w_i. We include the phase transfer to clarify uniformity and avoid any need to assume the minima tend to infinity for the occupation proof. Along n distinct positive odd dates R<=H_n/3=O(log(2n)) by distinctness, where H_n denotes the harmonic number. The phases advance modulo 1 by alpha+delta_i, delta_i=log_2(1+1/(3y_i)). The total positive correction is O(log(2n)). For fixed coprime P,Q approximating irrational alpha, split the dates into blocks of Q and a remainder of at most Q−1. The circular distance in a block from the translated Q-point rotation grid is at most Q|alpha−P/Q| plus that block's total correction. Counting on intervals, by expanding each endpoint by this distance, the normalized discrepancy for the whole list is at most 1/Q+2Q|alpha−P/Q|+2Q sum delta_i/n+Q/n. (An expanded interval covering the whole circle only improves the upper bound.) By elementary Dirichlet approximation there are arbitrarily large Q with |alpha−P/Q|<=1/Q^2, since alpha is irrational by unique factorization; first hold Q fixed as n grows, then let Q grow. Thus the discrepancy tends to zero, uniformly over the stipulated families. Integrating the identity w_i=1/2+integral_(theta_i)^1 (ln2)2^(−t)dt gives mean folded weight I+o(1), I=1/(2ln2). Also any subset of rn dates has normalized sum of folded weights at least (2^r−1)/(2ln2)−o(1), uniformly in 0<=r<=1, by integrating the lower count max(0,r−1+t−epsilon_n) in [0,t), where epsilon_n is the discrepancy. This is the same rearrangement principle used in Weaver §5.

For m>=16 choose lambda=49/32 and s*=16/49=1/(2lambda). Call a high light if u_i>=lambda m. The folded update is u_(i+1)=(3u_i+2^(−e_i))/2^j, j=1 or 2. The j=2 image is <(6m+1)/4<lambda m, so every light high with a predecessor has incoming j=1. Its predecessor is high (e_next<=e_prev), has u_prev<4m/3<lambda m, and reciprocal folded weight at least 3/2 times that of the light high. These pairs are disjoint: the predecessors are outside the light class and each date has only one successor. Their losses are at least 5/4 of the light weight. Each remaining nonlight high loses at least s*. On a linear path the first date may be an unpaired light high; drop its loss and count b=1 if so, b=0 otherwise. For a cycle b=0.

If there are rn pairs and f=(H−b)/n, then 2r<=f and

    Lcal/n >= s*(f−2r) + G(r) − o(1),
    G(r)=5(2^r−1)/(8ln2).

The tangent to the convex G at p/2 has slope A0=(5/8)2^(p/2)<2s*, as certified by 2^13*245^400<256^400. Thus the right side is >=G(p/2)+(A0/2)(f−p)+(s*−A0/2)(f−2r)−o(1)>=G(p/2)−o(1). Since 3mD/n<=3mR/n<=mean folded weight−Lcal/n, the path limsup follows. When m<16, mD/n<=16R/n tends to zero, and the same conclusion holds.

For cycles put C=sum 3^(n−1−j)2^floor(jT/n), D0=2^T−3^n. Iterating the affine recurrence shows that the periodic root of any valuation word with prefix counts V_j is sum 3^(n−1−j)2^V_j /D0. At a maximizing cut of the periodic centered prefix V_j−jT/n, each subsequent prefix is <=floor(jT/n). The lower mechanical word t_j=floor((j+1)T/n)−floor(jT/n) has all rotations' prefixes >=floor(jT/n), and hence m_bal=C/D0 is its minimum and m<=m_bal. Its positive rational states z_i all lie in [m_bal,2m_bal): the backward affine root sum has each suffix valuation exponent differing across rotations by at most one and the full-lap exponent identical, which gives a strict factor-two comparison. This is the classical mechanical extremum, as in Weaver §6 and Halbeisen–Hungerbühler, and does not need coprime T,n.

The rational lap has the same D, so D/n<=R/n tends to zero and D/n>=ln(1+1/(6m_bal)) force m_bal to infinity. Its phases obey the same block argument, since their total correction is D/ln2=O(log(2n)), even if the lap repeats. No folding loss occurs on this lap. By x/(1+x)<=ln(1+x)<=x, the rational identity gives 3m_bal D/n tending to I. Divide the integer limit inequality by this positive limit to obtain

    limsup m/m_bal <= 1−(5/4)(2^(13/400)−1).

The exact guard 2^13*3125^400>3196^400 implies this endpoint is strictly below 2429/2500. Weaver's stated comparator has exponent 127/4000<13/400, so the improvement is in the same asymptotic normalization, not a comparison to the finite-period result. At the strict upper-error rungs with T=ceil(n alpha) and delta=T−n alpha a strict record minimum of the upper errors, floor(jT/n)=floor(j alpha) for 0<=j<n. The corresponding sum B_n(delta) in Polson–Sokolov's M3/R10 therefore equals the normalized mechanical numerator 3C/3^n; this eventually implies 3mD<(2429/2500)B_n(delta) and m<(2429/2500)B_n(delta)/(3(2^delta−1)). This is a quantitative refinement of the reported earlier occupation result, not priority for M3/R10 or a solution of the conjecture.

## 5. Reproducibility, status and scope

Run python3 check_restricted_runs.py (standard library, exact integers/rationals). Actual author-side local stdout:

    exact entropy, phase separation and algebraic comparator guards passed
    words 374 profiles 590689 coefficient checks 3539 run slot checks 897715
    rational upper limit 310991/320000 less than 243/250

The last printed bound is the weaker direct pairing control, not the asserted convex-pairing endpoint; the exact stronger endpoint/tangent guards are in the script. The enumeration of abstract level profiles validates the restriction and injection on small instances; it does not replace the universal proof. Source SHA256 4008cbc4d04fbf9ef662b5fe97fb087d9a033d6264e6ecbd9b12b50e315c1950. The published logarithm theorem is cited, not redistributed. This work is a conventional author-side proof proposal with exact finite guards and an explicitly identified published analytic dependency. It has not received native falsIF.ai full-theorem validation or independent review. A qualified native full-project evaluation must bind the actual odd subsequence, integer residue capacity, restricted run injection, asymptotic floor-vector/entropy, external theorem scope and reciprocal comparison. No inference of a Governor release. Tao's optimization catalogue has no directly matching Collatz entry as checked December 21; a limsup along possibly nonexistent nontrivial cycles is not an established standalone optimization constant. No catalogue PR or NSF qualifying record claimed. The finite 957/1000 theorem remains separate; no claimed explicit threshold for the new asymptotic corollary. The independent cycle-amplitude G060/G066 and externally dependent G064/G065 are separate research lanes.
