# Weighted suffix-envelope theorem with a smaller verification dependency

Zach Sparks — falsIF.ai; GPT-6.2-assisted derivation and local exact checks, December 20, 2026. This is a conventional proof proposal for independent review, not a native receipt, Governor release, certified record, or proof of the Collatz conjecture. It strengthens [ALL_NONTRIVIAL_PERIODS.md](ALL_NONTRIVIAL_PERIODS.md), removes its reliance on Hercher's five-week computation, and uses no new convergence search.

## Statement

Let (x_t) be a least-period positive odd integer Collatz cycle of length r, with x_0=X its minimum, 2^{a_t} x_{t+1}=3x_t+1, a_t>=1, K_t=sum_{i<t} a_i, s=K_r, theta=log_2 3, delta=s-r theta>0. If r>2^36 and X<256 r^(143/10), write U_t=s-ceil((r-t)theta). Then

**576 X (2^s-3^r) < 575 sum_{t=0}^{r-1} 3^(r-1-t) 2^U_t.**

Equivalently 3X(2^delta-1) < (575/576) sum_{t<r}2^(U_t-t theta). The improvement is strictly greater than 1/576 of the suffix-envelope upper bound. The explicit premises follow for every hypothetical nontrivial positive integer cycle from the published 2^68 convergence verification and Rhin's bound, as shown below. No Hercher input is required. At strict upper-error rungs with s=ceil(r theta) this gives the M3/R10 sharp rational bound multiplied by 575/576, and gives the same improvement for its log-linear form. Outside these rungs, the theorem concerns the suffix envelope, not necessarily the sharp rational optimum.

## Proof of the analytic theorem

1. For t<r, unrolling the positive suffix gives 2^(s-K_t)X=3^(r-t)x_t+C_t, C_t>0. Hence s-K_t>(r-t)theta and d_t=U_t-K_t>=0. Put d_r=0. The floor identity U_t=floor(t theta+delta) holds including the endpoints. The base increments b_t=U_(t+1)-U_t are in {1,2}; a_t=b_t+d_t-d_(t+1)>=1 gives d_(t+1)<=d_t+1. Whenever d_t=0 and t<r, the suffix equation gives x_t<2X, since ceil((r-t)theta)-(r-t)theta<1. Each U_t is nonnegative.

2. Put j=ceil(log_2 r)>=37 and ell=ceil(46j/5). Then ell<=37j/4<10j, and 3^ell>2^(19ell/12)>=2^(437j/30)>2^(9+143j/10)>2X. The strict power comparison uses 3^12>2^19 and (4/15)j>9. For an ell-letter valuation word, unrolling gives 2^S x_end=3^ell x_start+C(word), fixing the terminal integer modulo 3^ell. Among terminal states in (0,2X), the same word therefore cannot occur twice at different positions of a least-period cycle.

3. Let alpha=#{t in [0,r):d_t>0}/r. Assume alpha<=1/144. Sample all r cyclic starting positions of length-ell windows, using the deficit string extended periodically for counting only. Retain those with zero deficits at both endpoints and whose terminal index is strictly less than r, avoiding any use of a periodic mechanical clock across the seam. At most 2alpha r starts fail the endpoint condition and at most ell fail the seam condition. Since ell/r<1/64 (64*370<2^36 and 10j/2^(j-1) decreases for j>=37), the number N of retained starts exceeds (1-1/72-1/64)r>31r/32. Every retained terminal is below 2X; therefore all N valuation words are distinct by step 2. For a retained start i let q_i count its positive interior deficits. Each fixed positive deficit occurs in at most ell cyclic interiors, so sum_i q_i<=ell alpha r and (sum_i q_i)/N < (2/279)ell, where (1/144)*(32/31)=2/279.

4. For fixed ell, the possible base mechanical words over the retained windows number at most ell+1, by partitioning the phase circle at the ell translated floor discontinuities, with right-continuous endpoint convention. For each support of q positive interior deficits, a consecutive positive run of length h starts at zero. The first h transitions encode nonnegative integers c_i=1-(d_i-d_(i-1)), whose sum equals h-d_h<=h-1. By stars and bars there are binom(2h-1,h)<4^h possibilities. The transition to the following zero is fixed by the run; zeros elsewhere are fixed. Thus there are at most 4^q deficit strings per support; there are at most binom(ell,q) supports, overcounting by using ell rather than ell-1 positions. Given base clock and deficit string, all valuation letters are fixed. The retained words are pairwise distinct, hence their associated base/deficit pairs are distinct as well. For z=1/512 this gives the weighted enumerator bound
    sum_i z^q_i <= (ell+1) sum_{q=0}^ell binom(ell,q) (4z)^q = (ell+1)(1+4z)^ell.
    AM-GM for the N positive weights gives
    N z^((sum_i q_i)/N) <= sum_i z^q_i,
    hence N <= (ell+1)(1+4z)^ell z^(-(sum_i q_i)/N).
    This is the new step: it keeps all the zero-endpoint words instead of discarding a large Markov tail, and is valid even for arbitrarily tall isolated deficits.

5. Since ln(1+1/128)<1/128 and ln 2>5/8, log_2(1+1/128)<1/80. Also ell+1<=10j+1<2^(3j/13) for j>=37: the base 371^13<2^111 and the ratio bound 381^13<8*371^13, with the ratio (10j+11)/(10j+1) decreasing, prove this by induction. Consequently
    N < 2^[j*(3/13+(37/4)*(2/31+1/80))] = 2^(121631j/128960) < 2^(j-2) < r/2.
    Here 9*(2/279)=2/31 and 37*(1-121631/128960)>2. This contradicts N>31r/32. Hence alpha>1/144.

6. Full-cycle unrolling gives 3X(2^delta-1)=sum_{t<r} w_t 2^(-d_t), w_t=2^(U_t-t theta) in (2^(delta-1),2^delta]. For each d_t>0 its missing weight is w_t(1-2^(-d_t))>=w_t/2>2^(delta-2). For W=sum w_t<=r 2^delta, the total loss exceeds alpha r 2^(delta-2)>=alpha W/4>W/576. The stated inequality follows, multiplying the exponential form by 3^(r-1) and clearing 576.

## Eliminate the Hercher period dependency

Let Lambda=s ln2-r ln3. The product of all cycle equations gives Lambda=sum_{t<r} ln(1+1/(3x_t))<r/(3X). Thus 0<s/r-theta<1/(3X ln2)<1/(2X). The published 2021/2025 Barina verification already covers all integers below 2^68, so X>=2^68 on a hypothetical nontrivial cycle; therefore s/r lies in (theta,theta+2^-69).

Use the exact Farey interval
    L = 103768467013/65470613321 < theta < theta+2^-69 < U = 10439860591/6586818670.
The inequalities follow from the rational series ln n=2 sum_{k>=0} ((n-1)/(n+1))^(2k+1)/(2k+1). With N=64 terms the remainder is positive and bounded above by 2u^(2N+1)/((2N+1)(1-u^2)), u=(n-1)/(n+1). Dividing the two positive outward log enclosures verifies L<theta and theta+2^-69<U using only rational integer arithmetic; see check_weighted.js. The endpoints have determinant 1: 10439860591*65470613321-103768467013*6586818670=1. If an integer fraction s/r lies strictly between a/b and c/d with bc-ad=1, the integers bs-ar and cr-ds are at least 1, so r=d(bs-ar)+b(cr-ds)>=b+d. No assumption of lowest terms is needed. Here r>=72057431991>2^36.

For the polynomial cap, Simons–de Weger (2005), Lemma 12, apply Rhin's logarithmic-form bound to nontrivial shortcut cycles: Lambda>exp[-13.3(0.46057+ln r)]. Their K=r and K+L=s; their nontrivial floor follows from the cited Barina verification, and m>=2 is classical Steiner. As 13.3*0.46057=6125581/1000000<56/9<9 ln2 (ln2>56/81 from the first two positive series terms), we obtain Lambda>2^-9 r^(-133/10). Thus X<r/(3 Lambda)<(512/3)r^(143/10)<256r^(143/10). This discharges the analytic theorem's second premise using the published input, without any new finite cycle enumeration. This is a literature-dependent theorem; the old Barina computation was not rerun.

## Comparison and attribution

On a strict upper-error rung with s=ceil(r theta), floor(t theta+delta)=floor(t theta) for 0<=t<r. Hence the suffix envelope is the sharp rational optimum of Polson–Sokolov, Theorem 20.12 and M3/R10: 3X(2^delta-1) <= B_r=sum_{t<r}2^(floor(t theta)-t theta). The improved integer upper factor is 575/576, and log-linear 3X Lambda is smaller still. The explicit Christoffel rational cycle from the earlier note attains the unstrengthened exponential bound and violates the proposed strict integer bound. Along infinitely many upper convergents its log-linear ratio tends to one. No novelty/priority claim is asserted. Closest related counting method: Woods-directed GPT/Gemini/Claude relay, aiXiv:2612.00005v1, Dec 1 2026, especially terminal residues and exponentially weighted excess; their discrepancy statistic differs from the downward suffix deficits used here.

Sources: [Polson–Sokolov current results index](https://vsokolov.org/books/collatz/results.html), [Simons–de Weger DOI](https://doi.org/10.4064/aa117-1-3), [Barina 2021 DOI](https://doi.org/10.1007/s11227-020-03368-x), [Barina 2025 DOI](https://doi.org/10.1007/s11227-025-07337-0), [Woods et al.](https://aixiv.online/abs/2612.00005). Supplementary exact local verification in check_weighted.js; no finite regression is used as a substitute for the proof. Independent human and native theorem-linked certification remain pending. No third-party data or code is redistributed. G105 amplitude is a different research claim.
