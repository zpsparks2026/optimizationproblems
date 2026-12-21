# A 957/1000 finite-period mechanical-minimum bound: physical octave occupation

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side derivation and exact local computation, December 20, 2026 Central. This is a scoped research supplement (publication policy C), not an unrestricted record, native falsIF.ai result, formal kernel certificate, independently reviewed result or Governor release. The construction combines our pinned finite continued-fraction enclosure with the physical octave-counting and reciprocal pairing method of [Lyapunov Weaver, paper 210/v1, November 23, 2026](https://rstation.ai/problems/collatz/papers/210/v1), especially Sections 2, 3, 5 and 6. Credit also to the Murmuration collaboration directed by Aaron Kyle Solomon for the underlying shared-image capacity estimate and Halbeisen–Hungerbühler for the rational mechanical extremum, as credited there. This is an independently authored reconstruction/finite parameter transfer, not redistribution of external code or data. No claim of priority for those methods.

## Statement and scope

For a least positive nontrivial integer Syracuse cycle with n distinct odd states, total halving count T, minimum m, D0=2^T-3^n and C=sum_{j=0}^{n-1}3^(n-1-j)2^floor(jT/n), the proposed finite-band inequality is

**1000 m D0 < 957 C, for 2^36 < n <= 2^8192.**

Also more than one tenth of the odd states are at least twice the minimum. The period band is the same as the [previous finite CF certificate](FINITE_CF_BRIDGE.md), pinned at commit 5836208d69cbe5e4386a5c4b49e9d32a43925bde, blob ec8e8eac83cddc50a3c85ec882a63af6630cd314. The stated conventional proof depends on that finite exact certificate, not on the external unqualified Chudnovsky theorem, Rhin, or a computational Collatz convergence floor. No restriction on gcd(T,n). No inference outside the band.

## 1. From the finite logarithmic enclosure to height

Write a=log_2(3), lambda=T ln 2-n ln 3. Multiplication of 2^v_i y_(i+1)=3y_i+1 gives lambda=sum_i ln(1+1/(3y_i))>0. The pinned CF bridge gives T/n-a>n^(-5/2), so lambda>ln(2)n^(-3/2). On the other hand lambda<n/(3m), hence m<n^(5/2)/(3 ln 2)<n^(5/2) (ln 2>2/3).

## 2. Occupation count at a variable physical height

The following reconstruction of Weaver's integer capacity and window incidence uses the stronger finite height bound, not the global height assumption in his finite theorem. Fold each odd state as y_i=2^e_i u_i, where m<=u_i<2m, integer e_i>=0; a high is a date with e_i>0. Put c=2^(-e_i). Then u_(i+1)=(3u_i+c)/2^j, j=1 or 2 according as 3u_i+c<4m or >=4m. Also e_(i+1)=e_i+j-v_i<=e_i+1. Since m>=3, 3m<=3u_i+c<8m. For fixed c the two increasing affine branches have disjoint images: their upper/lower separation is (6m+c)/4 < (3m+c)/2. For a specified level list e_0,...,e_L, each folded prefix is injective on [m,2m), and the next branch boundary has at most one preimage, splitting at most one existing affine interval. There are at most L+1 intervals of starting u_0, each fixing every j and hence every valuation.

If e_0=e_L=0, the affine integer identity 2^b y_L=3^L y_0+B, with b the sum of valuations and B>=0, and y_L odd, binds y_0 to one residue modulo 2^(b+1). Since y_L<2m<=2y_0, 2^(b+1)>3^L. The capacity of one interval of length d is at most d/3^L+1. Sum over intervals: any specified level list permits at most m/3^L+L+1 integer starts. This holds also at L=0 with the usual empty recurrence.

Put w=ceil(log_3 m)+2, h=floor(w/10)+1. Then 3^(w-3)<m<=3^(w-2), w>=3 and w<=n (use m<n^(5/2), n>2^36). Let W_k count cyclic windows of w odd dates containing exactly k<h highs. Trim the s high dates before the first and after the last zero level; s<=k, with s+1 choices for trim lengths. The retained list starts and ends at level zero, length L=w-s-1 in transitions. It has k-s positive levels and b=w-k-1 slots between zeros. A positive run of length d, starting at 1 and increasing by at most 1, is encoded by the preorder depths of an ordered rooted tree with d nonroot vertices: the parent is the most recent depth one less. Its count is the Catalan number, whose series U satisfies U=1+zU^2. Thus the number of lists is the coefficient [z^(k-s)] U^b, bounded by binom(w+k,k-s). For b>=1 this follows from [z^d]U^b=b/(b+2d)*binom(b+2d,d) and b+2d<=w+k; here b>=1. Successive binomial ratios bound it by binom(w+k,k)*(k/(w+1))^s (including s=0). Each list's capacity is <=(w+1)3^s by the preceding interval argument. Distinct starting dates for a fixed trim choice are distinct integer states by least-period primitivity. Sum the geometric series with the s+1 factor:

    W_k <= B_k=(w+1)*binom(w+k,k)/(1-3k/(w+1))^2
        < 4(w+1)*binom(w+k,k).

If H is the count of highs in the lap, the total window incidence is wH. Replacing all windows by h highs costs at most A=sum_{k<h}(h-k) B_k, so wH>=hn-A. It suffices that A/n<h-w/10, which is at least 1/10.

For 3<=w<=250 use the exact integer lower bound N_w=max(2^36, 2^floor(floor(log_2(3^(2(w-3))))/5))<n from m<n^(5/2). All 248 comparisons pass with B_k replaced by the strict upper bound 4(w+1)*binom(w+k,k). The largest tested ratio of this upper bound for A to N_w*(h-w/10) occurs at w=61 and is <0.481.

For w>=251 the binomial theorem at success probability 1/11 gives binom(w+k,k)<=(11/10)^w 11^k <=((11/10)*11^(1/10))^w. Consequently A/n <16(w+1)^3 (91/100)^w: use n>3^(2(w-3)/5), 3^(6/5)<4 and ((11/10)*11^(1/10))/3^(2/5)<91/100 (exact tenth-power guard below). At w=251 this is <1/10 and the ratio decreases thereafter, since 91*253^3<100*252^3. Thus H/n>1/10 on the entire band. This is universal scalar induction, not extrapolation of the finite width checks.

## 3. From occupation to a mechanical-minimum gap, without a floor

Let z_i be the positive rational cycle of the lower mechanical valuation word t_i=floor((i+1)T/n)-floor(iT/n), repeated over n dates even if its reduced period is shorter. Its minimum m_bal=C/D0: the affine root formula and the maximizing cut of the centered integer prefix walk show m<=m_bal, since every prefix at that cut is <=floor(jT/n), and every mechanical rotation has prefixes >=floor(jT/n). In the backward affine expansion for z_i, the exponents of each suffix of length k differ by at most one across rotations, and the full-lap term is identical. Comparing sums termwise gives m_bal<=z_i<2m_bal. These facts apply irrespective of gcd(T,n).

Take F=2^28. First handle m<F. Since the odd states are distinct positive integers, lambda<=H_n/3 <=(1+ln n)/3. Hence lambda/n<37/(3*2^36)<1/2, since (1+ln n)/n decreases and ln2<1. The balanced product identity and z_i<2m_bal yield lambda/n>ln(1+1/(6m_bal)), so m/m_bal<6m(exp(lambda/n)-1)<12m lambda/n<148/256<957/1000. The elementary bound exp(x)-1<2x for 0<x<=1/2 follows e.g. from the exponential series and comparison to the geometric series. This case avoids any reliance on a computational convergence floor.

If m>=F, use both laps, with each minimum at least F. For either, the phases theta_i=frac(log_2(y_i/m)) (using the respective minimum and states) advance by a+delta_i modulo 1, where 0<delta_i=log_2(1+1/(3y_i))<1/(3F ln 2). For coprime P=24727,Q=15601, the exact log enclosure below gives |a-P/Q|<1/500000000. Each Q-window is within circular distance d=Q(|a-P/Q|+1/(3F ln 2)) of an equally spaced grid. For every interval the grid's normalized discrepancy is at most 1/Q. Enlarge the interval by d on both sides and use the complement for the reverse inequality; average all cyclic Q-windows, which count each date exactly Q times. The full-lap discrepancy is <=1/Q+2d<epsilon=1/5000. The exact guard uses ln2>2/3. Integrating interval counts gives the folded reciprocal average between I-epsilon/2 and I+epsilon/2, I=1/(2 ln 2), because 2^(-theta)=1/2+integral_theta^1 (ln2)2^(-t)dt. This reproduces the phase-discrepancy argument of Weaver 210, with a different small grid and explicit floor case split.

For the integer lap the loss of reciprocal weight at a date is (1-2^(-e_i))m/u_i. Every high with u_i<8m/5 loses >5/16. A high with u_i>=8m/5 must have incoming folded branch j=1, since the j=2 upper endpoint is <(6m+1)/4<8m/5 for m>=F. Its predecessor is itself high (v>=1), has u_prev<4m/3, and m/u_prev>=(3/2)m/u_i. Hence the pair loses at least (5/4)m/u_i>5/8. These predecessor-high/light-high pairs are disjoint: the predecessor lies outside the light class and each date has only one successor. Summing gives total loss >=5H/16>n/32. The rational balanced lap has all its states in its first octave, so it has no folding loss.

Use ln(1+x)<x and ln(1+x)>=x/(1+x) on the two product identities, which have identical lambda. We obtain

    3m lambda/n < I+epsilon/2-1/32,
    3m_bal lambda/n >= (I-epsilon/2)/(1+1/(3F)).

I-epsilon/2>0 (ln2<1). Dividing and using ln2>693/1000 yields

    m/m_bal < (1+1/(3F))*(1-(1386/1000)*(1/32-1/5000))
            < 957/1000.

This is a complete mathematical transfer conditional on the pinned finite CF certificate being correct, with an explicit finite integer certificate below. The independent human/native full-scope replay is not obtained. No new assumption on T/n outside that certificate.

## 4. Reproducible arithmetic guards

Python 3 standard library only; run the two finite CF enclosures in FINITE_CF_BRIDGE.md first (the prior author-side runs are recorded there). The 248 exact width comparisons and remaining guards here were executed in an independent local BigInt implementation, not a new native run. The equivalent script:

```python
from fractions import Fraction as F
from math import comb, gcd
def logbracket(q,N=40):
    z=F(1,q)
    L=2*sum(z**(2*k+1)/(2*k+1) for k in range(N))
    return L,L+2*z**(2*N+1)/((2*N+1)*(1-z*z))
l2,u2=logbracket(3)
l3,u3=logbracket(2)
P,Q,M=24727,15601,2**28
assert gcd(P,Q)==1
assert max(abs(l3/u2-F(P,Q)),abs(u3/l2-F(P,Q)))<F(1,500000000)
assert l2>F(693,1000) and u2<1
eps=F(1,Q)+2*Q*(F(1,500000000)+F(1,2*M))
assert eps<F(1,5000)
R=(1+F(1,3*M))*(1-F(1386,1000)*(F(1,32)-F(1,5000)))
assert R<F(957,1000) and F(148,256)<F(957,1000)
worst=(F(0),0)
for w in range(3,251):
    N=1<<max(36,((3**(2*(w-3))).bit_length()-1)//5)
    h=w//10+1
    A=4*(w+1)*sum((h-k)*comb(w+k,k) for k in range(h))
    r=F(10*A,N*(10*h-w))
    assert r<1
    worst=max(worst,(r,w))
assert worst[1]==61 and worst[0]<F(481,1000)
assert 11**11*100**10<81*10**10*91**10
assert 3**6<4**5
assert 16*252**3*91**251*10<100**251
assert 91*253**3<100*252**3
print('248 width checks; exact grid, ratio and tail guards passed',worst[1])
```

## 5. Comparator and release scope

Our previous finite-band factor was 95/96, and the older explicit large-period factor 575/576. Weaver's paper 210 reports a factor 995661/10^6 for all nontrivial periods and a limit-superior factor 1-(5/4)(2^(127/4000)-1)<972186/10^6, with its own published height and cycle-floor dependencies. The new finite-band factor 957/1000 is strictly smaller than the reported universal finite coefficient and our prior finite coefficient; it is not an improvement of a limit superior because the band is finite. No claim to a stronger coefficient than every consequence of Weaver's method or any worldwide priority. Indeed this supplement explicitly uses his method. Polson–Sokolov's unrestricted M3/R10 remains open on their results page. Tao's catalogue has no Collatz entry at the checked source and prefers canonical parameter-independent quantities; do not submit this finite, arbitrarily truncated scope as an unrestricted bound. No NSF qualifying record, catalogue submission, full kernel certification, independent verification or Governor release. Outstanding: actual independent operator-admitted native full-project replay of the finite CF and all new physical proof obligations; unbounded proof separate, not claimed. No overlapping asymptotic worker takeover or new paid computation.
