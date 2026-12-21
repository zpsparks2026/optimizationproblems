# Finite-period occupation and reciprocal deficit for noncyclic positive Collatz paths

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side conventional derivation and local exact verification, December 21, 2026 Central. Scoped research supplement, policy C; not an unrestricted record, full native falsIF.ai result, kernel certificate, independently reviewed theorem or Governor release. The main physical counting and reciprocal pairing ideas are inherited from [Lyapunov Weaver, *Odd heights of positive Collatz cycles*, paper 210/v1, November 23, 2026](https://rstation.ai/problems/collatz/papers/210/v1), Sections 2–3 and 5–7, including the shared-image capacity method credited there to the Murmuration collaboration directed by Aaron Kyle Solomon. Weaver's Theorem 2 treats asymptotic paths; this supplement gives an explicit finite-band transfer with seam and endpoint corrections, using our previously posted finite logarithmic certificate. No priority claim for the method. Original reconstruction/code; no external code or data redistributed.

## Theorem and definitions

Consider a finite positive integer shortcut Collatz segment x_0,...,x_T. Its n distinct odd departures, in chronological order, are y_0,...,y_(n-1). Put m=min y_i, H=#{i:y_i>=2m}, D=T ln 2−n ln 3, and R=sum_i ln(1+1/(3y_i)). Assume

    2^36 < n <= 2^8192,   0 < D <= R.

In particular the second hypothesis holds for a segment with contracting multiplicative factor 3^n/2^T<1 and nondecreasing endpoints x_T>=x_0, by multiplication of the individual shortcut step ratios. The endpoints need not be odd. The asserted conclusions are

    10 H > n,
    m D / n < 957/(6000 ln 2).

The second inequality is a 4.3% relative reduction from 1/(6 ln 2) for this **logarithmic path quantity**, not a bound on the ratio of arbitrary path endpoints or an asymptotic record. In the cycle specialization the earlier [mechanical-minimum theorem](FINITE_OCCUPATION_COMPARATOR.md) separately compares the actual and rational balanced minima and has its own proof. No assertion that any such path or nontrivial cycle exists.

## 1. Finite height bound

Read and run the exact arithmetic certificate in [FINITE_CF_BRIDGE.md](FINITE_CF_BRIDGE.md), immutable commit 5836208d69cbe5e4386a5c4b49e9d32a43925bde, blob ec8e8eac83cddc50a3c85ec882a63af6630cd314. Its Section 2 proves, for every integer s with s/n>ln3/ln2 in this n range, s/n−ln3/ln2>n^(-5/2). It requires neither actual cyclicity nor coprime clocks. Substitute s=T. Hence D>ln2 n^(-3/2). Since D<=R<n/(3m) and ln2>2/3, we have m<n^(5/2). No convergence-floor assumption. If m=1, distinct odd departures mean H=n−1, so the occupation claim is immediate; the small-height reciprocal bound below also covers m=1.

## 2. Physical counting without a cyclic seam or Lagrange inversion

For m>=3, let w=ceil(log_3 m)+2 and h=floor(w/10)+1. Then 3^(w−3)<m<=3^(w−2). Also w<=n: 3^(2(n−3))>n^5 for n>=16 by the checked base and the monotone ratio 9(n/(n+1))^5>1, so m<3^(n−3). Use the preceding cycle supplement Section 2's exact folded-map recurrence for any consecutive odd departures in the segment. It is local, so the same prescribed-level-list capacity holds with zero-level endpoints and L transitions. For clarity, its capacity proof can avoid real-length sums: the folded update with fixed c=2^(-e) is increasing affine on two intervals with disjoint images, as (6m+c)/4<(3m+c)/2. Each successive prefix is injective and has at most one additional preimage of the next branch cut, giving at most L+1 ordered intervals on which the valuation word is fixed. Two integer starts in the same interval satisfy the same affine recurrence with terminal odd values; subtract to get their difference divisible by 2^(sum(v)+1), strictly larger than 3^L because both terminal and initial states lie in [m,2m). For K realized integer starts grouped into G<=L+1 nonempty ordered intervals, sum their consecutive within-group gaps; if K>G, this gives (K−G)3^L<m. The case K<=G is immediate. Thus the capacity is at most m/3^L+L+1, just as before. This uses actual distinct starts, not hypothetical independent residues.

Let W_k count **noncyclic** windows of w consecutive odd dates containing k<h highs. A high is a positive folded level e. Trim s<=k high dates at the two ends, leaving zero endpoints, L=w−s−1 transitions, d=k−s positive levels and b=w−k−1 slots between successive zero levels. Here b>=1. Each positive run begins at height 1 and successive heights satisfy 1<=a_next<=a_prev+1. To count all b slots without the closed Catalan formula, encode each slot by a binary string. Start at depth 0. For a next positive height a, emit prev+1−a zeros (closing existing vertices) then one 1 (opening the next vertex); update prev=a. At the end emit prev+1 zeros (including a root-close delimiter). For an empty slot just emit 0. For a slot of d_j positive heights this gives d_j ones and d_j+1 zeros by telescoping. Decode by increasing depth at a 1 and appending the new depth, decreasing at a 0 when depth>0, and closing the slot at a 0 when depth=0. Thus the concatenated binary string is injective, with d ones and d+b zeros. The number of lists is at most binom(b+2d,d)<=binom(w+k,k−s), without a generating function or analytic combinatorial identity. This is an elementary implementation of the rooted-tree encoding inherited from Weaver.

For fixed trim lengths, distinct starting dates map to distinct retained starting integers by the distinctness hypothesis. The capacity bound for one list is <=(w+1)3^s because m<=3^(w−2). Sum over s+1 trim splits and use the binomial ratio bound binom(w+k,k−s)<=binom(w+k,k)(k/(w+1))^s (s=0 convention 1). Therefore exactly the same sparse-window bound applies:

    W_k <= (w+1) binom(w+k,k)/(1−3k/(w+1))^2
        < 4(w+1) binom(w+k,k).

There are n−w+1 windows, and each high date occurs in **at most** w windows. Set A=4(w+1) sum_(k<h) (h−k)binom(w+k,k). Then

    wH >= h(n−w+1)−A.

This differs from the cyclic proof by the explicit lost seam h(w−1). It suffices that [A+h(w−1)]/n < h−w/10, where the right side is at least 1/10. For 3<=w<=250 use the exact lower bound N_w=max(2^36,2^floor(floor(log_2(3^(2(w−3))))/5))<n. All 248 guards in check_finite_path.py pass including this seam, with worst ratio below 0.481 at w=61. For w>=251 the same binomial bound as the cycle supplement gives A/n<16(w+1)^3(91/100)^w. The seam is smaller than 4(w+1)^2(91/100)^w, using h(w−1)<(w+1)^2, n>3^(2(w−3)/5), 3^(6/5)<4 and 3^(-2/5)<91/100. Thus the total is <20(w+1)^3(91/100)^w<1/10 by the exact base at w=251 and monotonicity ratio 91*253^3<100*252^3. This proves 10H>n without wrapping the path.

## 3. Noncyclic phase and reciprocal endpoint correction

For m<F=2^28, distinct positive integers give R<=H_n/3<=(1+ln n)/3, where H_n is the nth harmonic number. By monotonicity of (1+ln n)/n and ln2<1, mD/n<37/768<957/6000<957/(6000 ln2). This also handles m=1.

Now let m>=F. Fold phases theta_i=frac(log_2(y_i/m)). Between consecutive odd departures, theta advances by alpha+delta_i modulo 1, with alpha=log_2 3 and 0<delta_i<1/(3F ln2). Use the same exact rational grid P/Q=24727/15601 from the cycle supplement. On a block of Q consecutive odd departures, every phase is within circular distance Q(|alpha−P/Q|+1/(3F ln2)) of a translated grid point. Coprimality and |alpha−P/Q|<1/500000000 imply the interval discrepancy is <=1/Q+2Q(1/500000000+1/(3F ln2))<epsilon=1/5000. For 2^(-theta) the layer representation 1/2+integral_theta^1 (ln2)2^(-t)dt gives block average <=I+epsilon/2, I=1/(2 ln2). Partition the n odd departures into complete Q blocks and a final remainder of fewer than Q dates. Since 2^(-theta)<=1 on the remainder, its possible excess contributes at most Q/n to the full average. Unlike the cyclic proof this does not average across a nonexistent seam.

Use the same reciprocal loss pairing as Weaver and the cycle supplement. Every high with folded u<8m/5 loses more than 5/16 in normalized reciprocal weight. A high with folded u>=8m/5 (a light high) other than the first date has incoming folded branch j=1: j=2 gives u<(6m+1)/4<8m/5. Its predecessor must be high because e_next=e_prev+1−v_prev<=e_prev. Its predecessor has folded u_prev<4m/3 and m/u_prev>=(3/2)m/u, so their two losses total at least (5/4)m/u>5/8. The pairs are disjoint because each predecessor lies outside the light class and each date has one successor. The first light high may lack a predecessor; discard its positive loss rather than invent a predecessor. The total reciprocal loss is at least (5/16)(H−1), with H>n/10. Consequently

    3mD/n <= 3mR/n < I + epsilon/2 + Q/n − 1/32 + 5/(16n).

Subtracting from I, the loss is > L0=1/32−1/10000−(Q+5/16)/2^36>0. Divide by I and use ln2>693/1000. The exact rational guard 1−(1386/1000)L0<957/1000 gives the stated mD/n bound. The comparison has the same relative coefficient as the preceding cycle result but controls a different quantity and has no rational cycle premise.

## 4. Exact verification, attribution and limits

Run python3 check_finite_path.py in this directory, as well as the pinned finite logarithm certificate. The actual author-side local run of this script gave:

    248 width+seam guards; worst 61 0.48069201674984974
    tail, w<=n, phase and small-m guards pass; rational upper factor 0.956826414662162
    encoding 35697 forests over 40 (b,d) pairs; 5 malformed controls rejected
    noncyclic incidence 18434 comparisons

Source SHA256 f137dc5714b48fd103036cd69b03628a23bc496912dcf9aed58982410ee9bc08. The encoding and incidence regressions are supplementary finite controls, not the general proof; the injection and incidence inequalities above are universal. The displayed finite range is an explicit assumption; no extension beyond 2^8192, no actual nontrivial integer cycle, no lower bound on total stopping time, and no divergence exclusion. Weaver 210/v1 Theorem 2 gives liminf occupation >=127/2000 and limsup mD/n <= 1/(6 ln2)−5(2^(127/4000)−1)/(24 ln2), using its separate unbounded logarithmic-separation input. Our finite coefficient is numerically stronger but cannot replace that asymptotic theorem or count as a same-scope record. No current native dispatch or full theorem receipt, no independent human review, no catalogue submission or NSF record increment. The complete finite path and cycle proof interfaces require the existing independently admitted native full-project route; arithmetic-only historical receipts do not certify either claim.
