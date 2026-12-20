# Large-period canonical minimum gap without a convergence-frontier dependency

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side mathematical review, 20 December 2026. Conventional proof supplement, not native certification, Governor release, an independently verified record, or a resolution of Collatz. The unchanged factor is 575/576. This supplement removes an unnecessary computational premise for the large-period theorem and clarifies rational least-period attainment and comparison to prior art. It does not assert a new world record.

## 1. Exact large-period theorem and its dependency

Let a least-period nontrivial positive odd integer cycle satisfy
`2^{a_t} x_{t+1}=3x_t+1`, with r distinct odd states, a_t>=1, s=sum a_t, X=min x_t, and r>2^36. Write Lambda=s ln 2-r ln 3, D=2^s-3^r and
`C=sum_{t=0}^{r-1} 3^{r-1-t} 2^floor(ts/r)`.
Then the author-side proposed theorem is

**576 X D < 575 C.**

In this large-period statement no assumption of a minimum floor X>=2^36, no large Collatz convergence computation, and no Hercher computation are needed. The classical logarithmic estimate of Rhin, as transferred in Simons–de Weger (2005), remains an external literature input. The separate corollary covering every hypothetical nontrivial cycle, with no stated period restriction, still needs the published period-floor argument. See [earlier canonical proof](CANONICAL_WEIGHTED_ALL_S.md) and [earlier Farey argument](WEIGHTED_ALL_PERIODS.md).

Multiply the recurrence to get Lambda=sum ln(1+1/(3x_t))>0 and lambda=s/r in (log_2 3,2), since X>1. If X>=2^68, apply Simons–de Weger (2005), Lemmas 8 and 12 (pp.59,61; source lower floor on p.53 is 301*2^50; our case hypothesis alone implies that floor). Here K=r and K+L=s. Nontrivial one-local-minimum cycles are excluded by Steiner, as cited in that paper. The bound is Lambda>exp[-13.3(0.46057+ln r)]>2^-9 r^(-133/10): indeed 13.3*0.46057<56/9<9 ln2, using the first two positive atanh terms for ln2. If instead X<2^68, the single factor at the minimum gives Lambda>=ln(1+1/(3X))>1/(3X+1)>2^-70>2^-9 r^(-133/10), since r>2^36. Thus the needed lower bound holds in both cases without using a result that all minima exceed any particular threshold. This is a case-split dependency repair, not a new irrationality measure.

Rotate at a maximizing centered cut, write p_t=sum_{i<t} a_i, b_t=floor(t lambda), d_t=b_t-p_t>=0, periodically extending d, and p,b with increment s. This is the classical canonical mechanical coordinate method. Put A=2^lambda/3>1. Every clean state (d_t=0) is below H=2/[3(A-1)], by the rotated affine identity:
`(A^r-1)x_t=sum_{i<r} 2^{p_{t+i}-p_t}/3^{i+1} < (2/3)sum_{i<r} A^i`.
The strict bound follows since p_{t+i}-p_t<=b_{t+i}-b_t<i lambda+1. Also H<2r/(3 Lambda)<512r^(143/10), using exp(y)-1>=y.

## 2. Elementary large-defect case, credited to Weaver

If A^r>=2, the following elementary version of Weaver paper 113/v1, equations (18)–(19), handles this range without the weighted-window proof or any period/minimum threshold. Let k be the number of clean states and h=r-k. Distinct positive odd integer clean states exceed one, so k<H/2=1/[3(A-1)]. The binomial bound (1+x)^k<=1/(1-kx) for x>=0, kx<1, implies A^k<3/2. Hence A^h>(2/3)A^r.

Let c be the canonical root and V_t=2^b_t/3^t=A^t 2^-{t lambda}. The relative numerator loss is
`1-cD/C=sum V_t(1-2^-d_t)/sum V_t`.
Every dirty state loses >A^t/4, whereas V_t<=A^t. The sum of h distinct powers of A is at least sum_{t<h} A^t. Consequently
`1-cD/C>(A^h-1)/(4(A^r-1)) > ((2/3)A^r-1)/(4(A^r-1)) >= 1/12`.
The last inequality is exactly A^r>=2. This is stronger than 1/576 but is inherited from Weaver, not our new bound. In particular large total defect needs neither an effective mass estimate involving X nor a fresh irrationality argument.

## 3. Small-defect case, with finite integer certificate

Suppose 1<A^r<2. Normalize w_t=A^(t-r+1), S=sum w_t. Because Lambda<ln2<3/4, exp(-y)>=1-y gives S>5r/8. Bernoulli gives A-1<1/r. Set j=ceil(log_2 r)>=37, ell=ceil(46j/5). As in our canonical proof, ell<10j, ell<r, and
`3^ell>2^(437j/30)>2^(9+143j/10)>=512r^(143/10)>H`.
Here 3^12>2^19 and (4/15)j>9. Also ell(A-1)<20j/2^(j-1)<1/1025, so the binomial geometric-series bound gives A^ell<1025/1024=M. The simple scalar base and monotone ratio establish these inequalities for all j>=37.

Let alpha be the fraction of total weight S on dirty indices. If alpha<=1/144, retain cyclic windows of ell odd departures ending at t for which both d_(t-ell) and d_t are zero. The seam inequality w_t<=A^i w_(t-i mod r) follows directly from the normalization for 0<=i<=ell. Thus the sum N of retained terminal weights satisfies N>=S-(1+A^ell)alpha S>(31/32)S>r/2. For q_t the number of dirty interior positions and Q=sum_retained w_t q_t, the same shift estimate gives Q<=ell A^ell alpha S, hence Q/N<b ell, b=1025/142848.

For each retained window the ell-letter valuation word determines the terminal modulo 3^ell by the integer affine recurrence (the coefficient 2^v is invertible). Because the terminal is clean and in (0,H), and H<3^ell, these words are pairwise distinct in the least integer cycle. A mechanical base window has at most ell+1 possibilities by its floor-phase partition. For any support of q positive interior deficits the paths number at most 4^q: on a run of a positive entries, each increase is at most one, and subtracting each of the first a increments from 1 encodes a nonnegative integer list with sum at most a-1. The final return to zero is determined. The number of such lists is binom(2a-1,a)<4^a. Hence the word count with q dirty interior entries is at most (ell+1)binom(ell,q)4^q. No assertion that all encoded words are physically realized is needed. Since w_t<=1, put z=1/512 to get
`U=sum_retained w_t z^q_t <= (ell+1)(129/128)^ell=F(j)`.

For q,k nonnegative integers, the discrete supporting line z^q>=z^k[1+(1-z)(k-q)] follows by the binomial theorem when q<k, equality when q=k,k+1 and a negative right side otherwise. Let L(y)=z^floor(y)[1-(1-z){y}]. It is positive and decreasing, and L(y+1)=zL(y). Summing the supporting line for k=floor(b ell) gives U>=N L(b ell)>2^(j-2)L(b ell).

The required strict inequality F(j)<2^(j-2)L(b ell) is verified for j=37,...,51 by clearing denominators (see code). For a step j to j+15, ell increases by 138, and 1025*138<142848 implies L(b(ell+138))>L(b ell)/512. The right side increases by a factor >2^15/512=64; F increases by <8, using ell>=341, (ell+139)/(ell+1)<2 and (129/128)^80<2. Induction on the 15 residue classes covers every j>=37. Thus the bounds on U contradict each other. It follows that alpha>1/144. The numerator comparison in section 2 gives relative loss >alpha/4>1/576; X<=c concludes the theorem. No new finite convergence search is used. This exact integer certificate was previously developed privately; the supporting-line and uniform induction are included here to make the proof self-contained apart from the cited classical inputs.

## 4. Rational least-period comparator: the coprimality qualification

For positive integers r,s with 2^s>3^r, let g=gcd(s,r), q=r/g. The lower mechanical word b_(t+1)-b_t has positive letters and period q. Its odd rational cycle is given by the rotated numerators
`C_j=sum_{t<r}3^(r-1-t)2^(b_(j+t)-b_j)`, x_j=C_j/D,
where b is extended by the same floor formula. The affine recurrence 2^(b_(j+1)-b_j) C_(j+1)=3C_j+D is exact and every C_j,D is odd, so the valuations are exactly these letters (odd rational means numerator and denominator odd). The floor identity b_(j+t)-b_j>=b_t gives x_j>=C_0/D. If the fractional part of js/r is positive, choose t<q with fractional part ts/r=1-{js/r}; then a summand is strictly larger. Thus equality at the minimum occurs exactly when q divides j. In particular the least period is q, not r when g>1.

For an arbitrary positive odd rational cycle of least period r and total s, the maximizing cut gives the same canonical upper cap C/D. If g>1, equality would force all deficits zero, contradicting the least-period property. In that case at least one t>=1 is dirty, so even the simple strict bound
`X D <= C-(1/2) min_{1<=t<r}3^(r-1-t)2^b_t`
holds. We do not claim this latter estimate is sharp. This distinction corrects any loose reading of “sharp rational cap at every s”: attainment with the *same least period* is guaranteed for coprime (s,r), not nonprimitive pairs. The previously exhibited strict-rung witness (s,r)=(217976794617,137528045312) is coprime and remains exact, and thus the new integer bound is genuinely false for that same-period rational cycle. See [explicit witness and its proof](SEARCH_FREE_M3_AUDIT.md). No need to expand its huge integers or enumerate its states.

## 5. Exact comparison to Weaver's optimized prior-art range

Weaver, paper 113/v1 (6 Nov 2026), already establishes the qualitative gap. Its Remark 4 allows a density parameter 0<rho<1/2 with B*tau_4(rho)+tau_8(rho)<ln3, where tau_a=J(rho)+rho ln a and J is the binary entropy using natural logs. Its corresponding eventual finite and asymptotic gaps are gamma/16 and gamma/8, gamma=rho/(1+rho). We compare the displayed proof family only, not every possible use of prior methods or smaller valid separation exponent.

For the *same* inherited explicit logarithmic input, B=68/5 is valid for the large-period actual cycle pairs: 1-exp(-Lambda)>=Lambda/(1+Lambda)>2^-10 r^(-133/10)>r^(-68/5)>s^(-68/5). The middle comparison uses r>2^36; for Lambda>=1 the first expression is >=1/2, giving the same lower bound. Weaver states a power-separation assumption for all integer pairs; this restricted estimate is sufficient for those steps of its proof applied to these cycles, not a claim about all pairs.

For any B>=133/10 and rho>=1/71, the left side of the admissibility test exceeds ln3: tau_a is increasing up to 1/2, and at rho=1/71, J>=rho ln(1/rho)+(1-rho)rho. Using ln71>4, ln4>4/3 and ln8>2 gives the exact lower bound 96949/75615>9/8>ln3. Hence Remark 4 with such an exponent necessarily has gamma<1/72, eventual finite gap <1/1152 and asymptotic gap <1/576. Our 1/576 large-period coefficient exceeds the guarantee of that optimized parameter family at the inherited exponent, not just its conservative displayed choice. This does not rule out a smaller valid B, stronger estimates in their method, or a different stronger result. Worldwide priority remains unestablished. No new optimization of our frozen coefficient was attempted.

Sources: [Weaver 113/v1](https://rstation.ai/problems/collatz/papers/113/v1), [Simons–de Weger, 2005, DOI 10.4064/aa117-1-3](https://doi.org/10.4064/aa117-1-3), [Polson–Sokolov M3/R10](https://vsokolov.org/books/collatz/results.html), [Halbeisen–Hungerbühler 1997](https://doi.org/10.4064/aa-78-3-227-239). Source credit for prior canonical ceiling, defect encoding and counting is as in the earlier public proof. The general all-period corollary continues to cite [Bařina 2025](https://doi.org/10.1007/s11227-025-07337-0); we did not rerun that computation.

## 6. Exact reproducible supplementary checks

Python 3 standard library; no third-party code or data. These finite controls check interfaces, not hypothetical integer-cycle existence or the universal proof itself.

```python
from fractions import Fraction as F
from math import gcd, factorial
B=F(133,10); rho=F(1,71)
lower=rho*((B+1)*4+B*F(4,3)+2)+(B+1)*rho*(1-rho)
assert lower==F(96949,75615) and lower>F(9,8)
assert sum(F(9,8)**k/F(factorial(k)) for k in range(5))>3
assert 1/(3*F(2)**68+1)>F(1,2**70)
assert F(1,2**70)>F(1,2**(9+13*36))
assert F(133,10)*F(46057,100000)<F(56,9)
assert 36*F(3,10)>10
D0,B0=142848,1025
assert 3**12>2**19 and F(4,15)*37>9
assert 20*37*1025<2**36 and 129**80<2*128**80 and B0*138<D0
assert 1-(1+F(1025,1024))*F(1,144)>F(31,32)
assert F(1025,1024)*F(1,144)*F(32,31)==F(B0,D0)
assert F(31,32)*F(5,8)>F(1,2)
for j in range(37,52):
    ell=(46*j+4)//5
    k,t=divmod(B0*ell,D0)
    assert (ell+1)*129**ell*D0*512**(k+1)<2**(j-2)*128**ell*(512*D0-511*t)
pairs=states=recurrences=period_checks=nonprimitive=0
for r in range(1,81):
    for s in range(r+1,3*r+1):
        D=2**s-3**r
        if D<=0: continue
        b=[t*s//r for t in range(2*r+1)]
        C=lambda j:sum(3**(r-1-t)*2**(b[j+t]-b[j]) for t in range(r))
        c=[C(j) for j in range(r)]
        q=r//gcd(r,s)
        assert min(c)==c[0]
        for j in range(r):
            assert c[j]%2==1 and D%2==1
            assert 2**(b[j+1]-b[j])*c[(j+1)%r]==3*c[j]+D
            assert (c[j]==c[0])==(j%q==0)
            assert c[(j+q)%r]==c[j]
            states+=1;recurrences+=1;period_checks+=2
        if q<r:
            nonprimitive+=1
            assert c[q]==c[0]
        pairs+=1
assert (pairs,states,recurrences,period_checks,nonprimitive)==(4624,247630,247630,495260,1841)
large=0
for d in range(2,32):
    for n in range(d+1,2*d+1):
        A=F(n,d)
        for r in range(1,61):
            if A**r<2:continue
            for k in range(r+1):
                if 3*k*(A-1)>=1:continue
                h=r-k
                assert A**k<F(3,2)
                assert (A**h-1)/(4*(A**r-1))>F(1,12)
                large+=1
assert large==45067
print(pairs,states,recurrences,period_checks,nonprimitive,large)
```

The new comparator/large-defect/scalar checks were actually run locally; 4624 mechanical pairs (1841 nonprimitive), 247630 states and recurrences, 495260 period/minimum comparisons, 45067 relaxed large-defect controls. The 15 base comparisons were previously verified; the complete code is supplied for independent replay. These are supplementary local checks, not native falsIF.ai execution. The existing native plan is uncompiled and requires independent admission. No public catalogue submission, independent verification, or record-count increment asserted. The public note is author-side research, with full scope and prior-art limitations disclosed.
