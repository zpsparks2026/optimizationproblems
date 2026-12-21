# An explicit finite-period bridge for the 95/96 mechanical minimum gap

Zach Sparks / falsIF.ai; GPT-6.2-assisted author-side mathematical derivation and exact local computation, 20 December 2026. Scoped conventional computer-assisted proof supplement under policy C; not an all-period record, independently verified theorem, native receipt or Governor release. Original code and text; no third-party data redistributed.

## 1. Statement

Let r be the least odd period of a nontrivial positive integer Syracuse cycle, s its total halving count, X its minimum, D=2^s-3^r, and C=sum_{t<r} 3^(r-1-t) 2^floor(ts/r), as in [the earlier canonical comparator proof](DEPENDENCY_AND_COMPARATOR_AUDIT.md). Then the proposed exact finite-range theorem is

**If 2^36 < r <= 2^8192, then 96 X D < 95 C.**

All s, including noncoprime clock pairs, are covered. No Chudnovsky irrationality-exponent theorem, Rhin logarithmic estimate, or Collatz convergence-floor premise is used in this finite range. This strengthens the coefficient at the earlier explicit lower period threshold, not just at j>=320, and replaces the exceptional-convergent restriction by a rigorously bounded finite interval. No extrapolation beyond 2^8192. A finite proof by continued-fraction interval enumeration does not meet M3's all-large-rungs without-computer-search requirement. The separate 575/576 large-period theorem remains unchanged.

## 2. Exact rational approximation certificate

Put theta=ln(3)/ln(2). We certify that for every integer r in the stated interval and every integer s with s/r>theta,

    s/r-theta > r^(-5/2).

If this fails, its reduced fraction p/q has error <=r^(-5/2)<1/(2r^2)<=1/(2q^2). Legendre's classical criterion therefore makes p/q an upper continued-fraction convergent of theta. Compute a rigorous rational enclosure l3/u2 < theta < u3/l2, where l2,u2 and l3,u3 are scaled integer bounds for ln(2), ln(3). With B=2^(2*8192+256), for ln((q+1)/(q-1))=2 atanh(1/q) (q=3 or 2), add the floors of 2B/((2n+1)q^(2n+1)) until the first denominator exceeds 4B. Every floor loses less than 1, and the omitted scaled tail is bounded by the first omitted term times 1/(1-q^-2), strictly less than 1. If N terms were included, the upper bound is lower+N+1. Euclidean reciprocal steps on both interval endpoints have the same floor until a convergent denominator first exceeds 2^8192; the determinant recurrence and positive remainders are checked. This is a complete prefix, not sampled fractions. Denominators strictly increase after the initial duplicated 1, so no convergent in range is omitted. Odd-indexed convergents are above theta (index zero is floor(theta)).

Write d=p*l2-q*u3. For all upper convergents with q<=2^36, the certificate checks d>0 and d*2^90>q*l2, hence p/q-theta>2^-90>r^-5/2. For q>2^36 it checks d>0 and d^2*q^3>l2^2, hence p/q-theta>q^-5/2>=r^-5/2. This contradicts the assumed failure. No assumptions about gcd(s,r) are made. Irrationality of theta follows from unique prime factorization.

Independent enclosure: theta=1+ln(3/2)/ln(2), with atanh arguments 1/5 and 1/3, a different scale B and different rounding/tail scheme. Both computations give exactly the same complete sequence of 4748 partial quotients (including the first out-of-range denominator), 2373 upper convergents in range, 11 of these with q<=2^36. Last in-range denominator bit length 8191; next 8201. SHA256 of comma-terminated decimal partial quotients: 9182dbc7575ce81c21766da16dee19ede2c1ee936658f79493ef5948a3f1dfeb. This is a reproducibility checksum, not a proof in place of the interval checks.

## 3. Transfer through the inherited integer-specific weighted count

Use the exact canonical rotation and deficit notation from [DEPENDENCY_AND_COMPARATOR_AUDIT.md](DEPENDENCY_AND_COMPARATOR_AUDIT.md), with the canonical height method credited to [Weaver 113/v1, November 6, 2026](https://rstation.ai/problems/collatz/papers/113/v1). Let A=2^(s/r)/3>1 and H=2/[3(A-1)]. All clean states are strictly below H. Since ln2>2/3 and exp(y)>1+y for y>0, the certificate gives H<r^(5/2). For A^r>=2, the inherited large-defect proof gives loss>1/12, more than 1/96. Otherwise set j=ceil(log2 r)>=37 and ell=ceil(8j/5). Because 3^12>2^19,

    3^ell > 2^(38j/15) > 2^(5j/2) >= r^(5/2) > H.

Here ell<r and 33*ell<r: base 33*60<2^36; ell increases by at most 2 per increment of j, hence grows more slowly than the doubled lower bound 2^(j-1). Bernoulli gives A-1<1/r, so A^ell<33/32. The normalized geometric mass S=sum_{t<r}A^(t-r+1)>5r/8 as in the earlier proof.

For completeness the window transfer is exactly the one in [CONDITIONAL_HEIGHT_GAP.md](CONDITIONAL_HEIGHT_GAP.md), with this shorter ell. Suppose the dirty weight fraction alpha<=1/24. Retain cyclic windows of ell odd departures with clean endpoints. Their terminal weight N>(703/768)S>r/2>2^(j-2). The weighted count Q of dirty interior indices satisfies Q/N<(33/703)ell<ell/21, accounting for the seam by w_t<=A^i w_(t-i mod r). A valuation word fixes its integer terminal modulo 3^ell, so the height bound and distinct least-cycle states imply injectivity for the retained windows. There are at most ell+1 mechanical phases and at most binom(ell,q)4^q deficit paths of q dirty interiors (the positive-run nonnegative increment encoding in the earlier proof). Hence for z=1/64 the weighted enumerator U<= (ell+1)(17/16)^ell. With k=ceil(ell/21), the discrete supporting line z^q>=z^k[1+(1-z)(k-q)] gives U>=Nz^k. The needed contradiction is

    (ell+1)*17^ell*64^k < 2^(j-2)*16^ell.

The 105 integer base cases j=37,...,141 all pass. In a step j->j+105, ell increases by 168, k by 8. The ratio of the left side after dividing by 16^ell is <4*2^15*64^8=2^65, using ell>=60 and 17^168<2^15*16^168; the right side grows by 2^105. Induct on the 105 residue classes. This scalar induction is universal; only the height input is finite-range. The contradiction implies alpha>1/24. Each dirty numerator term loses strictly more than one quarter of its geometric weight, so the relative numerator loss is >alpha/4>1/96. Since X is no larger than the canonical root, the stated inequality follows. The method is integer-specific; the rational mechanical cycle need not satisfy the terminal-residue injection.

## 4. Reproduction (Python 3 standard library only)

Both variants below use the integer arithmetic actually exercised locally, with different logarithm identities and directed rounding; neither is native falsIF.ai execution or independent human verification. The exact partial-quotient digest, coverage endpoints and scalar induction checks are reproduced. A finite approximation certificate is a proof of the specified interval, not evidence that the inequality on approximants holds indefinitely.

```python
from hashlib import sha256
M=8192
EXPECTED='9182dbc7575ce81c21766da16dee19ede2c1ee936658f79493ef5948a3f1dfeb'

def enclosure(q,B,alternate):
    n=0; p=q; lo=hi=0
    while (p<=8*B if alternate else (2*n+1)*p<=4*B):
        a,b=divmod(2*B,p*(2*n+1))
        lo+=a; hi+=a+(b!=0)
        n+=1; p*=q*q
    return lo,(hi+1 if alternate else lo+n+1),n

def run(alternate):
    B=1<<(2*M+(320 if alternate else 256))
    l2,u2,n2=enclosure(3,B,alternate)
    lx,ux,nx=enclosure(5 if alternate else 2,B,alternate)
    if alternate:
        Lnum,Lden=u2+lx,u2
        Unum,Uden=l2+ux,l2
    else:
        Lnum,Lden=lx,u2
        Unum,Uden=ux,l2
    assert Lnum*Uden<Unum*Lden
    p0,p1,q0,q1=0,1,1,0
    terms=upper=small=0; h=sha256()
    while True:
        a,lr=divmod(Lnum,Lden)
        b,ur=divmod(Unum,Uden)
        assert a==b and lr>0 and ur>0
        p,q=a*p1+p0,a*q1+q0
        assert abs(p*q1-p1*q)==1
        h.update(str(a).encode()+b',')
        i=terms; terms+=1
        if q>2**M:
            assert q1<=2**M
            break
        if i%2:
            d=p*l2-q*(l2+ux if alternate else ux)
            assert d>0
            if q<=2**36:
                assert d*2**90>q*l2
                small+=1
            else:
                assert d*d*q**3>l2*l2
            upper+=1
        p0,p1,q0,q1=p1,p,q1,q
        Lnum,Lden,Unum,Uden=Uden,ur,Lden,lr
    assert (terms,upper,small,q.bit_length(),q1.bit_length())==(4748,2373,11,8201,8191)
    assert h.hexdigest()==EXPECTED
    assert (n2,nx)==((5270,3598) if alternate else (5246,8314))
    print(terms,upper,small,q.bit_length(),q1.bit_length(),n2,nx,h.hexdigest())

run(False)
run(True)
for j in range(37,142):
    e=(8*j+4)//5; k=(e+20)//21
    assert (e+1)*17**e*64**k<2**(j-2)*16**e
assert 17**168<2**15*16**168
assert 33*60<2**36 and 3**12>2**19
assert 60+169<4*(60+1)
print('105 exact bases and step bounds passed')
```

## 5. Comparison and outstanding obligations

[Polson–Sokolov M3/R10](https://vsokolov.org/books/collatz/results.html) remains listed as open on December 20. [Weaver's November 6 theorem](https://rstation.ai/problems/collatz/papers/113/v1) supplies the prior qualitative mechanical gap; earlier notes compare its displayed and optimized constants under common exponents, but its eventual scope is not the finite band proved here. [Chudnovsky October 20 preprint](https://arxiv.org/abs/2610.28079) reports a stronger eventual irrationality bound with unspecified threshold; no reliance on it here. No global record claim, finite-cycle exclusion, or divergence result. Remaining unbounded exceptional convergents with r>2^8192 still require an independently qualified effective or eventual separation argument. Native full-theorem admission and external review remain open; no new receipt, no independent human confirmation. No catalogue entry or submission: the scoped finite band does not solve M3/R10, and the current Tao catalogue has no Collatz entry. Do not count this as an NSF record. The prior explicit 575/576 theorem and conditional 95/96 asymptotic theorem retain their own scopes.
