"""Exact independent reference formulas; no source data bundled, no head proof."""
from math import isqrt
from fractions import Fraction
from itertools import product
import random

def ceilroot(n):
    r = isqrt(n)
    return r + (r*r < n)

def block_norms(row, B):
    return [ceilroot(sum(x*x for x in row[i:i+B])) for i in range(0,len(row),B)]

def ceildiv(x, q):
    assert x >= 0 and q > 0
    return (x+q-1)//q

def simple(a,b,c,d,Q,B,offdiag):
    def overlap(x,y):
        return ceildiv(sum(u*v for u,v in zip(block_norms(x,B),block_norms(y,B))),Q)
    aa,cc = overlap(a,b),overlap(c,d)
    c2=ceildiv(cc*cc,Q); c4=ceildiv(c2*c2,Q)
    return (1+offdiag)*ceildiv(aa*c4,Q)

def projected(a,b,c,d,Q,B,offdiag):
    def overlap(x,y):
        return [ceildiv(u*v,Q) for u,v in zip(block_norms(x,B),block_norms(y,B))]
    v,w=overlap(a,b),overlap(c,d); K=len(v)
    def square(x):
        return [ceildiv(sum(x[r]*x[t-r] for r in range(t+1)),Q) for t in range(K)]
    f=square(square(w))
    return (1+offdiag)*ceildiv(sum(v[r]*f[t] for r in range(K) for t in range(K-r)),Q)

def test():
    rng=random.Random(161); tested=0
    for n in range(1,7):
        for _ in range(80):
            Q=256; a,b,c,d=[[rng.randrange(-64,65) for _ in range(n+1)] for _ in range(4)]
            offdiag=bool(rng.randrange(2)); A=[abs(u*v) for u,v in zip(a,b)];C=[abs(u*v) for u,v in zip(c,d)]
            # Numerator before division by Q^10, exact total degree truncation.
            exact=(1+offdiag)*sum(A[j]*C[k]*C[l]*C[m]*C[p] for j,k,l,m,p in product(range(n+1),repeat=5) if j+k+l+m+p<=n)
            for B in (1,2,3,4):
                assert exact <= min(simple(a,b,c,d,Q,B,offdiag),projected(a,b,c,d,Q,B,offdiag))*Q**9
                tested+=1
    e=Fraction(1931,10**14);Q=2**62
    allowance=(Fraction(1,10**10)-e*(2+e))*Q
    assert allowance.numerator//allowance.denominator==283065287
    assert e*(2+e)+Fraction(283063826,Q)<Fraction(1,10**10)
    print(f'{tested} exact projected/full envelope tests; 2 exact scalar checks')

if __name__=='__main__': test()
