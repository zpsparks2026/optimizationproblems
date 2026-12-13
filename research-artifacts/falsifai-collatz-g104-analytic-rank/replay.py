import numpy as np
from pathlib import Path
from math import isqrt
K=24000
base=Path(__file__).parent
primes=[p for p in range(2,K+1) if all(p%d for d in range(2,isqrt(p)+1))]
for A,B in [(729,512),(1024,729)]:
    vals={};bad=[]
    for p in primes:
        if p==2: vals[p]=0;bad.append(p);continue
        a=A*A%p;b=B*B%p
        if not a or not b:vals[p]=1 if p%4==1 else -1;bad.append(p);continue
        if a==b:vals[p]=1;bad.append(p);continue
        x=np.arange(p,dtype=np.int64)
        roots=np.bincount(x*x%p,minlength=p)
        rhs=x*(x-a)*(x-b)%p
        # literal affine point count; add point at infinity
        vals[p]=p-int(roots[rhs].sum())
    aa=[1]*(K+1)
    for p in primes:
        last,cur,pe=1,vals[p],p
        while pe<=K:
            for n in range(pe,K+1,pe):
                if n//pe%p:aa[n]*=cur
            last,cur,pe=cur,vals[p]*cur-(0 if p in bad else p*last),pe*p
    ref=list(map(int,(base/f'a-{A}-{B}.txt').read_text().split()))
    assert aa[1:]==ref
    print(A,B,'prime counts',len(primes),'bad primes',bad,'all Fourier coefficients matched',K)
