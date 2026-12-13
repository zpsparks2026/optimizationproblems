"""Exact integer identity test; no production data or Grothendieck record."""
from itertools import product, combinations_with_replacement
from collections import Counter
from math import factorial, prod
from random import Random

def direct(A,C,lin,Q,j,d):
    s=0
    for beta in combinations_with_replacement(range(d+1),4):
        if sum(beta)!=d: continue
        t=sum(a[j]*prod(c[k] for k in beta) for a,c in zip(A,C))
        if j==0 and d>0 and beta==(0,0,0,d): t-=lin[d]*Q**4
        s+=(24//prod(factorial(k) for k in Counter(beta).values()))*t*t
    return s

def conv(a,b,d):
    return [sum(a[k]*b[n-k] for k in range(n+1)) for n in range(d+1)]

def pairs(A,C,lin,Q,j,d):
    s=0
    for i,k in product(range(len(A)),repeat=2):
        u=[C[i][t]*C[k][t] for t in range(d+1)]
        v=conv(u,u,d);v=conv(v,v,d)
        s+=A[i][j]*A[k][j]*v[d]
    if j==0 and d>0:
        t=sum(a[0]*c[0]**3*c[d] for a,c in zip(A,C))
        s+=4*(-2*t*lin[d]*Q**4+lin[d]**2*Q**8)
    return s

if __name__=='__main__':
    rng=Random(161); count=0; Q=16
    for _ in range(32):
        m=rng.randrange(1,6); n=rng.randrange(1,13)
        A=[[rng.randrange(-Q,Q+1) for _ in range(n+1)] for _ in range(m)]
        C=[[rng.randrange(-Q,Q+1) for _ in range(n+1)] for _ in range(m)]
        lin=[rng.randrange(-Q,Q+1) for _ in range(n+1)]
        for j in range(n+1):
            for d in range(n-j+1):
                if (j+d)%2:
                    assert direct(A,C,lin,Q,j,d)==pairs(A,C,lin,Q,j,d)
                    count+=1
    print(f'{count} exact signed-integer synthetic cell comparisons passed')
