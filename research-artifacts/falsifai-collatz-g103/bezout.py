#!/usr/bin/env python3
"""Generate an explicit integer polynomial certificate by fraction-free elimination."""
from fractions import Fraction
from math import gcd, lcm
import json
from pathlib import Path
H=json.loads((Path(__file__).parent/'audit.json').read_text())['H_coefficients']

def dilate(a,d):
    r=[0]*(d*(len(a)-1)+1)
    for i,c in enumerate(a):r[i*d]=c
    return r

def mul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):out[i+j]+=c*d
    return out

def bezout(a,b):
    n,m=len(a)-1,len(b)-1; N=n+m
    # Columns are shifted copies of a and b; RHS is constant polynomial 1.
    rows=[[0]*(N+1) for _ in range(N)]
    for j in range(m):
        for i,c in enumerate(a):rows[i+j][j]=c
    for j in range(n):
        for i,c in enumerate(b):rows[i+j][m+j]=c
    rows[0][-1]=1
    old=1; divisions=0
    for k in range(N-1):
        if not rows[k][k]:
            j=next(j for j in range(k+1,N) if rows[j][k]);rows[k],rows[j]=rows[j],rows[k]
        pivot=rows[k][k]
        for i in range(k+1,N):
            r=rows[i];v=r[k]
            for j in range(k+1,N+1):
                r[j],rem=divmod(pivot*r[j]-v*rows[k][j],old)
                assert rem==0;divisions+=1
            r[k]=0
        old=pivot
    sol=[Fraction(0)]*N
    for i in range(N-1,-1,-1):
        sol[i]=(Fraction(rows[i][-1])-sum(rows[i][j]*sol[j] for j in range(i+1,N)))/rows[i][i]
    D=lcm(*(z.denominator for z in sol));out=[int(z*D) for z in sol]
    A,B=out[:m],out[m:]
    z1=mul(A,a);z2=mul(B,b)
    assert [u+v for u,v in zip(z1,z2)]==[D]+[0]*(N-1)
    return {'constant':str(D),'A':list(map(str,A)),'B':list(map(str,B)),'exact_elimination_divisions':divisions}

c2=bezout(H,dilate(H,2));c3=bezout(H,dilate(H,3))
D=gcd(int(c2['constant']),int(c3['constant']));g=D;exps=[]
for p in [2,3,89]:
    e=0
    while g%p==0:g//=p;e+=1
    exps.append(e)
assert g==1
print(json.dumps({'pair_2':c2,'pair_3':c3,'gcd_exponents':dict(zip(['2','3','89'],exps))},indent=2))
