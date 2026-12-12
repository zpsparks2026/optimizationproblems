#!/usr/bin/env python3
"""Exact density-restricted macro cycle certificate, using pinned verify.py.
First run the predecessor verifier from public commit 23e6ca751abf365bea987227d60d957d74a832a5.
Then PYTHONPATH=../two-score-lu-transfer python3 verify_density.py.
No third-party dependencies; use assertions, not python -O.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json
import verify as v
Q=10**40;f=v.f;V=[-2,0,-1,2,4,3,2,1,-1,1,3,2,1,0,-2,-3,-4,-6]
BASE=((16,2),(31,5));P0=(16,3);P1=(8,2);m=32;k=31;D=m*(36*v.n-14)-14
TARGET='2.22967331'
assert max(sum(v.U[h] for h in t) for t in v.C[1])<4*(v.n-2)
assert max(sum(V[h] for h in t) for t in v.C[2])<0
assert D==36402 and len({BASE[0],BASE[1],P0})==3 and len({BASE[0],BASE[1],P1})==3

def macro(X,Y,upper,extra=()):
    rnd=(lambda n,d:(n+d-1)//d) if upper else (lambda n,d:n//d)
    A=X/f**7;B=(64+Y)/f**7;Wcache={};M=[[0,0],[0,0]]
    def w(r,omit):
        key=(r,omit)
        if key not in Wcache:
            a=sum(v.b(r,b) for b in (2,3,5,6,7) if b not in omit)
            z=A**a*B**(5-len(omit)-a)*F(2-v.b(r,4))/f
            Wcache[key]=rnd(z.numerator*Q,z.denominator)
        return Wcache[key]
    for i,j in product((0,1),repeat=2):
        req=defaultdict(list)
        for (p,b),c in zip(BASE,(i,1-j)):req[p].append((b,c))
        for p,b,c in extra:req[p].append((b,c))
        W=[{r:w(r,tuple(sorted(b for b,c in req[p]))) for r in v.R if all(v.b(r,b)==c for b,c in req[p])} for p in range(v.n)]
        T=[]
        for p in range(2,v.n):
            t=[defaultdict(int),defaultdict(int)]
            for r,z in W[p].items():t[v.dst(r)][v.src(r),v.G(r) if r in v.live else -1,v.J(r) if r in v.live else 0]+=z
            T.append(t)
        total=0
        for end in (0,1):
            dp={(end,0,0):Q}
            for t in reversed(T):
                nd=defaultdict(int)
                for (port,g,jj),z in dp.items():
                    for (s,a,b),w0 in t[port].items():nd[(s,-1,0) if g<0 or a<0 else (s,g+a,jj+b)]+=z*w0
                dp={s:rnd(z,Q) for s,z in nd.items()}
            for r,u in product(W[0],W[1]):
                if v.src(r)!=end or v.dst(r)!=v.src(u):continue
                h=v.H[v.ht(r),v.ht(u)] if r in v.live and u in v.live else None
                z=sum(z for (p,g,jj),z in dp.items() if p==v.dst(u) and (h is None or g<0 or g<=v.U[h] and jj<=V[h]))
                total+=W[0][r]*W[1][u]*z
        M[i][j]=rnd(total,Q*Q)
    return M

def tensor(A,B,C,upper):
    rnd=(lambda n,d:(n+d-1)//d) if upper else (lambda n,d:n//d)
    K=[[0,0],[0,0]];lo=m//3+1;hi=(2*m-1)//3
    for i,j in product((0,1),repeat=2):
        T=[B[i] if p==0 else C[j] if p==k else A for p in range(m)];tot=0
        for start in (0,1):
            dp={(start,0):1}
            for M in T:
                nd=defaultdict(int)
                for (p,c),z in dp.items():
                    for q in (0,1):
                        if c+p<=hi:nd[q,c+p]+=z*M[p][q]
                dp=nd
            tot+=sum(z for (p,c),z in dp.items() if p==start and lo<=c<=hi)
        K[i][j]=rnd(tot,Q**(m-1))
    return K

def sign(M,t):
    h=(F(t)/f)**D*Q;a,b=M[0];c,d=M[1]
    if h<a or h<d or (h-a)*(h-d)<b*c:return 1
    if h>a and h>d and (h-a)*(h-d)>b*c:return -1
    return 0

def main():
    seed,params,_=v.ROUNDS[-1];assert seed=='2.22965686415' and v.ROUNDS[-2][2]==seed
    tests,X,Y=v.pricecheck(seed,params);assert all(tests)
    out=[]
    for name,x,y,upper in [('main',X,Y,False),('tail1',X*v.tilt**(-718),Y*v.tilt**9,True),('tail2',X*v.tilt**6,Y*v.tilt**(-137),True)]:
        A=macro(x,y,upper);B=[macro(x,y,upper,((P0[0],P0[1],i),)) for i in (0,1)];C=[macro(x,y,upper,((P1[0],P1[1],1-j),)) for j in (0,1)]
        K=tensor(A,B,C,upper);out.append(dict(name=name,base=A,first=B,second=C,matrix=K,sign=sign(K,TARGET)))
        print(name,'sign',out[-1]['sign'],flush=True)
    assert [r['sign'] for r in out]==[1,-1,-1]
    assert min(x for row in out[0]['matrix'] for x in row)>0
    result=dict(claim='Lambda > '+TARGET,seed=seed,price_params=params,prices=tests,m=m,k=k,dimension=D,source_count=[m//3+1,(2*m-1)//3],base_ports=BASE,extra_ports=[P0,P1],rounding_scale=str(Q),matrices=out)
    json.dump(result,open('density_results.json','w'),indent=2)
    print('PASS',result['claim'],flush=True)
if __name__=='__main__':main()
