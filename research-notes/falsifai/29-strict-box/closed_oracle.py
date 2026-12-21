"""Exact rational four-point Gram box feasibility (integer-scaled endpoints).
Independent authored implementation. No floating point in feasibility predicates.
"""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache

def sgn(x): return (x>0)-(x<0)
def sign1(p,q,r):
    a,b=sgn(p),sgn(q) if r else 0
    if not a:return b
    if not b or a==b:return a
    return a*sgn(p*p-q*q*r)
def sign2(p,s,r,t,u):
    a=sign1(p,s,r);b=sgn(t) if u else 0
    if not a:return b
    if not b or a==b:return a
    return a*sign1(p*p+s*s*r-t*t*u,2*p*s,r)
def cmp(a,b):return sign2(a[0]-b[0],a[1],a[2],-b[1],b[2])
@lru_cache(maxsize=65536)
def path(I,J,D):
    l,u=I;v,w=J
    assert -D<=l<=u<=D and -D<=v<=w<=D
    def ep(a,b,s):return (a*b,s,(D*D-a*a)*(D*D-b*b))
    hi=(D*D,0,0) if max(l,v)<=min(u,w) else ep(u,v,1) if u<v else ep(l,w,1)
    lo=(-D*D,0,0) if l+v<=0<=u+w else ep(l,v,-1) if l+v>0 else ep(u,w,-1)
    return lo,hi
EDGES=tuple(combinations(range(4),2))
CYCLES=((0,1,2,3),(0,2,1,3),(0,3,1,2))
def cycle_test(box,D):
    def edge(i,j):return box[tuple(sorted((i,j)))]
    for a,c,b,d in CYCLES:
        lo,hi=path(edge(a,b),edge(b,c),D)
        lo2,hi2=path(edge(a,d),edge(d,c),D)
        if cmp(lo,hi2)>0 or cmp(lo2,hi)>0:return False
    return True

def solve(A,b):
    A=[list(map(F,r))+[F(t)] for r,t in zip(A,b)];n=len(A)
    for j in range(n):
        k=next((i for i in range(j,n) if A[i][j]),None)
        if k is None:return None
        A[j],A[k]=A[k],A[j];p=A[j][j];A[j]=[x/p for x in A[j]]
        for i in range(n):
            if i!=j and A[i][j]:
                q=A[i][j];A[i]=[x-q*y for x,y in zip(A[i],A[j])]
    return [r[-1] for r in A]

def rank_one_test(box,D):
    for s in ((1,)+t for t in product((1,-1),repeat=3)):
        M=[[D]*4 for _ in range(4)]
        for i,j in EDGES:
            l,u=box[i,j];M[i][j]=M[j][i]=u if s[i]==s[j] else -l
        for k in range(2,5): # singleton stationary value D>0
            for ix in combinations(range(4),k):
                A=[[M[i][j] for j in ix]+[-1] for i in ix]+[[1]*k+[0]]
                x=solve(A,[0]*k+[1])
                if x is not None and x[-1]<0 and all(v>=0 for v in x[:-1]):return False
    return True

def feasible(box,D):
    assert D>0 and set(box)==set(EDGES)
    assert all(-D<=l<=u<=D for l,u in box.values())
    return cycle_test(box,D) and rank_one_test(box,D)
