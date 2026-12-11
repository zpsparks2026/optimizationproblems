from fractions import Fraction as F
from itertools import product, combinations
from functools import lru_cache
import json

def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))
def mv(A,x): return [dot(r,x) for r in A]
def qform(A,x,y=None): return dot(x,mv(A,x if y is None else y))
def inv(A):
    n=len(A); B=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        j=next(j for j in range(i,n) if B[j][i]); B[i],B[j]=B[j],B[i]
        s=B[i][i]; B[i]=[x/s for x in B[i]]
        for j in range(n):
            if j!=i:
                s=B[j][i]; B[j]=[x-s*y for x,y in zip(B[j],B[i])]
    return [r[n:] for r in B]
k=[71,806,2797,-4270,-830]
Q=[(F(10**6-i*i,10**6+i*i),F(2000*i,10**6+i*i)) for i in k]
G=[[F(985,1000)*dot(u,v)+F(15,1000)*(i==j) for j,v in enumerate(Q)] for i,u in enumerate(Q)]
A=inv(G); assert all(dot(G[i],[A[j][k] for j in range(5)])==int(i==k) for i in range(5) for k in range(5))
@lru_cache(None)
def subinv(I): return inv([[A[i][j] for j in I] for i in I])
AF=[[float(x) for x in row] for row in A]
patterns=list(product((-1,0,1),repeat=5))
active=[]
for st in patterns:
    I=tuple(i for i,s in enumerate(st) if s==0); J=tuple(i for i,s in enumerate(st) if s!=0)
    H=subinv(I); HF=[[float(x) for x in row] for row in H]
    active.append((st,I,J,H,HF))
a,b,d=F(113,1000),F(13,1000),F(3,1000); low=F(1,2)-b; high=F(1,2)
mins={}; survivors=[]
for t in patterns:
    if next((s for s in t if s),0)!=1:continue
    bounds=[(-a,a) if s==0 else (low,high) if s==1 else (-high,-low) for s in t]
    bf=[tuple(map(float,z)) for z in bounds]
    for st,I,J,H,HF in active:
        y=[0.]*5
        for j in J:y[j]=bf[j][st[j]==1]
        rhs=[-sum(AF[i][j]*y[j] for j in J) for i in I]
        for i,row in zip(I,HF):y[i]=sum(x*v for x,v in zip(row,rhs))
        if any(not lo-1e-8<=x<=hi+1e-8 for x,(lo,hi) in zip(y,bf)):continue
        grad=[sum(x*v for x,v in zip(row,y)) for row in AF]
        if any(st[i]*grad[i]>1e-8 for i in J):continue
        Y=[F(0)]*5
        for j in J:Y[j]=bounds[j][st[j]==1]
        rhs=[-sum(A[i][j]*Y[j] for j in J) for i in I]
        for i,row in zip(I,H):Y[i]=dot(row,rhs)
        grad=mv(A,Y)
        if not all(lo<=x<=hi for x,(lo,hi) in zip(Y,bounds)):continue
        if not all(grad[i]==0 for i in I) or not all(st[i]*grad[i]<=0 for i in J):continue
        m=qform(A,Y); mins[t]=m
        if m<=1: survivors.append(t)
        break
    else:raise AssertionError(('no exact KKT',t))
assert len(mins)==121 and len(survivors)==2
assert set(survivors)=={(0,1,1,0,-1),(1,0,-1,-1,0)}
minRejected=min(v for t,v in mins.items() if t not in survivors); assert minRejected>F(5,4)
r=F(15,1000); eps=F(1,10**7); normDelta=4*eps
eta=normDelta/(r*(r-normDelta)); eta3=2*eps/(r*(r-2*eps))
assert F(5,4)-F(15,4)*eta>1
assert d/((r-normDelta)*(F(1,4)-a*a))<1
E=2*sum(G[i][j]**4-G[i][j]**2/4 for i,j in combinations(range(5),2))-F(5,2)
assert 0<E and E+70*eps<F(13,200)
assert min(F(1,2)-G[i][j] for i,j in combinations(range(5),2))>eps
bounds=[]
for t in survivors:
    I=[i for i,s in enumerate(t) if s]; H=inv([[G[i][j] for j in I] for i in I]); V=[[F(t[i])*v for i,v in zip(I,vs)] for vs in product((low,high),repeat=3)]
    L=min(qform(H,v,w) for v,w in product(V,repeat=2)); D=max(qform(H,[x-y for x,y in zip(v,w)]) for v,w in product(V,repeat=2))
    assert L-F(3,4)*eta3>F(9,20)
    assert D+3*b*b*eta3<F(31,1000)
    bounds.append([list(t),str(L),str(D),float(L-F(3,4)*eta3),float(D+3*b*b*eta3)])
assert 1-F(31,1000)>F(7,5)*(1-F(9,20))
assert F(10,3)*10*d>F(13,200)
print(json.dumps({'exact_KKT_cases':len(mins),'survivors':survivors,'minimum_rejected':str(minRejected),'minimum_rejected_approx':float(minRejected),'epsilon':str(eps),'eta':str(eta),'eta3':str(eta3),'E':str(E),'bounds':bounds,'zero_bound':float(d/((r-normDelta)*(F(1,4)-a*a))),'tangent_neighborhood_bound':float(F(5,4)-F(15,4)*eta),'energy_neighborhood_bound':float(E+70*eps)},indent=2))
