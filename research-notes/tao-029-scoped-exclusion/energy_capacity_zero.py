from fractions import Fraction as F
from itertools import product, combinations, permutations
from functools import lru_cache
import json

def dot(x,y):return sum((a*b for a,b in zip(x,y)),F(0))
def mv(A,x):return [dot(r,x) for r in A]
def qform(A,x,y=None):return dot(x,mv(A,x if y is None else y))
def inv(A):
 n=len(A); B=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
 for i in range(n):
  j=next(j for j in range(i,n) if B[j][i]); B[i],B[j]=B[j],B[i]; s=B[i][i]; B[i]=[x/s for x in B[i]]
  for j in range(n):
   if j!=i:
    s=B[j][i]; B[j]=[x-s*y for x,y in zip(B[j],B[i])]
 return [r[n:] for r in B]
k=[71,806,2797,-4270,-830];r=F(1,100);eps=F(1,10**7)
Q=[(F(10**6-i*i,10**6+i*i),F(2000*i,10**6+i*i)) for i in k]
assert all(dot(u,u)==1 for u in Q)
G=[[(1-r)*dot(u,v)+r*(i==j) for j,v in enumerate(Q)] for i,u in enumerate(Q)]
A=inv(G);assert all(dot(G[i],[A[j][k] for j in range(5)])==int(i==k) for i in range(5) for k in range(5))
eta=lambda n:n*eps/(r*(r-n*eps))
@lru_cache(None)
def subinv(I):return inv([[A[i][j] for j in I] for i in I])
AF=[[float(x) for x in row] for row in A]; patterns=list(product((-1,0,1),repeat=5));active=[]
for st in patterns:
 I=tuple(i for i,s in enumerate(st) if s==0);J=tuple(i for i,s in enumerate(st) if s!=0); H=subinv(I);HF=[[float(x) for x in row] for row in H];active.append((st,I,J,H,HF))
E=2*sum(G[i][j]**4-G[i][j]**2/4 for i,j in combinations(range(5),2))-F(5,2)
g=lambda v:v*v*(F(1,4)-v*v)
assert min(F(1,2)-G[i][j] for i,j in combinations(range(5),2))>eps
results=[];total=F(0);prev=F(0)
# exact spectral two-plane eigenvalue lower bound
S=[[sum(q[i]*q[j] for q in Q) for j in range(2)] for i in range(2)]
assert S[0][0]>F(21,10) and (S[0][0]-F(21,10))*(S[1][1]-F(21,10))>S[0][1]**2
assert r+(1-r)*F(21,10)-4*eps>2
# exact upper/lower endpoint selection via rational search, not float
for n,expected in [(1,3),(2,6),(3,13),(4,14),(5,14),(6,16)]:
 d=F(n,1000)
 a=next(F(i,10**6) for i in range(1,250000) if g(F(i,10**6))>d)
 low=next(F(i,10**6) for i in range(500000,250000,-1) if g(F(i,10**6))>d)
 high=F(1,2);assert g(a)>d and g(low)>d; zero=0 if d/((r-4*eps)*(F(1,4)-a*a))<1 else 6; assert d/(2*(F(1,4)-a*a))<F(1,50); assert F(26,49)**2<F(3,10)
 mins={};survivors=[]
 for t in patterns:
  if next((s for s in t if s),0)!=1:continue
  bounds=[(-a,a) if s==0 else (low,high) if s==1 else (-high,-low) for s in t];bf=[tuple(map(float,z)) for z in bounds]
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
   m=qform(A,Y);mins[t]=m
   if m-F(15,4)*eta(4)<=1:survivors.append(t)
   break
  else:raise AssertionError(('no exact KKT',t))
 assert len(mins)==121
 minimum=min(v for t,v in mins.items() if t not in survivors);assert minimum-F(15,4)*eta(4)>1
 capacity=zero;bounds=[]
 for t in survivors:
  I=[i for i,s in enumerate(t) if s];assert len(I)==3;H=inv([[G[i][j] for j in I] for i in I]);V=[[F(t[i])*v for i,v in zip(I,vs)] for vs in product((low,high),repeat=3)]
  L=min(qform(H,v,w) for v,w in product(V,repeat=2))-F(3,4)*eta(2)
  D=max(qform(H,[x-y for x,y in zip(v,w)]) for v,w in product(V,repeat=2))+3*(high-low)**2*eta(2)
  cap=3 if 1-D>2*(1-L) else 4 if 1-D>F(7,5)*(1-L) else 5; assert 1-D>1-L and 0<L<1 and D<1
  capacity+=cap;bounds.append([t,cap,str(L),str(D)])
 print(n,"cap",capacity,"zero",zero,"bounds",float(a),float(low),"minReject",float(minimum),flush=True); assert capacity==expected;assert F(10,3)*d*(18-capacity)<E-70*eps
 total+=(d-prev)*(18-capacity);prev=d
 results.append({'delta':str(d),'capacity':capacity,'KKT':len(mins),'min_rejected':str(minimum),'survivors':survivors,'bounds':bounds})
print("total",total,"gap",float(F(10,3)*total-E-70*eps));assert total==F(42,1000);assert F(10,3)*total-E-70*eps>F(4,1000)
# Exact lower bound L=tr(P(7G-G^2)) over all signed permutations.
M=[[7*G[i][j]-dot(G[i],[G[k][j] for k in range(5)]) for j in range(5)] for i in range(5)]
U=sum(dot(row,row) for row in G); diag=F(3,5)*sum(M[i][i] for i in range(5));lo5=F(2236067977499,10**12);hi5=F(2236067977500,10**12);assert lo5**2<5<hi5**2
Lmin=F(999)
for p in permutations(range(5)):
 for s in product((-1,1),repeat=5):
  a=diag;b=F(0)
  for i,j in combinations(range(5),2):
   c=F(1,5)*s[i]*s[j]*M[p[i]][p[j]];a+=c;b+=c*(-1 if j-i in (1,4) else 1)
  Lmin=min(Lmin,a+b*(lo5 if b>=0 else hi5))
b0=F(3,5)*(35-U-20*Lmin)-32*E;b1=F(57,5)*Lmin;bm=32*E
assert b1>0 and bm>0
print('Lmin',float(Lmin),'b0',float(b0),'gap upper',float(b0)-2*(float(b1*bm)**.5))
assert b0+3<0 or 4*b1*bm>(b0+3)**2
print(json.dumps({'results':results,'E':str(E),'integrated':str(total),'Lmin_lower':str(Lmin),'trace_gap_bound':'<-3 for all s>0 and all 3840 signed permutations','trace_squared_margin':str(4*b1*bm-(b0+3)**2)},indent=2))
