from fractions import Fraction as F
from itertools import product,combinations
from math import sqrt,ceil,floor
import json

def dot(x,y):return sum((a*b for a,b in zip(x,y)),F(0))
def mv(A,x):return [dot(r,x) for r in A]
def form(A,x,y=None):return dot(x,mv(A,x if y is None else y))
def inv(A):
 n=len(A);B=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
 for i in range(n):
  j=next(j for j in range(i,n) if B[j][i]);B[i],B[j]=B[j],B[i];s=B[i][i];B[i]=[x/s for x in B[i]]
  for j in range(n):
   if j!=i:
    s=B[j][i];B[j]=[x-s*y for x,y in zip(B[j],B[i])]
 return [r[n:] for r in B]
k=[71,806,2797,-4270,-830];eps=F(1,10**8)
Q=[(F(10**6-i*i,10**6+i*i),F(2000*i,10**6+i*i)) for i in k]
assert all(dot(u,u)==1 for u in Q)
patterns=list(product((-1,0,1),repeat=5));classes=[t for t in patterns if next((s for s in t if s),0)==1]
g=lambda v:v*v*(F(1,4)-v*v)
S=[[sum(q[i]*q[j] for q in Q) for j in range(2)] for i in range(2)]
assert S[0][0]>F(21,10) and (S[0][0]-F(21,10))*(S[1][1]-F(21,10))>S[0][1]**2
for ridge,thresholds in [(7,[95,170,230,245,400,430,565,575,585,695]),(8,[75,175,190,195,365,400,580,585,715])]:
 r=F(ridge,1000);G=[[(1-r)*dot(u,v)+r*(i==j) for j,v in enumerate(Q)] for i,u in enumerate(Q)];A=inv(G)
 assert all(dot(G[i],[A[j][k] for j in range(5)])==int(i==k) for i in range(5) for k in range(5))
 assert min(F(1,2)-G[i][j] for i,j in combinations(range(5),2))>eps
 assert r+(1-r)*F(21,10)-4*eps>2
 eta=lambda n:n*eps/(r*(r-n*eps));AF=[[float(x) for x in row] for row in A];active=[]
 for st in patterns:
  I=[i for i,s in enumerate(st) if s==0];J=[i for i,s in enumerate(st) if s!=0];H=inv([[A[i][j] for j in I] for i in I]);HF=[[float(x) for x in row] for row in H];active.append((st,I,J,H,HF))
 E=2*sum(-g(G[i][j]) for i,j in combinations(range(5),2))-F(5,2);total=prev=F(0);rows=[];checks=vertices=0
 for n in thresholds:
  d=F(n,100000);a=F(ceil(sqrt((.25-sqrt(.0625-4*float(d)))/2)*10**6),10**6);l=F(floor(sqrt((.25+sqrt(.0625-4*float(d)))/2)*10**6),10**6);h=F(1,2)
  assert 0<a<l<h and g(a)>d and g(l)>d
  zero=0 if d<(r-4*eps)*(F(1,4)-a*a) else 6;assert d/(2*(F(1,4)-a*a))<F(1,50) and F(26,49)**2<F(3,10)
  cap=zero;survivors=[];rejected=[]
  for t in classes:
   bounds=[(-a,a) if s==0 else (l,h) if s==1 else (-h,-l) for s in t];bf=[tuple(map(float,b)) for b in bounds]
   for st,I,J,H,HF in active:
    y=[0.]*5
    for j in J:y[j]=bf[j][st[j]==1]
    rhs=[-sum(AF[i][j]*y[j] for j in J) for i in I]
    for i,row in zip(I,HF):y[i]=sum(x*v for x,v in zip(row,rhs))
    if any(not lo-1e-8<=x<=hi+1e-8 for x,(lo,hi) in zip(y,bf)):continue
    grad=[sum(x*v for x,v in zip(row,y)) for row in AF]
    if any(st[i]*grad[i]>1e-7 for i in J):continue
    Y=[F(0)]*5
    for j in J:Y[j]=bounds[j][st[j]==1]
    rhs=[-sum(A[i][j]*Y[j] for j in J) for i in I]
    for i,row in zip(I,H):Y[i]=dot(row,rhs)
    grad=mv(A,Y)
    if not all(lo<=x<=hi for x,(lo,hi) in zip(Y,bounds)):continue
    if not all(grad[i]==0 for i in I) or not all(st[i]*grad[i]<=0 for i in J):continue
    m=form(A,Y)-F(5,4)*eta(4);checks+=1;break
   else:raise AssertionError(('no exact KKT',t))
   if m>1:rejected.append(m);continue
   I=[i for i,s in enumerate(t) if s];assert len(I)==3;H=inv([[G[i][j] for j in I] for i in I]);V=[[F(t[i])*v for i,v in zip(I,vs)] for vs in product((l,h),repeat=3)]
   L=min(form(H,v,w) for v,w in product(V,repeat=2))-F(3,4)*eta(2)
   D=max(form(H,[x-y for x,y in zip(v,w)]) for v,w in product(V,repeat=2))+3*(h-l)**2*eta(2);vertices+=64
   assert 0<L<1 and D<1
   c=next(c for c,b in [(1,F(4)),(2,F(3)),(3,F(2)),(4,F(7,5)),(5,F(1))] if 1-D>b*(1-L));cap+=c;survivors.append([t,c])
  assert len(rejected)+len(survivors)==121
  total+=(d-prev)*(18-cap);prev=d;rows.append([n,str(a),str(l),cap,zero,survivors,float(min(rejected))]);print(ridge,n,cap,zero,survivors,flush=True)
 gap=F(10,3)*total-E-70*eps
 print(json.dumps({'ridge':ridge,'rows':rows,'checks':checks,'vertices':vertices,'integral':str(total),'gap':float(gap),'gapExact':str(gap)}),flush=True)
 assert gap>F(0)
