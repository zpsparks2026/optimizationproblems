from fractions import Fraction as F
from itertools import product,combinations
from math import sqrt,ceil,floor
import json,sys
import numpy as np
from scipy.optimize import minimize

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
Q=[(F(10**6-i*i,10**6+i*i),F(2000*i,10**6+i*i)) for i in k];B=[[dot(u,v) for v in Q] for u in Q]
assert all(dot(u,u)==1 for u in Q)
patterns=list(product((-1,0,1),repeat=5));classes=[t for t in patterns if next((s for s in t if s),0)==1]
g=lambda v:v*v*(F(1,4)-v*v)
S=[[sum(q[i]*q[j] for q in Q) for j in range(2)] for i in range(2)]
assert S[0][0]>F(21,10) and (S[0][0]-F(21,10))*(S[1][1]-F(21,10))>S[0][1]**2
h=F(1,2)
def box(lo,hi,thresholds,verbose=False):
 # exact Loewner enclosures for all r in [lo,hi] and entry perturbations, unit diagonal.
 def M(I,upper):
  m=len(I);delta=(m-1)*eps
  return [[(1-(lo if upper else hi))*B[i][j]+((hi+delta if upper else lo-delta) if i==j else 0) for j in I] for i in I]
 assert 0<=lo<hi<1 and lo+(1-hi)*F(21,10)-4*eps>2
 A=inv(M(list(range(5)),True));AF=[[float(x) for x in row] for row in A];active=[]
 for st in patterns:
  I=[i for i,s in enumerate(st) if s==0];J=[i for i,s in enumerate(st) if s!=0];H=inv([[A[i][j] for j in I] for i in I]);HF=[[float(x) for x in row] for row in H];active.append((st,I,J,H,HF))
 E=-F(5,2)
 for i,j in combinations(range(5),2):
  u,v=sorted(((1-lo)*B[i][j],(1-hi)*B[i][j]));u-=eps;v+=eps;assert v<h
  E+=2*max([-g(u),-g(v)]+([F(0)] if u<=0<=v else []))
 total=prev=F(0);rows=[];checks=vertices=0
 for n in thresholds:
  d=F(n,100000);a=F(ceil(sqrt((.25-sqrt(.0625-4*float(d)))/2)*10**6),10**6);l=F(floor(sqrt((.25+sqrt(.0625-4*float(d)))/2)*10**6),10**6)
  assert 0<a<l<h and g(a)>d and g(l)>d
  delta=d/(l*l*(h+l));assert 0<delta<h-l
  zero=0 if d<(lo-4*eps)*(F(1,4)-a*a) else 6;assert d/(2*(F(1,4)-a*a))<F(1,50) and F(26,49)**2<F(3,10)
  cap=zero;survivors=[];rejected=[];tangents=[]
  for t in classes:
   bounds=[(-a,a) if s==0 else (l,h) if s==1 else (-h,-l) for s in t];bf=[tuple(map(float,b)) for b in bounds]
   for st,I,J,H,HF in active:
    y=[0.]*5
    for j in J:y[j]=bf[j][st[j]==1]
    rhs=[-sum(AF[i][j]*y[j] for j in J) for i in I]
    for i,row in zip(I,HF):y[i]=sum(x*v for x,v in zip(row,rhs))
    if any(not aa-1e-8<=x<=bb+1e-8 for x,(aa,bb) in zip(y,bf)):continue
    grad=[sum(x*v for x,v in zip(row,y)) for row in AF]
    if any(st[i]*grad[i]>1e-7 for i in J):continue
    Y=[F(0)]*5
    for j in J:Y[j]=bounds[j][st[j]==1]
    rhs=[-sum(A[i][j]*Y[j] for j in J) for i in I]
    for i,row in zip(I,H):Y[i]=dot(row,rhs)
    grad=mv(A,Y)
    if not all(aa<=x<=bb for x,(aa,bb) in zip(Y,bounds)):continue
    if not all(grad[i]==0 for i in I) or not all(st[i]*grad[i]<=0 for i in J):continue
    m=form(A,Y);checks+=1;break
   else:raise AssertionError(('no exact KKT',t))
   if m>1:rejected.append(m);continue
   I=[i for i,s in enumerate(t) if s];J=[i for i,s in enumerate(t) if not s]
   # Tangent over high simplex x low cube. Approximate optimizer proposes y only.
   ar=np.array(AF);sg=np.array(t,dtype=float);hvec=sg*.5
   y0=np.array([float(x) for x in Y]);z=minimize(lambda y:y@ar@y,y0,jac=lambda y:2*ar@y,bounds=bf,constraints=[{'type':'ineq','fun':lambda y:float(delta)-len(I)*.5+sg@y,'jac':lambda y:sg}],method='SLSQP',options={'ftol':1e-11,'maxiter':100}).x
   y=[F(round(float(x)*10**9),10**9) for x in z];grad=mv(A,y)
   high=sum(grad[i]*t[i]*h for i in I)-delta*max([F(0)]+[grad[i]*t[i] for i in I]);low=-a*sum(abs(grad[i]) for i in J)
   tangent=2*(high+low)-form(A,y)
   if tangent>1:
    vv=[]
    for ii in [-1]+I:
     for signs in product((-1,1),repeat=len(J)):
      w=[F(t[i])*h for i in range(5)]
      if ii>=0:w[ii]-=t[ii]*delta
      for j,sj in zip(J,signs):w[j]=sj*a
      vv.append(dot(grad,w))
    assert min(vv)==high+low
    rejected.append(tangent);tangents.append([t,[str(x) for x in y],str(tangent)]);continue
   if len(I)!=3:cap+=18;survivors.append([t,18]);continue
   assert lo>2*eps;U=inv(M(I,True));W=inv(M(I,False));v=[F(t[i])*h for i in I];V=[v]+[[x-(F(t[I[j]])*delta if i==j else 0) for i,x in enumerate(v)] for j in range(3)]
   L=min(form(U,v,w) for v,w in product(V,repeat=2))
   D=max(form(W,[x-y for x,y in zip(v,w)]) for v,w in product(V,repeat=2));vertices+=16
   c=next((c for c,b in [(1,F(4)),(2,F(3)),(3,F(2)),(4,F(7,5)),(5,F(1))] if 0<L<1 and 1-D>b*(1-L)),18)
   cap+=c;survivors.append([t,c])
  assert len(rejected)+len(survivors)==121
  cap=min(cap,18);total+=(d-prev)*(18-cap);prev=d;rows.append([n,str(a),str(l),str(delta),cap,zero,survivors,tangents]);
 # Monotone counts: earlier N(d) <= every later cap.
 total=prev=F(0)
 for j,row in enumerate(rows):
  d=F(row[0],100000);cap=min(x[4] for x in rows[j:]);total+=(d-prev)*(18-cap);prev=d
 gap=F(10,3)*total-E
 out={'lo':str(lo),'hi':str(hi),'rows':rows,'checks':checks,'vertices':vertices,'integral':str(total),'E_upper':str(E),'gap':float(gap),'gapExact':str(gap)}
 if verbose:print(json.dumps(out),flush=True)
 else:print(str(lo),str(hi),float(gap),[(x[0],x[4]) for x in rows],flush=True)
 return gap,out
if __name__=='__main__':
 thresholds=[85,100,110,120,150,200,250,300,350,400,450,500,550,600,650,700,750]
 edges=[0,20,30,40,50,55,60,70,80,90,100,110,120,130,140,150,160,180,200,220,240,260,280,300,320,340,360,380,400] # units 1/20000
 # only exact positive intervals count; no gaps allowed
 gaps=[];summary=[]
 for a,b in zip(edges,edges[1:]):
  gap,out=box(F(a,20000),F(b,20000),thresholds)
  assert gap>F(1,10000),(a,b,gap)
  gaps.append(gap)
  summary.append({'interval':[a,b],'KKT':out['checks'],'simplexVertexPairs':out['vertices'],'tangentCuts':sum(len(row[7]) for row in out['rows']),'caps':[row[4] for row in out['rows']],'energyLower':str(F(10,3)*F(out['integral'])),'energyUpper':out['E_upper'],'gap':str(gap)})
  if '--full' in sys.argv: print(json.dumps(out),flush=True)
 assert edges[0]==0 and edges[-1]==400 and all(a<b for a,b in zip(edges,edges[1:]))
 E=lambda r:2*sum(-g((1-r)*B[i][j]) for i,j in combinations(range(5),2))-F(5,2)
 tail=max(E(F(1,50)),E(F(1)))+70*eps
 assert tail < -F(1,200)
 # Exact negative control: high cube does not obey joint deficit simplex.
 d=F(3,1000);a=F(117,1000);l=F(487,1000)
 assert g(l)>d and 3*(h-l)>d/(l*l*(h+l))
 # D5 historical construction in unnormalised integer coordinates.
 roots=[]
 for i,j in combinations(range(5),2):
  for s,t in product((-1,1),repeat=2):roots.append(tuple(s if p==i else t if p==j else 0 for p in range(5)))
 assert len(set(roots))==40 and all(dot(x,x)==2 for x in roots) and all(dot(x,y)<=1 for x,y in combinations(roots,2))
 print(json.dumps({'status':'exact_pass','edge_units':20000,'edges':edges,'boxes':len(summary),'min_gap':str(min(gaps)),'min_gap_decimal':float(min(gaps)),'tail_upper':str(tail),'tail_upper_decimal':float(tail),'KKT':sum(x['KKT'] for x in summary),'simplexVertexPairs':sum(x['simplexVertexPairs'] for x in summary),'tangentCuts':sum(x['tangentCuts'] for x in summary),'D5Pairs':780,'summary':summary},separators=(',',':')),flush=True)
