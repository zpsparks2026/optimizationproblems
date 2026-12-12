from fractions import Fraction as F
from math import comb
import json
from pathlib import Path
J=json.loads(Path(__file__).with_name('coefficients.json').read_text())
P=[[F(1)],[F(0),F(1)]]
for k in range(1,12):
 a=[F(0)]*(k+2)
 for i,c in enumerate(P[k]): a[i+1]+=c*F(2*k+3,k+3)
 for i,c in enumerate(P[k-1]): a[i]-=c*F(k,k+3)
 P.append(a)
assert all(sum(a)==1 for a in P)
def bern(a,l,r):
 n=len(a)-1
 power=[sum(a[j]*comb(j,i)*l**(j-i)*(r-l)**i for j in range(i,n+1)) for i in range(n+1)]
 return [sum(power[i]*F(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
def split(b):
 L=[b[0]]; R=[b[-1]]
 while len(b)>1:
  b=[(x+y)/2 for x,y in zip(b,b[1:])]; L.append(b[0]); R.append(b[-1])
 return L,R[::-1]
def certify(b):
 stack=[(b,0)]; n=coeff=depth=0
 while stack:
  v,d=stack.pop()
  if min(v)>0:
   n+=1; coeff+=len(v); depth=max(depth,d); continue
  assert v[0]>0 and v[-1]>0 and d<24
  stack.extend((a,d+1) for a in split(v))
 return n,coeff,depth
th=[F(-4312,5000),F(-87,100),F(-99,100)]
cuts=sorted([F(-1),*th,F(1,2)])
leaves=coeffs=depth=0
for row in J['rows']:
 z=[F(x,J['den']) for x in row]; c0=z[0]; cs=z[1:-3]; w=z[-3:]
 assert min(cs+w)>=0
 a=[c0]+[F(0)]*12
 for k,c in [(2,F(1)),*zip(J['degrees'],cs)]:
  for i,v in enumerate(P[k]): a[i]-=c*v
 for l,r in zip(cuts,cuts[1:]):
  b=a.copy(); b[0]-=F(5,8)*sum(v for t,v in zip(th,w) if (l+r)/2<=t)
  n,m,d=certify(bern(b,l,r)); leaves+=n; coeffs+=m; depth=max(depth,d)
 for t in cuts:
  assert sum(c*t**i for i,c in enumerate(a))>F(5,8)*sum(v for u,v in zip(th,w) if t<=u)
print(len(J['rows']),leaves,coeffs,depth)
assert (len(J['rows']),leaves,coeffs,depth)==(36,592,7696,6)
z=[F(x,J['den']) for x in J['rows'][0]]; a=[z[0]]+[F(0)]*12
for k,c in [(2,F(1)),*zip(J['degrees'],z[1:-3])]:
 for i,v in enumerate(P[k]): a[i]-=c*v
z[-3]+=1
assert any(sum(c*t**i for i,c in enumerate(a))<F(5,8)*sum(v for u,v in zip(th,z[-3:]) if t<=u) for t in cuts)
print('negative control rejected')
