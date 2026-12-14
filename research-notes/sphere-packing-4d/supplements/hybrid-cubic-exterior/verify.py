from fractions import Fraction as F
from math import comb, prod
from itertools import combinations
import json
E=list(map(F,['0','1/5','2/5','3/5','4/5','23/25','26/25','27/25']))
z=[None,*map(F,['19/40','93/200','451/1000','87/200','211/500','407/1000','77/200'])]
L=F(278863530999534667,85899345920000000)
C=F('0.6278220686657682') # reported decimal, not an independently proved comparator
pi=F(314159265358979323846,10**20)
def atan(k,n): return sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
assert pi<16*atan(5,40)-4*atan(239,41)
p=pi*pi
assert 9*p/8>L
s=F(5,6); a=1-s*s
P=[1/(1+s)**4,2/(s*(1+s)**5),(6*s+1)/(2*s**3*(1+s)**6),(16*s*s+7*s+1)/(4*s**5*(1+s)**7)]
assert P==list(map(F,['1296/14641','93312/805255','30233088/221445125','9765287424/60897409375']))
# Taylor remainder has nonnegative sign: fourth derivative is strictly positive on [0,1), and continuity covers x=1.
floors=[]; eta=[None]; terms=0
for i,e in enumerate(E):
 T=(40+e)/25; ds=[T-F(2*j,j+1) for j in range(4)]; delta=ds[-1]; b=[delta/d for d in ds]; c=[b[0]]+[b[j]-b[j-1] for j in range(1,4)]
 assert all(x>0 for x in c) and sum(c)==1
 m=[]
 for n in range(4):
  total=F(0)
  for j in range(n+1):
   for k in range(n-j+1):
    for l in range(n-j-k+1):
     total+=comb(n,j)*comb(n-j,k)*comb(n-j-k,l)*c[0]**(n-j-k-l)*c[1]**j*c[2]**k*c[3]**l*F(6,(2*l+1)*(2*k+2*l+2)*(2*j+2*k+2*l+3)); terms+=1
  m.append(total)
 floor=delta**4/prod(ds)*sum(P[j]*sum(comb(j,k)*(-a)**(j-k)*m[k] for k in range(j+1)) for j in range(4)); floors.append(floor)
 if i:
  def B(h): return F(2*(h-1),h)+e/h**2+e**2*F(2*h-4,h)/(4*h*h*(2-e/2))
  b3,b4=B(3),B(4); assert b3<F(3,2) and b4<F(8,5)
  lo=(F(3,2)-b3)/(T-b3); hi=(b4-F(4,3))/(T-F(4,3))
  assert 0<lo<=hi<1 and min(lo*(1-lo),hi*(1-hi))>z[i]**2
  eta.append(z[i]/(F(3,2)+2*z[i]))
assert all(0<x<y for x,y in zip(floors,floors[1:]))
def layer(c):
 idx=(0,)+c
 return floors[0]+sum(eta[j]*(floors[j]-floors[i]) for i,j in zip(idx,idx[1:]))
def upper(q): return p/2*(1-q)/(9*p/8-L)
best=[]
for k in range(8):
 q,c=max((layer(c),c) for c in combinations(range(1,8),k)); best.append(dict(k=k,indices=c,q=q,upper=upper(q),competitive=upper(q)<C))
assert best[3]['indices']==(3,5,7) and all(not r['competitive'] for r in best[:3])
q=best[3]['q']; U=upper(q); ceiling=F(627821897032,10**12)
assert U<ceiling<C
print(json.dumps(dict(scope='conditional on crop and universal ridge share; no native or complete proof',a=a,P=P,terms=terms,subsets=128,selected_E=[E[j] for j in best[3]['indices']],selected_z=[z[j] for j in best[3]['indices']],q=q,upper=U,ceiling=ceiling,margin=C-ceiling,best=best),default=str,indent=2))
