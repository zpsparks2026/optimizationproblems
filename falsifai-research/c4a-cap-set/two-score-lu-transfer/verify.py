"""Exact standalone verifier for the 32-step two-score cap-set construction.
Uses Lu arXiv:2611.30110v1, Theorem 1.1, Proposition 2.3, Proposition 5.2,
Table 2. No third-party dependencies; run Python 3 with assertions enabled.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json
R=[209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78]
b=lambda x,i:(x>>i)&1
src=lambda x:b(x,0)
dst=lambda x:1-b(x,1)
mark=lambda x:sum(b(x,i) for i in (2,3,5,6,7))
G=lambda x:2-src(x)-dst(x)
J=lambda x:{(0,0,0):-2,(0,0,1):0,(0,1,1):-1,(1,0,0):-1,(1,1,0):2,(1,1,1):0}[src(x),dst(x),b(x,4)]
witness=lambda x,y,z:((x&y)|(x&z)|(y&z))&~(x&y&z)
T={1:[],2:[]};edges=[]
for t in product(R,repeat=3):
 w=witness(*t);assert len(set(t))==1 or w
 if w&252:continue
 u=tuple(map(src,t));v=tuple(map(dst,t));edges.append((u,v,len(set(t))==1))
 if sum(u) in T and sum(v)==sum(u):T[sum(u)].append(t)
verts=list(product((0,1),repeat=3));reach={(u,u) for u in verts}|{(u,v) for u,v,_ in edges}
for k in verts:
 for i in verts:
  for j in verts:
   if (i,k) in reach and (k,j) in reach:reach.add((i,j))
for u,v,diag in edges:
 if (v,u) in reach:
  assert sum(u)==sum(v) or (sum(u) in (0,3) and sum(v) in (0,3))
  if sum(u) in (0,3):assert diag
live={x for ts in T.values() for t in ts for x in t};assert set(R)-live=={236}
ht=lambda x:(src(x),dst(x),mark(x),1-b(x,4))
heads=sorted({(ht(x),ht(y)) for x,y in product(live,repeat=2) if dst(x)==src(y)});H={h:i for i,h in enumerate(heads)}
C={k:{tuple(sorted(H[ht(x),ht(y)] for x,y in zip(t,u))) for t in ts for u in ts if all(dst(x)==src(y) for x,y in zip(t,u))} for k,ts in T.items()}
U=[38,38,39,38,38,39,40,41,41,39,39,40,41,42,42,41,42,42]
V=[-2,0,-1,2,4,3,4,3,1,-1,1,0,1,0,-2,-3,-4,-6]
n=32;te=16;D=36*n-8
assert len(H)==18 and [len(T[k]) for k in (1,2)]==[135,180]
assert all(sum(map(G,t))==4 for t in T[1]);assert all(sum(map(J,t))>=0 for t in T[2])
assert max(sum(U[h] for h in t) for t in C[1])<4*(n-2);assert max(sum(V[h] for h in t) for t in C[2])<0
controls=0
for c0,W,bound in [(C[1],U,4*(n-2)),(C[2],V,0)]:
 for h in range(len(H)):
  w=W[:];w[h]+=1000;assert any(sum(w[i] for i in t)>=bound for t in c0 if h in t);controls+=1
f=F('2.2292');Q=10**30;tilt=F('1.000001')
def evaluate(X,Y,upper):
 A=X/f**7;B=(64+Y)/f**7
 def weight(r,emb=False,first=False):
  z=A**(mark(r)-(b(r,5) if emb else 0))*B**(5-mark(r)-(1-b(r,5) if emb else 0))
  if not first:z*=F(2-b(r,4))/f
  return (z.numerator*Q+(z.denominator-1 if upper else 0))//z.denominator
 ordinary={r:weight(r) for r in R};embedded={r:weight(r,True) for r in R};first={r:weight(r,first=True) for r in R}
 M=[[0,0],[0,0]];peak=0
 for c in (0,1):
  trans=[]
  for emb in (False,True):
   rows=[defaultdict(int),defaultdict(int)]
   for r in R:
    if emb and b(r,5)!=c:continue
    rows[src(r)][(dst(r),G(r) if r in live else -1,J(r) if r in live else 0)]+=(embedded if emb else ordinary)[r]
   trans.append(rows)
  for start in (0,1):
   dp={(start,0,0):1}
   for pos in range(2,n):
    nd=defaultdict(int);tr=trans[pos==te]
    for (port,g,j),z in dp.items():
     for (end,e,h),w in tr[port].items():
      key=(end,-1,0) if g==-1 or e==-1 else (end,g+e,j+h)
      nd[key]+=z*w
    dp=nd;peak=max(peak,len(dp))
   for r,u in product(R,repeat=2):
    if dst(r)!=src(u) or dst(u)!=start:continue
    h=H[ht(r),ht(u)] if r in live and u in live else None
    z=sum(z for (port,g,j),z in dp.items() if port==src(r) and (h is None or g==-1 or g<=U[h] and j<=V[h]))
    M[1-b(r,4)][c]+=first[r]*ordinary[u]*z
 return M,peak

def cmp(M,target):
 h=(F(target)/f)**D*Q**n;a,b,c,d=[x for row in M for x in row]
 if h<a or h<d or (h-a)*(h-d)<b*c:return 1
 if h>a and h>d and (h-a)*(h-d)>b*c:return -1
 return 0
ETA=F(313436531305,10**12)
B={144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS=[
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.22965622618'),
 ('2.22965622618',('1.00393373673299640247','1.0015387932248940617','1.00697552066970892358','1.00541288380530870447'),'2.22965686325'),
 ('2.22965686325',('1.00393373787582345486','1.001538793670648527','1.00697552407431530916','1.00541288538029234997'),'2.22965686415'),
 ('2.22965686415',('1.00393373787743794651','1.00153879367127825209','1.00697552407912505593','1.00541288538251735676'),'2.22965686416'),
]
def pricecheck(seed,params):
 z=F(seed);s,v,p,q=map(F,params);beta=z/3
 assert 1<z<3 and min(s,v,p,q)>0
 def check(b,t,h):
  assert t>0 and h>0
  return h*(h-beta*ETA*t)<beta**2*ETA*F(B[b],10**12)
 D0=12+44*s;N=48+2*D0*v;x=(4+4*z)/N;y=F(1,16)
 U0=beta*ETA*(3*x+180*y);R0=F(B[183],10**12)/(ETA*(3*x+180*y))
 tests=[check(252,F(251,22),s**251),check(641,640/D0,v**640),check(144,137*x+6*y,p**137*q**6),check(182,3*R0+178*y,p**9*q**718/U0**3)]
 return tests,N*p,128*q

def main():
 global controls
 assert F(ROUNDS[0][0])<F('2.229206468135675727981404')
 assert all(ROUNDS[i][2]==ROUNDS[i+1][0] for i in range(len(ROUNDS)-1))
 out=[]
 for z,params,target in ROUNDS:
  assert F(target)>F(z);tests,X,Y=pricecheck(z,params);assert all(tests)
  for i in range(4):
   mutated=list(map(F,params));mutated[i]*=F(1001,1000)
   assert not all(pricecheck(z,mutated)[0]);controls+=1
  M,peak=evaluate(X,Y,False);assert all(x>0 for row in M for x in row);assert cmp(M,target)==1
  # An overstated target is rejected by the lower certificate; not an upper bound on the true radius.
  assert cmp(M,'2.22967576593')==-1;controls+=1
  T1,p1=evaluate(X*tilt**(-718),Y*tilt**9,True)
  T2,p2=evaluate(X*tilt**6,Y*tilt**(-137),True)
  assert cmp(T1,target)==-1 and cmp(T2,target)==-1
  out.append({'seed':z,'params':params,'target':target,'prices':tests,'X':str(X),'Y':str(Y),'main_lower':[[str(x) for x in row] for row in M],'tails_upper':[[[str(x) for x in row] for row in T0] for T0 in (T1,T2)],'peak':max(peak,p1,p2)})
  print('PASS',z,'->',target,'4 price tests, 3 spectral tests, 5 negative controls',flush=True)
 result={'claim':'Lambda > '+ROUNDS[-1][2],'source':'Lu arXiv:2611.30110v1 Theorem 1.1, Proposition 2.3, Proposition 5.2, Table 2','rounds':out,'price_tests':16,'spectral_tests':12,'negative_controls':controls,'scale':str(Q),'walk_length':n,'dimension_per_layer':D,'head_constraints':[len(C[1]),len(C[2])],'max_cut_sums':[max(sum(U[h] for h in t) for t in C[1]),max(sum(V[h] for h in t) for t in C[2])]}
 with open('results.json','w') as file:json.dump(result,file,indent=2)
 print('PASS',result['claim'],'; total negative controls',controls)
if __name__=='__main__':main()
