"""Exact, standard-library-only checker. No optimizer/archive required."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from collections import defaultdict
import json
ROOT=Path(__file__).resolve().parent
DATA=json.loads((ROOT/'certificates.json').read_text()); D=DATA['denominator']; N=43
TH=tuple(map(F,DATA['thresholds'])); assert TH==(F(-539,625),F(-87,100),F(-99,100))
# Normalized S^4 Gegenbauer coefficients in the monomial basis.
def add(a,b):
 return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def scale(a,s):return [x*s for x in a]
P=[[F(1)],[F(0),F(1)]]
for k in range(1,20):P.append(scale(add(scale([0]+P[-1],2*k+3),scale(P[-2],-k)),F(1,k+3)))
assert P[2]==[F(-1,4),0,F(5,4)] and all(sum(x)==1 for x in P)
def bern(a,l,u):
 n=len(a)-1; z=[sum(a[k]*comb(k,j)*l**(k-j)*(u-l)**j for k in range(j,n+1)) for j in range(n+1)]
 return [sum(z[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def split(b):
 rows=[b]
 while len(rows[-1])>1: rows.append([(x+y)/2 for x,y in zip(rows[-1],rows[-1][1:])])
 return [r[0] for r in rows],[r[-1] for r in rows[::-1]]
def prove(b,depth=0):
 if min(b)>0:return (1,len(b),min(b))
 assert max(b)>0 and depth<30, ('unproved',depth,min(b),max(b))
 a,c=split(b); x=prove(a,depth+1); y=prove(c,depth+1)
 return (x[0]+y[0],x[1]+y[1],min(x[2],y[2]))
def certificate(c):
 w=list(map(lambda x:F(x,D),c['weights'])); a=[F(c['c0'],D)]; coeff={int(k):F(x,D) for k,x in c['ck'].items()}
 assert len(w)==3 and min(w)>=0 and 2 not in coeff and all(1<=k<=20 and x>=0 for k,x in coeff.items())
 a=add(a,scale(P[2],-1))
 for k,x in coeff.items():a=add(a,scale(P[k],-x))
 edges=[F(-1),*sorted(TH),F(1,2)]
 proof=[]
 for l,u in zip(edges,edges[1:]):
  # Include all bonuses active in the interior; thresholds covered by left interval.
  pen=sum(w[j] for j,t in enumerate(TH) if (l+u)/2<=t)
  b=bern(add(a,[-F(5,8)*pen]),l,u);proof.append(prove(b))
 U=F(4,5)*N*(1+sum(coeff.values()))+F(8,5)*comb(N,2)*F(c['c0'],D)
 return U,w,proof
C=[certificate(c) for c in DATA['cuts']]
# Independent direct endpoint corruption control; excessive K bonus invalid.
bad=dict(DATA['cuts'][0]);bad['weights']=[10*D,0,0]
try:certificate(bad)
except AssertionError:pass
else:raise AssertionError('corrupted bonus was accepted')
# Archived profile model: counts of paths P1,...,P5; B marked isolated edges.
# Convex hull within each (K,B) fiber matches prior archived convention.
def hull(points):
 p=sorted(set(points));out=[]
 for seq in [p,p[::-1]]:
  h=[]
  for q in seq:
   while len(h)>1 and (h[-1][0]-h[-2][0])*(q[1]-h[-2][1])-(h[-1][1]-h[-2][1])*(q[0]-h[-2][0])<=0:h.pop()
   h.append(q)
  out+=h[:-1]
 return set(out or p)
profiles=defaultdict(set)
for n5 in range(N//5+1):
 for n4 in range((N-5*n5)//4+1):
  for n3 in range((N-5*n5-4*n4)//3+1):
   for n2 in range((N-5*n5-4*n4-3*n3)//2+1):
    K=n2+2*n3+3*n4+4*n5;W=n3+2*n4+3*n5;T=n4+2*n5
    for B in range(n2+1):profiles[K,B].add((W,T))
R={(K,B,W,T) for (K,B),v in profiles.items() for W,T in hull(v)}
assert len(R)==1475 and len(profiles)==400
cap={}
for K,B in profiles:
 for c in range(min(B,19)+1):cap[K,B,c]=min(U-w[0]*K-w[1]*B-w[2]*c for U,w,_ in C)
raw=[];removed=[]
for branch in range(6):
 lo=[F(0),F(4),F(9)][branch//2]; n=0; r=0
 for K,B,W,T in R:
  for c in range(6 if branch%2 else 0,min(B,19 if branch%2 else 5)+1):
   n+=1;r+=cap[K,B,c]<lo
 raw.append(n);removed.append(r)
prior=[0,0,0,239,11,3815]
assert raw==[6847,3815,6847,3815,6847,3815]
print(json.dumps({'certificates':len(C),'degree_max':max(max(map(int,x['ck'])) for x in DATA['cuts']),'leaves':sum(p[0] for _,_,v in C for p in v),'bernstein_checks':sum(p[1] for _,_,v in C for p in v),'min_bernstein':str(min(p[2] for _,_,v in C for p in v)),'corruption_rejected':True,'abstract_raw':raw,'excluded_new_cuts_alone':removed,'prior_51_excluded':prior,'guaranteed_newly_excluded_lower_bound':[max(0,x-y) for x,y in zip(removed,prior)],'example_K28_B4_C4':str(cap[28,4,4]),'example_K25_B5_C5':str(cap[25,5,5]),'cuts':[{'U':str(U),'w':list(map(str,w))} for U,w,_ in C]},indent=2))
