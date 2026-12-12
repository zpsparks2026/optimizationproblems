from fractions import Fraction as F
from itertools import combinations, product
import json

def inv(a):
 n=len(a); a=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
 for j in range(n):
  assert a[j][j]>0
  z=a[j][j]; a[j]=[v/z for v in a[j]]
  for i in range(n):
   if i!=j:
    z=a[i][j]; a[i]=[x-z*y for x,y in zip(a[i],a[j])]
 return [row[n:] for row in a]

def envelope(h):
 return max(1/(1+3*h),(8*h**3+4*h**2-6*h+3)/(8*h+1))

pairs=list(combinations(range(4),2)); n=0; sharp=0; controls=0
hs=sorted(set([F(k,100) for k in range(25,51)]+[F(2953,10000),F(2954,10000),F(295,1000),F(296,1000),F(1,3)]))
for h in hs:
 best=F(0)
 for entries in product([h,F(1,2)],repeat=6):
  G=[[F(i==j) for j in range(4)] for i in range(4)]
  for (i,j),t in zip(pairs,entries): G[i][j]=G[j][i]=t
  Gi=inv(G)
  for a in product([h,F(1,2)],repeat=4):
   q=sum(a[i]*Gi[i][j]*a[j] for i in range(4) for j in range(4)); assert q<=envelope(h); n+=1; best=max(best,q)
 assert best==envelope(h); sharp+=1
 if h>F(1,4): assert 2*best-1<h
 if h>=F(1,3): assert 2*best-1<=0
 if h<F(295,1000): assert best>1/(1+3*h); controls+=1
print(json.dumps(dict(grid_points=len(hs),vertex_checks=n,sharp_maxima=sharp,negative_controls_against_U_only=controls,endpoint_pair=str(2*envelope(F(1,2))-1),h_04_pair=str(2*envelope(F(2,5))-1)),sort_keys=True))
