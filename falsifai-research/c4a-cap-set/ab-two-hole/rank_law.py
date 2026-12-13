"""Independent simple potential audit of the finite A/B row law."""
from itertools import product
from collections import Counter
from alternating_exact import R,step,score,H,idx,v
rank=lambda s:2 if s==2 else 0 if s==1 else 1
C=Counter()
for k in (0,1):
 for t in product(R,repeat=3):
  if any(sum((r>>j)&1 for r in t)==2 for j in (2,3,4,5,6,7)):continue
  a,z=map(sum,zip(*(step(r,k) for r in t)))
  assert rank(a)>=rank(z);C['compatible']+=1
  if rank(a)!=rank(z):C['strict']+=1;continue
  C['level']+=1
  if a in (1,2):
   assert z==a and 236 not in t and sum(score(r,k,a) for r in t)<=0
   if not k:assert sum(H[a][idx[v.ht(r)]] for r in t)>0
  else:assert z in (0,3) and len(set(t))==1
print(dict(C))
