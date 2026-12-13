"""Unweighted independent exact counts, including the overlap subtracted twice in the weighted proof."""
from itertools import product
from collections import Counter,defaultdict
from alternating_exact import R,b,v,step,score,idx,H
import json,time
out=[]
for s,t in product(range(2),repeat=2):
 dp={(i,i,-1,0,0,False):1 for i in (0,1)}
 for pos in range(28):
  tr=defaultdict(Counter)
  for r in R:
   if pos==14 and b(r,2)!=s or pos==27 and 1-b(r,5)!=t:continue
   i,j=step(r,pos>=14);block=r==236
   h=idx[v.ht(r)] if pos==0 and not block else -1
   g1=0 if block else score(r,pos>=14,1);g2=0 if block else score(r,pos>=14,2)
   tr[i][j,h,g1,g2,block]+=1
  nd=defaultdict(int)
  for (a,i,h,g1,g2,blocked),z in dp.items():
   for (j,hh,x,y,bb),w in tr[i].items():
    key=(a,j,-1,0,0,True) if blocked or bb else (a,j,hh if pos==0 else h,g1+x,g2+y,False)
    nd[key]+=z*w
  dp=nd
 c=Counter()
 for (a,j,h,g1,g2,block),z in dp.items():
  if a!=j:continue
  c['all']+=z
  if block:c['blocker']+=z;c['accepted']+=z;continue
  u=g1<H[1][h];w=g2<H[2][h]
  if u:c['loss1']+=z
  if w:c['loss2']+=z
  if u and w:c['overlap']+=z
  if not u and not w:c['accepted']+=z
 assert c['all']-c['loss1']-c['loss2']+c['overlap']==c['accepted']
 out.append({'s':s,'t':t,**dict(c)})
 print(s,t,dict(c),'final_states',len(dp),flush=True)
json.dump(out,open('count_macros.json','w'),indent=2)
