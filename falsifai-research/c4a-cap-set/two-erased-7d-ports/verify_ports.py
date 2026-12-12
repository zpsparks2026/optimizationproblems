"""Exact verifier for two-erased-7D-port closed macro paths. Inherits row synchronization and physical price witnesses from verify.py (pinned public predecessor)."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json
import verify as v
P=((16,2),(31,5));D=36*v.n-14
U=v.U[:];V=[-2,0,-1,2,4,3,2,1,-1,1,3,2,1,0,-2,-3,-4,-6]
assert max(sum(U[h] for h in t) for t in v.C[1])<4*(v.n-2)
assert max(sum(V[h] for h in t) for t in v.C[2])<0
Q=v.Q;f=v.f

def matrix(X,Y,upper):
 A=X/f**7;B=(64+Y)/f**7
 def w(r,omit):
  m=v.mark(r)-sum(v.b(r,b) for b in omit);o=5-len(omit)-m
  z=A**m*B**o*F(2-v.b(r,4))/f
  return (z.numerator*Q+(z.denominator-1 if upper else 0))//z.denominator
 M=[[0,0],[0,0]];peak=0;ordinary={r:w(r,()) for r in v.R}
 for i,j in product((0,1),repeat=2):
  weights=[]
  for pos in range(v.n):
   specs=[(bit,c) for (p,bit),c in zip(P,(i,1-j)) if p==pos]
   weights.append({r:(w(r,tuple(b for b,c in specs)) if specs else ordinary[r]) for r in v.R if all(v.b(r,b)==c for b,c in specs)})
  for st in (0,1):
   dp={(st,0,0):1}
   for pos in range(2,v.n):
    tr=[defaultdict(int),defaultdict(int)]
    for r,z in weights[pos].items():tr[v.src(r)][(v.dst(r),v.G(r) if r in v.live else -1,v.J(r) if r in v.live else 0)]+=z
    nd=defaultdict(int)
    for (port,g,h),z in dp.items():
     for (end,e,k),a in tr[port].items():
      key=(end,-1,0) if g==-1 or e==-1 else (end,g+e,h+k);nd[key]+=z*a
    dp=nd;peak=max(peak,len(dp))
   for r,u in product(v.R,repeat=2):
    if v.dst(r)!=v.src(u) or v.dst(u)!=st or r not in weights[0] or u not in weights[1]:continue
    h=v.H[v.ht(r),v.ht(u)] if r in v.live and u in v.live else None
    z=sum(z for (port,g,k),z in dp.items() if port==v.src(r) and (h is None or g==-1 or g<=U[h] and k<=V[h]))
    M[i][j]+=weights[0][r]*weights[1][u]*z
 return M,peak

def compare(M,target):
 h=(F(target)/f)**D*Q**v.n;a,b,c,d=[x for r in M for x in r]
 if h<a or h<d or (h-a)*(h-d)<b*c:return 1
 if h>a and h>d and (h-a)*(h-d)>b*c:return -1
 return 0

def main():
 # Direct starting seed is the final strictly proved predecessor target; for independent chain use original four rounds first.
 seed=v.ROUNDS[-1][0];params=v.ROUNDS[-1][1];target='2.22966631903';tests,X,Y=v.pricecheck(seed,params);assert all(tests)
 # Establish strict inequality with exact entrywise lower and upper rounded certificates.
 M,p=matrix(X,Y,False);T1,p1=matrix(X*v.tilt**(-718),Y*v.tilt**9,True);T2,p2=matrix(X*v.tilt**6,Y*v.tilt**(-137),True)
 print('comparisons',compare(M,target),compare(T1,target),compare(T2,target),flush=True)
 assert all(x>0 for r in M for x in r);assert compare(M,target)==1 and compare(T1,target)==compare(T2,target)==-1
 assert compare(M,'2.22967576593')==-1
 result={'claim':'Lambda > '+target,'seed':seed,'params':params,'ports':P,'dimension':D,'main':[[str(x) for x in r] for r in M],'tails':[[[str(x) for x in r] for r in t] for t in (T1,T2)],'peak':max(p,p1,p2),'controls':['stronger frontier target rejected by lower matrix; not a universal upper bound'],'price_tests':tests}
 json.dump(result,open('port_exact_results.json','w'),indent=2);print('PASS',result['claim'],flush=True)
if __name__=='__main__':main()
