"""Exact five-macro companion-automaton blocker certificate; standard library only.
Requires predecessor verify.py, imported for finite row witness and source-price checks.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json,sys
from math import prod
from functools import lru_cache
sys.set_int_max_str_digits(0)
import verify as v
P=((16,2),(31,5));Q=v.Q;f=v.f;MCOUNT=5;D=MCOUNT*(36*v.n-14)-14
U=v.U[:];V=[-2,0,-1,2,4,3,2,1,-1,1,3,2,1,0,-2,-3,-4,-6]
assert max(sum(U[h] for h in t) for t in v.C[1])<4*(v.n-2)
assert max(sum(V[h] for h in t) for t in v.C[2])<0

# Symmetry-quotiented companion automaton (overapproximates closed ordered companions).
I=273
rel={k:{r:0 for r in v.R} for k in ('E','2w','2n','5w','5n')}
for x,y,z in product(v.R,repeat=3):
 t=x,y,z;w=v.witness(*t)&252;s=v.src(y)+v.src(z);e=v.dst(y)+v.dst(z);b=1<<(3*s+e)
 if w==0:rel['E'][x]|=b
 for bit in (2,5):
  cnt=sum(v.b(r,bit) for r in t)
  if w==1<<bit and cnt==2:rel[str(bit)+'w'][x]|=b
  if w==0 and cnt==1:rel[str(bit)+'n'][x]|=b
@lru_cache(None)
def mul(a,b):
 return sum(int(any((a>>(3*i+k))&1 and (b>>(3*k+j))&1 for k in range(3)))<<(3*i+j) for i,j in product(range(3),repeat=2))
assert all(mul(I,a)==a==mul(a,I) for a in range(512))
print('companion relations checked',27**3,flush=True)

# Tensor indexed by source, target, and optionally an extra erased real bit.
# The target bit is complemented; the extra bit is not.
def tensor(X,Y,upper,extra=None):
 ports=P+((extra,) if extra is not None else ())
 A=X/f**7;B=(64+Y)/f**7
 def w(r,omit):
  m=v.mark(r)-sum(v.b(r,b) for b in omit);o=5-len(omit)-m
  assert m>=0 and o>=0
  z=A**m*B**o*F(2-v.b(r,4))/f
  return (z.numerator*Q+(z.denominator-1 if upper else 0))//z.denominator
 ordinary={r:w(r,()) for r in v.R};M={};peak=0
 for idx in product((0,1),repeat=len(ports)):
  bits=(idx[0],1-idx[1])+idx[2:]
  weights=[]
  for pos in range(v.n):
   specs=[(bit,c) for (p,bit),c in zip(ports,bits) if p==pos]
   weights.append({r:(w(r,tuple(b for b,c in specs)) if specs else ordinary[r]) for r in v.R if all(v.b(r,b)==c for b,c in specs)})
  z0=0;good=0
  for st in (0,1):
   dp={(st,0,0):1}
   for pos in range(2,v.n):
    tr=[defaultdict(int),defaultdict(int)]
    for r,z in weights[pos].items():tr[v.src(r)][(v.dst(r),v.G(r) if r in v.live else -1,v.J(r) if r in v.live else 0)]+=z
    nd=defaultdict(int)
    for (port,g,h),z in dp.items():
     for (end,e,k),a in tr[port].items():
      key=(end,-1,0) if g==-1 or e==-1 else (end,g+e,h+k)
      nd[key]+=z*a
    dp=nd;peak=max(peak,len(dp))
   for r,u in product(v.R,repeat=2):
    if v.dst(r)!=v.src(u) or v.dst(u)!=st or r not in weights[0] or u not in weights[1]:continue
    h=v.H[v.ht(r),v.ht(u)] if r in v.live and u in v.live else None
    z=sum(z for (port,g,k),z in dp.items() if port==v.src(r) and (h is None or g==-1 or g<=U[h] and k<=V[h]))
    z0+=weights[0][r]*weights[1][u]*z
   bp={(st,I,I,False):1}
   for pos in range(v.n):
    nd=defaultdict(int);l,r=('2w','2n') if pos==16 else ('5n','5w') if pos==31 else ('E','E')
    for (port,a,b,dead),z in bp.items():
     for row,w0 in weights[pos].items():
      if v.src(row)==port:
       nd[v.dst(row),mul(a,rel[l][row]),mul(b,rel[r][row]),dead or row==236]+=z*w0
    bp=nd;peak=max(peak,len(bp))
   good+=sum(z for (port,a,b,dead),z in bp.items() if port==st and dead and not (a&I or b&I))
  assert 0<=good<=z0
  M[idx]=(z0,good)
 return M,peak

# Cycle with density window or at least one companion blocker.
def matrix(X,Y,upper):
 K,p=tensor(X,Y,upper);T,p1=tensor(X,Y,upper,(8,2));out=[[0,0],[0,0]];checks=0
 for x,y in product((0,1),repeat=2):
  def pair(q,a,b):
   return T[a,b,x] if q==0 else T[a,b,1-y] if q==2 else K[a,b]
  for st in (0,1):
   dp={(st,0,False):1}
   for q in range(MCOUNT):
    nd=defaultdict(int)
    for (a,cnt,seen),z in dp.items():
     for b in (0,1):
      total,good=pair(q,a,b)
      nd[b,cnt+a,seen]+=z*(total-good)
      nd[b,cnt+a,True]+=z*good
    dp=nd
   out[x][y]+=sum(z for (a,cnt,seen),z in dp.items() if a==st and (seen or 2<=cnt<=3))
  explicit=0
  for a in product((0,1),repeat=MCOUNT):
   pairs=[pair(q,a[q],a[(q+1)%MCOUNT]) for q in range(MCOUNT)]
   z=prod(t for t,g in pairs)
   if not 2<=sum(a)<=3:z-=prod(t-g for t,g in pairs)
   assert z>=0;explicit+=z;checks+=1
  assert out[x][y]==explicit
 return out,max(p,p1),checks,[K,T]

def compare(M,target):
 h=(F(target)/f)**D*Q**(v.n*MCOUNT);a,b,c,d=[x for r in M for x in r]
 hn,hd=h.numerator,h.denominator
 if hn<a*hd or hn<d*hd or (hn-a*hd)*(hn-d*hd)<b*c*hd**2:return 1
 if hn>a*hd and hn>d*hd and (hn-a*hd)*(hn-d*hd)>b*c*hd**2:return -1
 return 0

def main():
 seed=v.ROUNDS[-1][0];params=v.ROUNDS[-1][1];target='2.22970558766';tests,X,Y=v.pricecheck(seed,params);assert all(tests)
 assert 3*2>MCOUNT and 3*3<2*MCOUNT
 assert any(sum(a)==MCOUNT for a in product(range(1,4),repeat=3))
 assert any(sum(a)==2*MCOUNT for a in product(range(2,5),repeat=3))
 M,p,c,ts=matrix(X,Y,False);print('main',compare(M,target),flush=True)
 T1,p1,c1,ts1=matrix(X*v.tilt**(-718),Y*v.tilt**9,True);print('tail1',compare(T1,target),flush=True)
 T2,p2,c2,ts2=matrix(X*v.tilt**6,Y*v.tilt**(-137),True);print('tail2',compare(T2,target),flush=True)
 assert all(x>0 for r in M for x in r);assert compare(M,target)==1 and compare(T1,target)==compare(T2,target)==-1
 assert compare(M,'2.229705588')==-1
 result={'claim':'Lambda > '+target,'seed':seed,'params':params,'base_ports':P,'outer_ports':[[0,8,2],[2,8,2]],'macro_count':MCOUNT,'source_ones':[2,3],'blocker':'contains row236 and neither companion orientation admits a closed count walk','dimension':D,'main':[[str(x) for x in r] for r in M],'tails':[[[str(x) for x in r] for r in t] for t in (T1,T2)],'tensors':[[{','.join(map(str,k)):[str(x) for x in pair] for k,pair in t.items()} for t in tt] for tt in (ts,ts1,ts2)],'peak':max(p,p1,p2),'cycle_checks':c+c1+c2,'companion_triples':27**3,'controls':['loosen either density cutoff permits conflicting count triples','overstated target rejected by lower matrix; not a universal upper bound'],'price_tests':tests}
 json.dump(result,open('blocker_exact_results.json','w'),indent=2);print('PASS',result['claim'],result['cycle_checks'],'cycle checks',flush=True)
if __name__=='__main__':main()
