"""Standalone exact graph-cycle contraction; requires pinned predecessor verify.py.
No NumPy/SciPy used. Run without -O."""
import verify as v
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json,time
Q=10**40;V=[-2,0,-1,2,4,3,2,1,-1,1,3,2,1,0,-2,-3,-4,-6]
assert max(sum(V[h] for h in t) for t in v.C[2])<0
v.n=31;v.U=[36,36,39,36,36,39,38,41,41,37,37,40,39,42,42,39,42,42]
assert max(sum(v.U[h] for h in t) for t in v.C[1])<4*(v.n-2)
BASE=((15,2),(30,5));HUB=BASE+((7,2),(23,5));L1,L2=1,31;D=(36*v.n-14)*(L1+L2-2)+36*v.n-28

def exact_macro(X,Y,ports,upper):
 rnd=lambda n,d:(n+d-1)//d if upper else n//d
 A=X/v.f**7;B=(64+Y)/v.f**7
 cache={};W={}
 def w(r,omit):
  key=(r,omit)
  if key not in cache:
   a=sum(v.b(r,b) for b in (2,3,5,6,7) if b not in omit)
   z=A**a*B**(5-len(omit)-a)*F(2-v.b(r,4))/v.f
   cache[key]=rnd(z.numerator*Q,z.denominator)
  return cache[key]
 for states in product((0,1),repeat=len(ports)):
  req=defaultdict(list)
  for k,((p,b),c) in enumerate(zip(ports,states)):req[p].append((b,c if k%2==0 else 1-c))
  weights=[{r:w(r,tuple(sorted(b for b,c in req[p]))) for r in v.R if all(v.b(r,b)==c for b,c in req[p])} for p in range(v.n)]
  trans=[]
  for p in range(2,v.n):
   t=[defaultdict(int),defaultdict(int)]
   for r,z in weights[p].items():t[v.src(r)][v.dst(r),v.G(r) if r in v.live else -1,v.J(r) if r in v.live else 0]+=z
   trans.append(t)
  total=0
  for start in (0,1):
   dp={(start,0,0):Q}
   for t in trans:
    nd=defaultdict(int)
    for (port,g,j),z in dp.items():
     for (s,a,b),w0 in t[port].items():nd[(s,-1,0) if g<0 or a<0 else (s,g+a,j+b)]+=z*w0
    dp={s:rnd(z,Q) for s,z in nd.items()}
   for r,u in product(weights[0],weights[1]):
    if v.dst(u)!=start or v.dst(r)!=v.src(u):continue
    h=v.H[v.ht(r),v.ht(u)] if r in v.live and u in v.live else None
    z=sum(z for (p,g,j),z in dp.items() if p==v.src(r) and (h is None or g<0 or g<=v.U[h] and j<=V[h]))
    total+=weights[0][r]*weights[1][u]*z
  W[states]=rnd(total,Q*Q)
 return W

def path_table(A,L,upper):
 rnd=lambda n,d:(n+d-1)//d if upper else n//d
 P={(s,s,s):Q for s in (0,1)}
 for length in range(2,L+1):
  nxt=defaultdict(int)
  for (s,t,k),w in P.items():
   for u in (0,1):nxt[s,u,k+u]+=w*A[t,u]
  P={key:rnd(w,Q) for key,w in nxt.items()}
 return P

def contract(A,H,l,m,upper):
 rnd=lambda n,d:(n+d-1)//d if upper else n//d
 P=path_table(A,l,upper);R=path_table(A,m,upper)
 C=[[0]*4 for _ in range(4)]
 for i,j in product(range(4),repeat=2):
  bi,bo=divmod(i,2);ai,ao=divmod(j,2)
  C[i][j]=rnd(sum(P.get((bo,ai,k),0)*R.get((ao,bi,h),0) for k,h in product(range(l+1),range(m+1)) if l+m<3*(k+h)<2*(l+m)),Q)
 HM=[[H[(*divmod(i,2),*divmod(j,2))] for j in range(4)] for i in range(4)]
 T=[[rnd(sum(HM[i][k]*C[k][j] for k in range(4)),Q) for j in range(4)] for i in range(4)]
 return HM,C,T

def cw(T,target,sign):
 # rational witness by four power iterations, scaling unnecessary
 w=[1]*len(T)
 for _ in range(4):w=[sum(a*b for a,b in zip(row,w)) for row in T]
 assert min(w)>0
 # Bound threshold rational by binary exponentiation with outward fixed point rounding.
 # Direct Fraction exponent also exact but has very large numerators; choose interval.
 z=F(target)/v.f;P=10**60
 def mul(a,b,up):return (a*b+(P-1 if up else 0))//P
 def powbound(up):
  a=(z.numerator*P+(z.denominator-1 if up else 0))//z.denominator;n=D;r=P
  while n:
   if n&1:r=mul(r,a,up)
   a=mul(a,a,up);n//=2
  return r
 # For lower main compare to upper threshold, for upper tail to lower threshold.
 h=powbound(sign>0);lhs=[sum(a*b for a,b in zip(row,w))*P for row in T];rhs=[h*Q*a for a in w]
 valid=all(sign*(a-b)>0 for a,b in zip(lhs,rhs))
 return valid,w,h,min(F(a,b) for a,b in zip(lhs,rhs)),max(F(a,b) for a,b in zip(lhs,rhs))

def main():
 tests,X,Y=v.pricecheck(*v.ROUNDS[-1][:2]);assert all(tests)
 target='2.22967371';t=v.tilt
 out={'target':target,'dim_per_period':D,'ports':HUB,'lengths':[L1,L2],'price_tests':tests,'cases':[]}
 for name,x,y,up,sgn in [('main',X,Y,False,1),('tail1',X*t**(-718),Y*t**9,True,-1),('tail2',X*t**6,Y*t**(-137),True,-1)]:
  start=time.monotonic();A=exact_macro(x,y,BASE,up);H=exact_macro(x,y,HUB,up);HM,C,T=contract(A,H,L1,L2,up)
  good,w,h,lo,hi=cw(T,target,sgn);assert min(min(row) for row in T)>0
  print(name,good,float(lo),float(hi),'time',time.monotonic()-start,flush=True)
  out['cases'].append(dict(name=name,passed=good,hub=HM,path=C,transfer=T,w=w,threshold=h,ratio=[str(lo),str(hi)]))
  json.dump(out,open('cactus31_exact.json','w'),indent=2)
 assert all(c['passed'] for c in out['cases'])
 # negative controls: too-high main and too-low tail thresholds, zero vector rejected by positivity
 assert not cw(out['cases'][0]['transfer'],'2.22967576593',1)[0]
 assert not cw(out['cases'][1]['transfer'],'2.2292',-1)[0]
 assert not cw(out['cases'][2]['transfer'],'2.2292',-1)[0]
 out['controls']=3;json.dump(out,open('cactus31_exact.json','w'),indent=2)
 print('PASS',target,'3 exact spectral cases; 3 controls',flush=True)
if __name__=='__main__':main()
