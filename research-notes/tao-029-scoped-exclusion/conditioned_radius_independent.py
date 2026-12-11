from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb
from random import Random
from collections import Counter
from hashlib import sha256
import json
C=F(18481,25000)**2
lo=F(73923,100000); hi=F(18481,25000)
V=F(9649499849332599,800000000000000)
a=F(307,125); b=F(2569,1000)
def A(x): return F(15,8)*x**3-F(3,4)*x
def R2(x): return (1-F(5,4)*x*x)**3/3
assert A(lo)>F(1,10) and (A(lo)-F(1,10))**2 < R2(lo)
assert A(hi)>F(1,10) and (A(hi)-F(1,10))**2 > R2(hi)
assert a*a>V/2 and b*b>C*V
counts=Counter()
for xs in combinations_with_replacement(range(-9,10),4):
    z=-sum(xs)
    if z<xs[-1] or z>9: continue
    x=xs+(z,); q2=sum(t*t for t in x); q3=sum(t**3 for t in x)
    if not q2: continue
    counts['spectra']+=1
    for t in x:
        assert 4*q2>=5*t*t
        assert 3*(8*q3-15*t**3+6*q2*t)**2 <= (4*q2-5*t*t)**3
        counts['component_envelopes']+=1
        if 100*q3*q3<=q2**3:
            assert t*t<=C*q2; counts['small_skew_components']+=1
        if q3>=0 and t<=0:
            assert 2*t*t<=q2; counts['signed_components']+=1
# Direct exact checks on D5-family code frames, no floating point.
roots=[]
for i in range(5):
 for j in range(i+1,5):
  for si in [-1,1]:
   for sj in [-1,1]:
    v=[0]*5; v[i]=si; v[j]=sj; roots.append(v)
assert len(roots)==40
assert all(sum(x*y for x,y in zip(v,w))<=1 for i,v in enumerate(roots) for w in roots[i+1:]); counts['D5_pairs']=780
rng=Random(29)
def matmul(a,b): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def bil(m,v,w): return sum(v[i]*m[i][j]*w[j] for i in range(5) for j in range(5))
for vs in [roots,roots[:-1]]+[rng.sample(roots,rng.randrange(20,40)) for _ in range(500)]:
 N=len(vs); H=[[5*sum(v[i]*v[j] for v in vs)-2*N*(i==j) for j in range(5)] for i in range(5)] # H = 10 times centered frame
 H2=matmul(H,H); p2=sum(H2[i][i] for i in range(5)); p3=sum(H2[i][j]*H[j][i] for i in range(5) for j in range(5))
 assert sum(H[i][i] for i in range(5))==0
 if p2<400 or abs(p3)>2*p2: continue
 counts['frame_branch_controls']+=1
 M=[[C*p2*(i==j)-H2[i][j] for j in range(5)] for i in range(5)]
 # Test full pair 2x2 compression, including all diagonal and off-diagonal bilinear forms.
 for i,v in enumerate(vs):
  vv=bil(M,v,v); assert vv>=0
  for w in vs[i+1:]:
   ww=bil(M,w,w); vw=bil(M,v,w)
   assert ww>=0 and vv*ww>=vw*vw; counts['radius_pair_PSD']+=1
 if p3>=0 and F(p2,100)<=V:
  counts['signed_frame_controls']+=1
  M=[[100*a*b*(i==j)+10*(b-a)*H[i][j]-H2[i][j] for j in range(5)] for i in range(5)]
  for i,v in enumerate(vs):
   vv=bil(M,v,v); assert vv>=0
   for w in vs[i+1:]:
    ww=bil(M,w,w); vw=bil(M,v,w)
    assert ww>=0 and vv*ww>=vw*vw; counts['secant_pair_PSD']+=1
print(json.dumps(dict(counts),sort_keys=True))
print('radius_square',C,'bracket',lo,hi,'positive_gap',3*(A(hi)-F(1,10))**2-3*R2(hi))
