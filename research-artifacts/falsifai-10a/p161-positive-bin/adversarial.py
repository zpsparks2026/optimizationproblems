from pathlib import Path
import random, mpmath as mp, math, numpy as np
from fractions import Fraction as F
exec(Path(__file__).with_name('positive_bound.py').read_text().split('P=[profiles(q)')[0])
mp.mp.dps=90
rng=random.Random(2601212)
def encl(z,x):
 assert mp.mpf(float(z.l))<=x<=mp.mpf(float(z.h)),(z.l,x,z.h)
# exact Fraction checks, including sign crossing and binary64 cancellation.
for i in range(2000):
 xs=[F(rng.randint(-2**55,2**55),2**rng.randint(0,55)) for _ in range(4)]
 x,y=xs[:2];z,w=xs[2:];u=I(rat(x.numerator,x.denominator).l,rat(x.numerator,x.denominator).h);v=rat(y.numerator,y.denominator)
 for a,b in [(u+v,x+y),(u-v,x-y),(u*v,x*y),(u.sq(),x*x)]+([(u/v,x/y)] if y else []):assert F.from_float(float(a.l))<=b<=F.from_float(float(a.h))
# deterministic transcendental falsification, not a substitute for interval remainder proofs.
for i in range(300):
 x=F(rng.randint(-2**19,2**19),1024);s,c=trig(I(float(x)));m=mp.mpf(x.numerator)/x.denominator;encl(s,mp.sin(m));encl(c,mp.cos(m))
 z=F(-rng.randint(0,2**22),1024);encl(expneg(I(float(z))),mp.exp(mp.mpf(z.numerator)/z.denominator))
# Bell expansion comparison: for a fixed tuple and weights, check grouped evaluation vs direct products.
for q in range(5):
 for i in range(10):
  B=[[rng.randint(-3,3) for j in range(4)] for k in range(4)]
  # compare after averaging all permutations of X, required by exchangeability
  import itertools
  H=[rng.randint(-3,3) for k in range(5)]
  direct=0
  for perm in itertools.permutations(range(4)):
   for ix in product(range(4),repeat=q):
    v=0
    for par in parts(q):
     if all(len({ix[j] for j in block})==1 for block in par):v+=H[len(par)]*math.prod(B[perm[ix[block[0]]]][len(block)-1] for block in par)
    direct+=v*v
  group=0
  for (k,l,es),m in profiles(q).items():
   group+=m*H[k]*H[l]*sum(math.prod(B[perm[j]][d]**es[j][d] for j in range(4) for d in range(4)) for perm in itertools.permutations(range(4)))
  assert direct==group
# direct enumeration of four-way discrete convolutions
for i in range(100):
 V=[[rng.randint(0,1000) for j in range(rng.randint(1,7))] for k in range(4)];length=sum(map(len,V))-3;nb=8;pack=lambda v:int.from_bytes(b''.join(z.to_bytes(nb,'little') for z in v),'little');raw=math.prod(map(pack,V)).to_bytes(length*nb,'little');got=[int.from_bytes(raw[j:j+nb],'little') for j in range(0,len(raw),nb)];ref=[0]*length
 for ix in product(*[range(len(v)) for v in V]):ref[sum(ix)]+=math.prod(V[j][k] for j,k in enumerate(ix))
 assert got==ref
print('PASS 2000 rational interval trials; 300 sin/cos/exp trials; 50 grouped Bell comparisons; 100 exact packed convolution comparisons')
