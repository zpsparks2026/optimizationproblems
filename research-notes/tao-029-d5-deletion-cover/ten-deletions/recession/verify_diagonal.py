from fractions import Fraction as F
from itertools import product
s=F(1,6); alpha=F(7,10)
f0=(2*alpha-s)/4-s*alpha**2
f1=F(1,2)+alpha**2-2*alpha*s
f2=3*(2*alpha-s)/4
f3=F(1,2)
assert all(c>0 for c in [f0,f1,f2,f3])
assert (f0-f2/3,f1-f3,4*f2/3,2*f3)==(-s*alpha**2,alpha**2-2*alpha*s,2*alpha-s,1)
assert sum([f0,f1,f2,f3])==(1-s)*(1+alpha)**2
assert sum([f0,f1,f2,f3])/f0==F(85,8)
v=max(sum(F(x)**2 for x in b)-F(sum(b)**2,5) for b in product([0,1],repeat=5))
assert v==F(6,5)
print(f0,f1,f2,f3,F(85,8),v)
