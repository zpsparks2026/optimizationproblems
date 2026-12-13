"""Exact scalar transfer for the Gram reserve. Python 3 stdlib only."""
from fractions import Fraction as F
from math import isqrt
D=2**62
d=684894345794
B=F(4294959058,2**32)-F(2*d,D)
assert B==F(1152918950788387551,1152921504606846976)
r0=F(2101,6938); S=10**20
u={n:F(isqrt(n*S*S)+1,S) for n in range(2,61)}
assert all(v*v>n for n,v in u.items())
def U(k):
 r=F(k,10**16); t=r/r0
 return t*B+sum(2*(t**n-t)*u[n]*r0**n for n in range(2,13))+sum(2*u[n]*r**n for n in range(13,61))+2*r**61*(61-60*r)/(1-r)**2
k=3028250815267585
assert F(k,10**16)-r0==F(415632650473,6938000000000000000)
assert F(k-3028250531645374,10**16)==F(283622211,10**16)
assert 1-U(k)>F(3599359743,10**25)
assert U(k+1)>1
print('PASS: radius',F(k,10**16),'budget',B,'slack > 3.599359743e-16')
