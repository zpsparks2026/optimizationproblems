from fractions import Fraction as F
from math import isqrt
r0=F(2101,6938)
B=F(4294959058,2**32)
S=10**20
def u(n):
    z=isqrt(n*S*S)+1
    assert z*z>=n*S*S and (z-1)**2<=n*S*S
    return F(z,S)
def U(m):
    r=F(m,10**16)
    t=r/r0
    return t*B+sum(2*(t**n-t)*u(n)*r0**n for n in range(2,13))+sum(2*u(n)*r**n for n in range(13,61))+2*r**61*(61-60*r)/(1-r)**2
m=3028250263087687
assert F(m,10**16)>r0
assert 1-U(m)>F(4503261908,10**25)
assert U(m+1)>1
assert U(3028252794909875)>1
assert U(3028250263087680)<1
print("strict positive slack > 4.503261908e-16; exact improvement:",F(m,10**16)-r0)
