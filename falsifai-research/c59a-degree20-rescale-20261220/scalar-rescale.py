from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, localcontext

# Source-dependent scalar audit, NOT a replay of the 229 PSD blocks.
r0 = F(6056505587, 20000000000)
B = F(4503599626089511, 2**52)
scale = 10**45
def cap(n):
    q = isqrt(n * scale**2) + 1
    assert q*q > n*scale**2
    return 2*F(q, scale)

def budget(s):
    assert r0 <= s < 1
    return (s/r0*B
            + sum((cap(n)*(s**n-s*r0**(n-1)) for n in range(2,21)), F(0))
            + sum((cap(n)*s**n for n in range(21,61)), F(0))
            + s**61*(62-61*s)/(1-s)**2)
def display(x):
    with localcontext() as c:
        c.prec = 40
        return str(Decimal(x.numerator)/Decimal(x.denominator))

old=F(302825279371,10**12)
candidate=F(302825279371436,10**15)
control=F(302825279371437,10**15)
assert old < candidate < control
assert budget(old)<1 and budget(candidate)<1 and budget(control)>1
for s in [old,candidate,control]:
    slack=1-budget(s)
    print(s,display(slack))
    print("exact numerator:",slack.numerator)
    print("exact denominator:",slack.denominator)
