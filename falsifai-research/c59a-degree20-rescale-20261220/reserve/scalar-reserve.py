from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, localcontext

# Exact row-zero reserve from the matrix verifier, and classical scalar transfer.
margin = 15580395271732641828471031935195166382827645249266427681087665733632
scale = 69017463467905637874347558622770254524511089721703865551625242237992960000000000
delta = F(1,2500000000000)
assert scale*delta/2 < margin
assert scale*F(1,10**12)/2 > margin # negative control, not infeasibility of the LMI
r=F(6056505587,20000000000)
B=F(4503599626089511,2**52)
B1=B-delta
P=10**45
def cap(n):
    q=isqrt(n*P*P)+1
    assert q*q>n*P*P
    return 2*F(q,P)
def budget(s,b):
    assert r<=s<1
    return s/r*b+sum(cap(n)*(s**n-s*r**(n-1)) for n in range(2,21))+sum(cap(n)*s**n for n in range(21,61))+s**61*(62-61*s)/(1-s)**2
old=F(302825279371436,10**15)
new=F(302825279371511,10**15)
control=F(302825279371512,10**15)
assert F(302825279371,10**12)<old<new<control
assert budget(new,B1)<1<budget(control,B1)
assert budget(new,B)>1
with localcontext() as c:
    c.prec=40
    for label,s,b in [('new',new,B1),('next grid',control,B1),('no reserve',new,B)]:
        slack=1-budget(s,b)
        print(label,s,Decimal(slack.numerator)/Decimal(slack.denominator))
    print('new truncated bound',B1)
