from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, localcontext

# Independently re-evaluate the scalar consequence of the pinned author-side matrix replay.
# This script does not replay the upstream matrices.
M = 15580395271732641828471031935195166382827645249266427681087665733632
Q = 69017463467905637874347558622770254524511089721703865551625242237992960000000000
r = F(6056505587, 20000000000)
B = F(4503599626089511, 2**52)
old_delta = F(1, 2500000000000)
D = F(2*M, Q)
# Round down to keep strict PD in the original diagonal-dominance proof.
D_strict = F((D*10**30).__floor__(), 10**30)
assert old_delta < D_strict < D
assert M-Q*D_strict/2>0
assert M-Q*D/2==0
assert M-Q*(D_strict+F(1,10**30))/2<0
P = 10**50
N = 100
caps = {n: F(2*(isqrt(n*P*P)+1),P) for n in range(2,N+1)}
assert all(v*v>4*n for n,v in caps.items())
def upper(s, delta, N=N):
    assert r<=s<1
    return s/r*(B-delta)+sum(caps[n]*(s**n-s*r**(n-1)) for n in range(2,21))+sum(caps[n]*s**n for n in range(21,N+1))+s**(N+1)*(N+2-(N+1)*s)/(1-s)**2

def dec(x):
    with localcontext() as c:
        c.prec=55
        return str(Decimal(x.numerator)/Decimal(x.denominator))

def search(delta, places):
    den=10**places
    lo=(r*den).__ceil__(); hi=lo+10**(places-9)
    assert upper(F(lo,den),delta)<1<upper(F(hi,den),delta)
    while hi-lo>1:
        mid=(lo+hi)//2
        if upper(F(mid,den),delta)<1:lo=mid
        else:hi=mid
    s,t=F(lo,den),F(hi,den)
    assert upper(s,delta)<1<upper(t,delta)
    return s,t

old=F(302825279371511,10**15)
assert upper(old,old_delta)<1
s,t=search(D_strict,24)
assert s>old
assert upper(s,old_delta)>1
assert upper(s,D_strict,60)<1
print('max reserve',D,dec(D))
print('strict reserve',D_strict,dec(D_strict))
print('strict residual slack',dec(M-Q*D_strict/2))
print('new endpoint',s,dec(s))
print('new slack',dec(1-upper(s,D_strict)))
print('next grid',t,dec(t),'slack',dec(1-upper(t,D_strict)))
print('old reserve at new endpoint slack',dec(1-upper(s,old_delta)))
print('gain over prior authored endpoint',dec(s-old))
print('gain over listed Tir endpoint',dec(s-F(302825279371,10**12)))
