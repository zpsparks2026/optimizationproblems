"""Independent elementary cap constants for the universal crop transfer.
No external coefficient files. Standard library, exact rational arithmetic."""
from fractions import Fraction as F
from math import isqrt, comb
import json

def atan_bounds(x, n=32):
    assert 0 < x < 1 and n % 2 == 0
    lo=sum(((-1)**k*x**(2*k+1)/ (2*k+1) for k in range(n)), F(0))
    return lo, lo+x**(2*n+1)/(2*n+1)

a,b=atan_bounds(F(1,5)),atan_bounds(F(1,239))
pilo,pihi=16*a[0]-4*b[1],16*a[1]-4*b[0]
pi_floor=F(314159265358979323846,10**20)
assert pilo>pi_floor>F(157,50)

def sqrt_bounds(x):
    scale=10**40
    k=isqrt(x.numerator*scale**2//x.denominator)
    lo,hi=F(k,scale),F(k+1,scale)
    assert lo**2<=x<hi**2
    return lo,hi

def cap(d,N):
    z=1-d*d/6
    assert 0<z<=F(1,3)
    # S(d)=3*pi*z^(5/2) * sum c_k*z^k/(2k+5), with c_k=binom(2k,k)/4^k.
    sl,sh=sqrt_bounds(z)
    series=sum((F(comb(2*k,k),4**k)*z**k/(2*k+5) for k in range(N)),F(0))
    tail=F(comb(2*N,N),4**N)*z**N/((2*N+5)*(1-z))
    return 3*pilo*z*z*sl*series, 3*pihi*z*z*sh*(series+tail)

def out(x, upper):
    y=x*10**24
    return str(-(-y.numerator//y.denominator) if upper else y.numerator//y.denominator)

rows=[]
controls=[]
for label,d,mult,target in [('23*S(2)',F(2),23,F(3197,1000)),('S(2.2403)',F(22403,10000),1,F(217,10000)),('S(2.30)',F(23,10),1,F(5471880213640047,576460752303423488))]:
    for n in range(1,121):
        lo,hi=(mult*v for v in cap(d,n))
        if hi<target: break
    else: raise AssertionError(label)
    assert hi<target and lo<=hi
    rows.append(dict(name=label,terms=n,lo24=out(lo,False),hi24=out(hi,True),target=str(target),strict=True))
    # Falsify a deliberately over-tight cap upper bound with a separate lower enclosure.
    debit={'23*S(2)':F(1,1000),'S(2.2403)':F(1,100000),'S(2.30)':F(1,10**12)}[label]
    false_upper=target-debit
    assert mult*cap(d,24)[0]>false_upper
    controls.append({'name':label,'false_upper':str(false_upper)})
# Direct derivative bound, independent of subtracting two close transcendental cap values.
d0,d1=F(23,10),F(5751,2500)
w=F(3,2)-d1*d1/4
h=F(21,50)
assert w>h*h>0
loss=F(2,3)*F(157,50)*h**3*(d1-d0)
assert loss==F(484659,7812500000)
# At every d in [d0,d1], -S'(d)=(2*pi/3)(3/2-d^2/4)^(3/2) > (2/3)(157/50)h^3.
# Confirm the loss independently by exact cap subtraction, not by derivative alone.
lo=cap(d0,12)[0]-cap(d1,12)[1]
assert lo>loss
hi=cap(d0,24)[1]-cap(d1,24)[0]
assert hi<loss+F(1,10**6)
controls.append({'name':'cap loss','false_lower':str(loss+F(1,10**6))})
# Finite volume transfer guard, independent of the actual scalar certificate.
# pi^2 lower bound implies denominator >0; density derivative sign is -L*(1-q)/(2 den^2).
L=F(3655185507559476189842074227,1125899906842624000000000000)
assert L>0 and F(9,8)*pi_floor**2-L>0
# A universal simple center count bound from disjoint unit balls inside radius 1+sqrt(6).
# (1+sqrt(6))^4=73+28sqrt(6)<142; includes the central site, so M<=140.
assert F(69,28)**2>6
print(json.dumps(dict(rows=rows,controls=controls,pi_floor=str(pi_floor),cap_loss=str(loss),cap_loss_direct_lower24=out(lo,False),cap_loss_terms=12,finite_neighbor_cap=140,scope='Exact cap and elementary universal transfer guards only; no full continuous proof, native or clean-checkout replay.'),indent=2))
