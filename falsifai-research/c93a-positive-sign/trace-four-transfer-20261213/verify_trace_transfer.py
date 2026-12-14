#!/usr/bin/env python3
"""Exact rational transfer check; optional argument is pinned prior RESULT.json.
Run with Python 3, no third-party packages. No inherited Arb replay is claimed."""
from fractions import Fraction as F
from math import factorial
import sys, json, hashlib

def atan(q,n):
    s=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0))
    t=s+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(s,t),max(s,t)
a,b=atan(5,36); c,d=atan(239,12)
lo,hi=16*a-4*d,16*b-4*c
p=F('3.14159265358979323846'); ph=F('3.14159265358979323847')
assert p<lo<hi<ph
r=F(2752003,5000000); delta=F(12535,10**12); R=r+delta
z=2*p*R**2
err=2*(ph-p)*R**2+(2*ph*R**2)**26/factorial(26)
assert 2*ph*R**2<2
n=13
coeff=[F((-1)**i)*z**(2*i)/factorial(2*i) for i in range(n)]
M=[[coeff[i]*F(2,2*(i+j)+1) for j in range(n)] for i in range(n)]
M2=[[sum((M[i][k]*M[k][j] for k in range(n)),F(0)) for j in range(n)] for i in range(n)]
trace=R**4*sum((M2[i][j]*M2[j][i] for i in range(n) for j in range(n)),F(0))
upper=trace+(2*R)**4*4*err*(1+err)**3
k=F('0.929048')
assert upper<k**4
H0=F('3.015875462232378'); H1=F('26406.648478714')
H2=F('2117374677287.630'); eold=F('0.000000003125135793414564')
tail=F('0.002346052569863439'); d=F(199,200)
if len(sys.argv)>1:
    raw=open(sys.argv[1],'rb').read()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='71173d91f6bd3537662dfe9a612a74e29f05c083'
    j=json.loads(raw); S=int(j['scale'])
    for key,v in [('h0',H0),('h1',H1),('globalH2',H2),('oldResidual',eold)]:
        assert v>=F(int(j[key][1]),S)
    assert tail<=F(int(j['absoluteTail'][0]),S)
def transfer(t):
    RR=r+t
    B=H0+H1*t+H2*t**2/2+5*t
    L=t*(2*ph*d*r*r+2*B)
    e=eold/(1-120*t/r)+F(1,10**79)+L
    rhs=2*RR*e/(1-k)
    margins=[m-2*ph*d*y*t-L for m,y in [(F(1,10**5),106),(F(2,10**5),125),(F(1,2000),1000)]]+[tail-L]
    return rhs,margins
rhs,margins=transfer(delta)
assert min(margins)>rhs
rhs_bad,margins_bad=transfer(F(12550,10**12))
assert min(margins_bad)<rhs_bad
endpoint=F('0.302940834277802397901156')
assert endpoint==(R-F(1,10**12))**2<R**2
assert endpoint>F('0.30294083357989442161')>F('0.30294082048036')
print('trace upper',float(upper),'target fourth power',float(k**4))
print('trace slack',float(k**4-upper),'kernel uniform error',float(err))
print('R squared',R**2,'strict reported endpoint',endpoint)
print('right side',float(rhs),'four margins',list(map(float,margins)))
print('four strict margin surpluses',[float(m-rhs) for m in margins])
print('larger displacement transfer rejected',float(min(margins_bad)-rhs_bad))
print('exact gain over prior posted bound',endpoint-F('0.30294083357989442161'))
print('exact gain over Feng',endpoint-F('0.30294082048036'))
print('PASS: exact trace and conditional transfer arithmetic; prior physical inputs and compact Arb proof not replayed here.')
