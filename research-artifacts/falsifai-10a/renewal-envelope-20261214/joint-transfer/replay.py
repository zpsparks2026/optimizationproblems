#!/usr/bin/env python3
# Exact joint renewal gate, conditional on the authenticated numerical head,
# its error model and actual fourth-derivative RMS. No pair/derivative replay.
import hashlib,json,math
from fractions import Fraction as Q
from pathlib import Path
S=2**120

def read(p,d):
    b=Path(p).read_bytes()
    if hashlib.sha256(b).hexdigest()!=d: raise ValueError(p+' digest')
    return json.loads(b)
def down(x):return Q(x.numerator*S//x.denominator,S)
def up(x):return -down(-x)
def atan(x):
    z=sum(((-1)**j*x**(2*j+1)/(2*j+1) for j in range(64)),Q(0))
    return z,z+x**129/129
def asin(x):
    z=sum((Q(math.comb(2*j,j),4**j*(2*j+1))*x**(2*j+1) for j in range(192)),Q(0))
    return z,z+Q(math.comb(384,192),4**192*385)*x**385/(1-x*x)
def rt(x):return Q(math.isqrt(x.numerator*S*S//x.denominator)+1,S)
H=read('SIGNED_HEAD_RESULT.json','f8f401468de57dd9063cddaa1ee5fd7146efb0e98b17be4e6a2a92c10513b8bc')
D=read('REPAIRED_LOW_TENSOR_RESULT.json','749aa92e1315e2e1799a8c84c9ad77f620d28ef3e52db7dd8654c834ef5e7ae2')
I=[(Q(int(l),S),Q(int(u),S)) for l,u in H['odd_intervals']]
assert H['scale_bits']==120 and len(I)==802 and all(l<=u for l,u in I)
E=Q(2,10**15); err=Q(H['global_l1_error'])+E
assert I[0][0]-sum(max(abs(l),abs(u)) for l,u in I[1:])-err+E==Q(H['W_head_lower'])
s=Q(159,50);p=Q(8183,10**10);a=1-p;r=s*s/(1+s*s);lam=(1+s*s)/2
l,u=atan(Q(1,5));v,w=atan(Q(1,239));pl,pu=16*l-4*w,16*u-4*v
l,u=atan(1/s);b0,b1=2*l/pu,2*u/pl;l,u=asin(r)
c0,c1=b0*b0,b1*b1;cl,cu=2*l/pu+2*b0-1,2*u/pl+2*b1-1
assert 0<c0<=c1<cl<=cu<1
l1,u1=(Q(int(z),S) for z in D['intervals_scaled'][1]);l1-=E;u1+=E
assert Q('.882668')<l1<=u1<Q('.882669')
xl,xu=(a*l1+p*r)/(1-p*c0),(a*u1+p*r)/(1-p*c1)
F=lambda d,h:-a*abs(d)+2*min(a*max(-d,0),h)
G=a*(I[0][0]-err);v=Q(0);q=Q(1);ratio=Q(1,2);power=r
for j,(lo,hi) in enumerate(I[1:],1):
    v=r*v+q;q*=Q(2*j-1,2*j);power*=r*r
    h=down(p*(q*power/(2*j+1)+xl*s*s*ratio*v*v/(pu*pu*lam*lam)))
    assert h>=0
    G+=min(F(lo,h),F(hi,h));ratio*=Q((2*j)**2,(2*j+1)*(2*j+2))
W=sum((up(Q(1,k**8)) for k in range(1605,1605+8192,2)),Q(0))+up(Q(1,14*(1604+8192)**7))
assert W<Q(1,14*1604**7)
C=p*(2*r-u-2*xu*(cu-c0))
def K(cap):
    g=(G-a*rt(Q(cap)**2*W)+C)/(1-p*cl)
    assert g>0
    return pu/(2*g)
for t,c in [('1.7796685580',828604),('1.7796685552',827745),('1.7796685465',825077)]:
    assert K(c)<Q(t)<=K(c+1)
    print(t,'conditional cap',c,'verified; next integer fails this sufficient gate')
print('All three fixed-target conditional gates reproduced exactly.')
