from fractions import Fraction as F
from math import prod
import json
J=32768; D=1024; eta=1-F(1,2**30); beta=F(4289,10000); A=F(2019,500)
def logs(x):
    z=(x-1)/(x+1); assert 0<=z<=F(1,2)
    s=2*sum(z**(2*i+1)/(2*i+1) for i in range(60))
    return s,s+2*z**121/(121*(1-z*z))
l2,u2=logs(F(2)); l3,u3=logs(F(3)); _,uA=logs(A/3)
assert l3/u2>F(15849,10000)
C=[1,1]
c={(0,1):1,(1,1):1}
for i in range(1,68):
    d={}
    for (b,k),v in c.items():
        for bb in [0,1]:
            kk=k+1 if b==bb else 1
            if kk<=(2 if bb==0 else 3):d[bb,kk]=d.get((bb,kk),0)+v
    c=d
C=sum(c.values()); assert C==24589469950191200
assert uA/l2+A*C/2**69<beta
assert 2**14289<3**10000
kappa=[F(1),2*F(D,D-1),4*F(D,D-1)**2,6*F(D**2,(D-1)*(D-2))]
charges=[F(1),F(1812,1000),F(2449,1000),F(2899,1000)]
for r,t,a in [(2,F(87169,100000),1),(3,F(93265,100000),3),(4,F(96232,100000),6)]:
    Z=sum(t**((2*w-1)**2) for w in range(-a,a+2)); assert 1<Z
    k=0
    while Z>=2:Z/=2;k+=1
    _,lz=logs(Z); _,lt=logs(1/t)
    assert k+(lz+sum(kappa[:r])*lt)/l2<charges[r-1]
slabs=[(F(1),F(5,2)),(F(5,2),F(19,5)),(F(19,5),F(112,25)),(F(112,25),F(1017,200))]
# Original height guards for levels 2,3.
for r,(lo,hi) in enumerate(slabs[:3],1):
    if r>=2: assert (lo-r)*J>=2*r+1
ell_hi=(slabs[-1][1]*(J+1)+6)*F(10000,15849)+1
assert 3*(ell_hi+1)<128*J
# Trim grows by h<=m^(1-theta) but theta>=1/2. Cell-loss ratio decreases for j>=J.
assert 3*D*128*J*2**30<2**(J//2)
assert 2*D<2**(J//2)
# Uniform error/magnitude and monotone gap guards at p>=112/25; theta<=1.
assert (slabs[-1][0]-1)/4>=F(1,2)
for s in range(1,4):
    assert (slabs[-1][0]-s-1)*J> (2**s*D).bit_length()
for s in range(1,3):
    assert (slabs[-1][0]-s-2)*J>(2**(2*s+4)*D).bit_length()
assert (slabs[-1][0]-2)*J>3
margins=[]
for r,(lo,hi) in enumerate(slabs,1):
    Fr=prod(1+2**(s+6)*D**(s+1) for s in range(r-1)); ceil_log=(Fr-1).bit_length()
    for p in sorted({lo,hi}|({F(r+1)} if lo<=r+1<=hi else set())):
        L=J-24 if r==1 else min(r,p-1)*J-r*24-ceil_log-(2*r+1) if r<4 else min(F(4),(3*p+1)/4)*J-4*24-ceil_log-(512*D).bit_length()
        U=beta/eta*charges[r-1]*((p*(J+1)+6)*F(10000,15849)+1)
        assert L>U
        margins.append([r,str(p),(L-U).numerator//(L-U).denominator])
print(json.dumps({'A':str(A),'beta':str(beta),'height_cap':'1017/200','charges':[str(x) for x in charges],'checks':len(margins),'margins':margins,'minimum_margin':min(x[2] for x in margins)},indent=2))
