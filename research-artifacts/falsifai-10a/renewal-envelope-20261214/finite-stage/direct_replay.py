#!/usr/bin/env python3
# Exact finite one-stage transfer. Category C: physical C4 remains a premise.
from fractions import Fraction as Q
from math import comb,isqrt
from pathlib import Path
import hashlib,json
S=1<<120
raw=Path('SIGNED_HEAD_RESULT.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='f8f401468de57dd9063cddaa1ee5fd7146efb0e98b17be4e6a2a92c10513b8bc'
H=json.loads(raw); I=[(int(l),int(u)) for l,u in H['odd_intervals']]
assert H['scale_bits']==120 and len(I)==802 and all(l<=u for l,u in I)
E=Q(H['global_l1_error'])+Q(2,10**15)+Q(sum(u-l for l,u in I),S)
A=[l for l,u in I]; an=Q(sum(map(abs,A)),S)
s=Q(159,50); p=Q(8183,10**10); a=1-p; r=s*s/(1+s*s); lam=(1+s*s)/2

def atan(x):
    z=sum(((-1)**j*x**(2*j+1)/(2*j+1) for j in range(64)),Q(0)); return z,z+x**129/129

def asin(x):
    z=sum((Q(comb(2*j,j),4**j*(2*j+1))*x**(2*j+1) for j in range(192)),Q(0)); return z,z+Q(comb(384,192),4**192*385)*x**385/(1-x*x)

def floor(x):return x.numerator*S//x.denominator

def up(x):return Q(-floor(-x),S)

def sqrt_up(x):return Q(isqrt(x.numerator*S*S//x.denominator)+1,S)

l,u=atan(Q(1,5));v,w=atan(Q(1,239));pl,pu=16*l-4*w,16*u-4*v
l,u=atan(1/s);b0,b1=2*l/pu,2*u/pl;l,u=asin(r)
c0=b0*b0;cu=2*u/pl+2*b1-1
assert 0<c0<cu<1
C=[floor(c0)];L=[floor(r)];v=Q(0);q=Q(1);ratio=Q(1,2);power=r
for j in range(1,802):
    v=r*v+q;q*=Q(2*j-1,2*j);power*=r*r
    C.append(floor(s*s*ratio*v*v/(pu*pu*lam*lam)))
    L.append(floor(q*power/(2*j+1)))
    ratio*=Q((2*j)**2,(2*j+1)*(2*j+2))
assert min(C+L)>=0
remC=cu-Q(sum(C),S);remL=u-Q(sum(L),S)
assert remC>=0 and remL>=0
# Exact packed convolution: separate signs, then centered decode.
B=1<<256;mask=B-1
assert sum(C)*sum(map(abs,A))<B//2
pack=lambda x:int.from_bytes(b''.join(int(t).to_bytes(32,'little') for t in x),'little')
z=pack(C)*(pack([max(t,0) for t in A])-pack([max(-t,0) for t in A])); CH=[]
for _ in range(len(C)+len(A)-1):
    t=z&mask;t=t-B if t>=B//2 else t;CH.append(t);z=(z-t)//B
assert z==0
# Independent exact schoolbook comparator (small head, not physical pairs).
ref=[0]*len(CH)
for j,c in enumerate(C):
    for k,h in enumerate(A):ref[j+k]+=c*h
assert ref==CH
R=[p*Q(t,S*S)+(a*Q(A[k],S) if k<len(A) else 0)+(p*Q(L[k],S) if k<len(L) else 0) for k,t in enumerate(CH)]
W=R[0]-sum(map(abs,R[1:]));op=a+p*cu;base=W-p*(remC*an+remL)-op*E
weight=sum((up(Q(1,k**8)) for k in range(1605,1605+8192,2)),Q(0))+up(Q(1,14*(1604+8192)**7))
def K(cap):
    g=base-op*sqrt_up(Q(cap)**2*weight);assert g>0;return pu/(2*g)
for t,c in [('1.7796685580',828607),('1.7796685552',827748),('1.7796685465',825080)]:
    assert K(c)<Q(t)<=K(c+1)
    print(t,'conditional direct one-stage cap',c,'verified; next integer fails sufficient gate')
print('All',len(CH),'coefficients agree in packed and schoolbook convolution;',len(C)*len(A),'exact schoolbook products.')
