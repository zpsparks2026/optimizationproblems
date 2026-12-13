from fractions import Fraction as F
from math import isqrt
from array import array
import hashlib, json
Q=2**100
K=3000000
A,B,D=1024,729,-191
N=16*3*(A*A-B*B)
assert N==24822480 and D%8==1 and D%4==1
assert all(191%p for p in range(2,isqrt(191)+1))
for p in (3,5,59,1753): assert pow(D%p,(p-1)//2,p)==1
assert all(all(p%j for j in range(2,isqrt(p)+1)) for p in (3,5,59,1753))
Nt=N*D*D

def atan_bounds(d,k):
    s=sum((F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(k)),F(0))
    t=F((-1)**k,(2*k+1)*d**(2*k+1));return min(s,s+t),max(s,s+t)
p0,p1=atan_bounds(5,40);q0,q1=atan_bounds(239,12)
pi0,pi1=16*p0-4*q1,16*p1-4*q0
sqrtlo=isqrt(Nt*Q*Q);sqrthi=sqrtlo+1
c0,c1=2*pi0*Q/sqrthi,2*pi1*Q/sqrtlo
assert F(6,10**6)<c0<c1<F(7,10**6)

def exp_neg_bounds(x,k=12):
    assert 0<x<1
    s=sum(((-x)**j/F(__import__('math').factorial(j)) for j in range(k)),F(0))
    t=(-x)**k/F(__import__('math').factorial(k));return min(s,s+t),max(s,s+t)
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
zlo=floor(exp_neg_bounds(c1)[0]*Q);zhi=ceil(exp_neg_bounds(c0)[1]*Q)
assert 0<zlo<=zhi<Q
chi=[0]+[1 if pow(i,95,191)==1 else -1 for i in range(1,191)]
assert all(chi[p%191]==1 for p in (2,3,5,59,1753))
raw=open('coeff.bin','rb').read();a=array('i');a.frombytes(raw);assert len(a)==K+1 and a[1]==1
# Direct literal counts and prime-power / multiplicative binding for a disjoint control range.
for p in range(7,500):
    if any(p%j==0 for j in range(2,isqrt(p)+1)) or p in (59,):continue
    count=1
    for x in range(p):
        t=x*(x-A*A)*(x-B*B)%p;count+=1 if t==0 else 2 if pow(t,(p-1)//2,p)==1 else 0
    assert a[p]==p+1-count
l=u=Q;slo=shi=0
for n in range(1,K+1):
    l=l*zlo//Q;u=-(-u*zhi//Q)
    b=2*a[n]*chi[n%191]
    assert abs(a[n])<=n
    if b>=0: slo+=b*l//n;shi+=-(-b*u//n)
    else: slo+=b*u//n;shi+=-(-b*l//n)
# |a_n|<=n, absolute tail <=2 z^(K+1)/(1-z)
tail=-(-(2*u*zhi)//(Q-zhi))
slo-=tail;shi+=tail
assert slo<=shi
out={'D':D,'N':N,'twist_conductor':Nt,'K':K,'Q':str(Q),'z_lo':str(zlo),'z_hi':str(zhi),'tail_scaled':str(tail),'L_lo':str(slo),'L_hi':str(shi),'L_display':[float(F(slo,Q)),float(F(shi,Q))],'coefficient_sha256':hashlib.sha256(raw).hexdigest()}
print(json.dumps(out,indent=2));open('twist_enclosure.json','w').write(json.dumps(out,indent=2)+'\n')
