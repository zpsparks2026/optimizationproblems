#!/usr/bin/env python3
"""Exact rational supplementary certificate for a variable-slope lift; not native/kernel execution."""
from fractions import Fraction as Q
from math import comb
import json

def add(*ps):
    n=max(map(len,ps)); r=[sum((p[i] if i<len(p) else 0 for p in ps),Q(0)) for i in range(n)]
    while len(r)>1 and not r[-1]:r.pop()
    return r

def scale(p,c):return [c*a for a in p]
def mul(p,q):
    r=[Q(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):r[i+j]+=a*b
    return add(r)
def powp(p,n):
    r=[Q(1)]
    for _ in range(n):r=mul(r,p)
    return r

def value(p,x):return sum(a*x**i for i,a in enumerate(p))
def integrate(p):return sum(a/Q(i+1) for i,a in enumerate(p))
def deriv(p):return [i*p[i] for i in range(1,len(p))]
def bern(p,l,u):
    d=len(p)-1
    c=[sum(p[i]*comb(i,j)*l**(i-j)*(u-l)**j for i in range(j,d+1)) for j in range(d+1)]
    return [sum(c[i]*Q(comb(j,i),comb(d,i)) for i in range(j+1)) for j in range(d+1)]
A=[Q(282,1000),Q(407,1000),Q(18,1000),Q(37,1000)]
B=add([Q(1)],scale(A,-1));a=value(A,1);b=1-a
X=[Q(0),Q(1)]; h0=Q(1,100000); M=Q(197,25); K=Q(352,25); q=Q(23,8);r=Q(873,1000)
S=deriv(A);T=scale(add(scale(S,Q(1,2)),[-2*h0]),K);Bh=add(B,[-h0]);Ah=add(A,[h0]);V=add(mul(X,Ah),scale(B,a*M))
P=add(mul(Bh,mul(T,T)),scale(mul(A,mul(V,V)),-1),scale(mul(Bh,mul(mul(X,X),mul(A,Ah))),-1))
assert value(Bh,1)>0 and value(T,0)>0
assert all(c>=0 for c in S) and value(S,1)<1 and value(deriv(S),1)<1
# All n>=100000, forward and backward difference slopes differ from A'(x) by <=1/n<=h0.
cert=[bern(P,Q(j,16),Q(j+1,16)) for j in range(16)]
assert min(map(min,cert))>0
# Negative control: reducing K to 14 makes the same envelope fail at x=1.
Kbad=Q(14);Tbad=value(T,1)*Kbad/K
assert value(Bh,1)*Tbad**2-value(A,1)*value(V,1)**2-value(Bh,1)*value(A,1)*value(Ah,1)<0
# Terminal spectral bound and positive margin.
d1=r*r-a;d2=r*r-b*b;det=d1*d2-a*b**3
assert d1>0 and d2>0 and det>0
assert M*(1-r)-1>M*h0/100000
# Integral G of atanh(2A-1). The odd-power tail has absolute bound rho^(2J+1)/((2J+1)(1-rho^2)).
t=add(scale(A,2),[-1]);rho=Q(1,2);assert abs(value(t,0))<rho and abs(value(t,1))<rho
J=10;Gpartial=sum(integrate(powp(t,2*j+1))/Q(2*j+1) for j in range(J));tail=rho**(2*J+1)/((2*J+1)*(1-rho*rho));Glo=Gpartial-tail;Ghi=Gpartial+tail
assert Glo>Q(24,10000) and Ghi<Q(25,10000)
# log q lower bound, positive atanh series.
y=(q-1)/(q+1);loglo=sum(2*y**(2*j+1)/Q(2*j+1) for j in range(15));beta_lo=Q(2117,2000);assert loglo+Glo>beta_lo
# beta<log4 from G<=atanh(1/2)=log(3)/2 and q*sqrt(3) <4 is not true. Use actual G<.0025, log(4/q)> (4-q)/4.
assert Ghi<(4-q)/4
sqrt_hi=Q(3044,1000);assert sqrt_hi*sqrt_hi>q*q+1
C=K*q*sqrt_hi/(beta_lo**2);assert C<110
# d2 lower: g monotone, g(1)<1, log d2>=nG-2 >0.
assert 100000*Glo>2
# Independent row controls with exact finite h. No finite matrices substitute for B(H).
rows=0
for n in [100000,100001,200003,999983]:
    for i in sorted({2,3,n//4,n//2,3*n//4,n-2,n-1,n}):
        x=Q(i,n);ai=value(A,x);bi=1-ai;ap=value(A,x-Q(1,n));an=value(A,x+Q(1,n)) if i<n else ai;ci=1-an if i<n else 0
        if i<n:
            hf=an-ai;hb=ai-ap
            assert hf>0 and hb>0 and hf<=h0 and n*hf>=value(S,x)-h0 and n*hb>=value(S,x)-h0
            assert ai*ai+bi*bi+ai*ci+ap*bi==1-ai*hf-bi*hb
            exact=ai/ci*(x*an+a*M*ci)**2
            if i<n-1:exact+=x*x*ai*an*(1-value(A,x+Q(2,n)))/ci
            envelope=ai/(bi-h0)*(x*(ai+h0)+a*M*bi)**2+x*x*ai*(ai+h0)
            assert exact<=envelope<value(T,x)**2
        rows+=1
print(json.dumps({'degree':len(P)-1,'subintervals':len(cert),'bernstein_coefficients':sum(map(len,cert)),'min_bernstein_floor_1e6':int(min(map(min,cert))*10**6),'terminal_psd_det':str(det),'terminal_margin':str(M*(1-r)-1),'G_lower_gt':'24/10000','G_upper_lt':'25/10000','beta_lower':str(beta_lo),'coefficient_upper':str(C),'row_checks':rows,'negative_controls':1},indent=2))
