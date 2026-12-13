#!/usr/bin/env python3
"""Exact rational supplementary checks; not a native or kernel proof."""
from fractions import Fraction as Q
from math import comb
import json

def add(*ps):
    n=max(map(len,ps)); return [sum((p[i] if i<len(p) else 0 for p in ps), Q(0)) for i in range(n)]
def scale(p,c): return [c*x for x in p]
def mul(p,q):
    out=[Q(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): out[i+j]+=a*b
    return out

a0,k,a,b=Q(3,10),Q(1,2),Q(4,5),Q(1,5)
M,K,q=Q(248,25),Q(97,5),Q(13,5)
h0,margin=Q(1,100000),Q(1,100000)
r=Q(8991,10000)
X=[Q(0),Q(1)]
A=[a0,k]; B=[1-a0,-k]; Bh=add(B,[-h0]); Ah=add(A,[h0])
V=add(mul(X,Ah),scale(B,a*M))

def polynomial(K0):
    T=K0*(k/2-margin)
    return add(scale(Bh,T*T),scale(mul(A,mul(V,V)),-1),scale(mul(Bh,mul(mul(X,X),mul(A,Ah))),-1))

P=polynomial(K)
while P[-1]==0: P.pop()
assert len(P)==5
bern=[sum((P[i]*Q(comb(j,i),comb(4,i)) for i in range(j+1)),Q(0)) for j in range(5)]
assert min(bern)>0
assert sum(polynomial(Q(19)))<0 # K=19 fails same envelope at x=1
D1=r*r-a; D2=r*r-b*b; det=D1*D2-a*b**3
assert D1>0 and D2>0 and det>0
assert M*(1-r)-1 > M*margin/50000
assert (Q(899,1000)**2-a)*(Q(899,1000)**2-b*b)-a*b**3<0 # smaller r fails terminal PSD
assert k/50000==h0
# An explicit Riemann lower bound and a beta upper bound.
G1=(Q(3,5)**2-Q(2,5)**2)/2
assert G1==Q(1,10) and 50000*G1>2
assert 2*q**5<4**5
# Positive series: log q + integral_{2/5}^{3/5} atanh(t) dt.
t=(q-1)/(q+1)
beta=sum((2*t**(2*j+1)/Q(2*j+1)+(Q(3,5)**(2*j+2)-Q(2,5)**(2*j+2))/Q((2*j+1)*(2*j+2)) for j in range(12)))
L=Q(10659,10000); U=Q(1393,500)
assert beta>L and U*U>q*q+1
C=K*q*U/L**2
assert C<124
# Independent finite boundary and coefficient identities, exact rational arithmetic.
rows=0
for n in [3,4,7,16,64,100,1000,50000,50001,100003]:
    h=k/n
    for i in sorted(set([2,n-1,n,max(2,n//2),max(2,n//3)])):
        if not 2<=i<=n: continue
        ai=a0+i*h; bi=1-ai; ap=ai-h; ci=bi-h if i<n else 0
        interior=ai*ai+bi*bi+ai*(bi-h)+ap*bi
        assert interior==1-h
        actual=ai*ai+bi*bi+(ai*ci if i<n else 0)+(ap*bi if i>2 else 0)
        assert actual<=1-h
        if n>=50000 and i<n:
            x=Q(i,n); nexta=ai+h
            exact=ai/ci*(x*nexta+a*M*ci)**2
            if i+2<=n: exact+=x*x*ai*nexta*(ci-h)/ci
            envelope=ai/(bi-h0)*(x*(ai+h0)+a*M*bi)**2+x*x*ai*(ai+h0)
            assert exact<=envelope<K*K*(k/2-margin)**2
        rows+=1
print(json.dumps({'bernstein':[str(c) for c in bern], 'terminal_psd_det':str(det), 'terminal_margin':str(M*(1-r)-1), 'beta_lower':str(L), 'coefficient_upper':str(C), 'row_checks':rows, 'negative_controls':2},indent=2))
