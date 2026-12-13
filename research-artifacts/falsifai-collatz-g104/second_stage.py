#!/usr/bin/env python3
"""Exact primitive charts for the second factorization and isogenous curve."""
from math import isqrt
import json
A,B,d,a=1024,729,295,1753

def charts(N,P):
    yield from ((p,1) for p in range(N))
    yield from ((1,q) for q in range(0,N,P))

def count(l,lp,N,P):
    S={x*x%N for x in range(N)}; W={}
    for w in range(N): W.setdefault(w*w%N,[]).append(w)
    s0={l*x%N for x in S};s1={l*a*x%N for x in S}
    if lp:
        s2={lp*a*x%N for x in S};s3={lp*x%N for x in S}
    hits=0
    for p,q in charts(N,P):
        if d%P==0 and (p%P==0)!=(l%P==0):continue
        cb=2*B*p*q;ca=2*A*p*q
        z=(a*(p*p+d*q*q)**2+cb*cb)%N
        for w in W.get(z,[]):
            if (w-cb)%N not in s0 or (w+cb)%N not in s1:continue
            if lp and ((w-ca)%N not in s2 or (w+ca)%N not in s3):continue
            hits+=1
    return hits

first={str(l):count(l,0,128,2) for l in (1,5,59,295)}
assert first=={'1':0,'5':352,'59':352,'295':0}
second={f'{l},{lp}':count(l,lp,125,5) for l in (5,59) for lp in (l,2*l)}
assert second=={'5,5':0,'5,10':50,'59,59':0,'59,118':50}

# Exact local necessary classes on the 2-isogenous curve
# Y^2=X(X+a^2)(X+d^2), with coefficient signs reversed.
def factors(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        if n==1:break
    if n>1:out.append(n)
    return out

def divs(n):
    out=[1]
    for p in factors(n):out += [p*x for x in out]
    return out

def sf(n):
    r=1
    for p in factors(n):
        e=0
        while n%p==0:n//=p;e+=1
        if e%2:r*=p
    return r

def local(c,P,e):
    N=P**e;b1,b2,b3=c
    S2={b2*x*x%N for x in range(N)};S3={b3*x*x%N for x in range(N)}
    return any((b1*u*u+a*a*t*t)%N in S2 and (b1*u*u+d*d*t*t)%N in S3 for u,t in charts(N,P))
D=a*a-d*d;cs=[];s3=set(divs(d*D))
for b1 in divs(a*d):
    for b2 in divs(a*D):
        b3=sf(b1*b2)
        if b3 in s3:cs += [(b1,b2,b3),(-b1,b2,-b3)]
trace=[len(cs)]
for P,e in [(2,11),(3,7),(5,3),(59,2),(1753,1)]:
    cs=[c for c in cs if local(c,P,e)];trace.append(len(cs))
assert trace==[64,24,16,8,8,8] and (-d,1,-d) in cs
assert (1,1,1) in cs and (-1,1,-1) in cs
print(json.dumps({'mod128':first,'joint_mod125':second,'isogenous_trace':trace,'isogenous_survivors':sorted(cs)},indent=2,sort_keys=True))
