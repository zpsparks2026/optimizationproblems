#!/usr/bin/env python3
"""Finite necessary local conditions for the standard rational 2-descent map."""
from math import isqrt, gcd
import json

def factors(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        if n==1:break
    if n>1:out.append(n)
    return out

def squarefree(n):
    a=1
    for p in factors(n):
        e=0
        while n%p==0:n//=p;e+=1
        if e%2:a*=p
    return a

def divisors(n):
    out=[1]
    for p in factors(n):out += [p*d for d in out]
    return sorted(out)

def local(A,B,c,p,e):
    n=p**e;b1,b2,b3=c
    s2={b2*i*i%n for i in range(n)}
    s3={b3*i*i%n for i in range(n)}
    for u in range(n):
        x=b1*u*u
        if (x-A*A)%n in s2 and (x-B*B)%n in s3:return True
    for t in range(0,n,p):
        if (b1-A*A*t*t)%n in s2 and (b1-B*B*t*t)%n in s3:return True
    return False

def point_count(A,B,p):
    assert A*B*(A*A-B*B)%p
    return 1+sum(y*y%p==x*(x-A*A)*(x-B*B)%p for x in range(p) for y in range(p))

out={}
for A,B,good in [(729,512,(5,13)),(1024,729,(7,11)),(3,2,(7,11)),(4,3,(5,11))]:
    D=A*A-B*B;c=[];s3=set(divisors(B*D))
    for b1 in divisors(A*B):
        for b2 in divisors(A*D):
            b3=squarefree(b1*b2)
            if b3 in s3:c += [(b1,b2,b3),(b1,-b2,-b3)]
    initial=len(c);trace=[]
    for p,e in [(2,11),(3,7)]+[(p,2 if p<100 else 1) for p in factors(D)]:
        c=[v for v in c if local(A,B,v,p,e)]
        trace.append([p,e,len(c)])
    torsion_classes={(1,1,1),(1,-1,-1),(1,squarefree(D),squarefree(D)),(1,-squarefree(D),-squarefree(D))}
    assert len(torsion_classes)==4 and torsion_classes.issubset(c)
    counts=[point_count(A,B,p) for p in good]
    assert gcd(*counts)==8
    # Four rational 2-torsion classes have distinct images, so no order 4.
    # Good-prime counts bound torsion by 8; thus torsion is exactly order 4.
    # Rank bound uses standard injective E(Q)/2E(Q) Kummer map, not local-to-global.
    assert len(c) in (4,8,16,32,64,128)
    out[f'{A}/{B}']={'initial':initial,'trace':trace,'survivors':[list(x) for x in c],
       'rank_upper':len(c).bit_length()-3,'good_prime_counts':list(zip(good,counts))}
print(json.dumps(out,sort_keys=True,indent=2))
