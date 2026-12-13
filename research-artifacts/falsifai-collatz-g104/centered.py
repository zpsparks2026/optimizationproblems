#!/usr/bin/env python3
"""Exact finite controls for necessary centered-width squareclass restrictions."""
from math import gcd,isqrt
import json

def vp(n,p):
    if not n: return 10**9
    r=0
    while n%p==0:n//=p;r+=1
    return r

def check(a,b,d,p,e):
    N=p**e
    squares={d*x*x%N for x in range(N)}
    E=next(x for x in (a,b) if x%p==0)
    count=0
    # All primitive projective pairs: t unit => t=1; otherwise s=1.
    for s,t in [(s,1) for s in range(N)]+[(1,t) for t in range(0,N,p)]:
        if (a*a*t*t-s*s)%N in squares and (b*b*t*t-s*s)%N in squares:
            if p==2:
                assert d%8 in (1,7)
                if d%8==1: assert vp(s,p)>=min(vp(E,p),(e-1)//2) and t%2
                else: assert s%2
            else:
                if d%3==1: assert vp(s,p)>=min(vp(E,p),(e+1)//2) and t%3
                else: assert d%3==2 and s%3
            count+=1
    return count

out={}
for a,b in [(729,512),(1024,729),(4,3)]:
    D=a*a-b*b
    factors=[];q=D
    for p in range(2,isqrt(D)+1):
        if q%p==0:
            factors.append(p);q//=p;assert q%p
    if q>1:factors.append(q)
    ds=[1]
    for p in factors:ds += [d*p for d in ds]
    ds.sort();assert ds[-1]==D
    c2={d:check(a,b,d,2,14) for d in ds}
    c3={d:check(a,b,d,3,9) for d in ds}
    # At finite precision e, a high valuation can be masked by zero residue.
    # These are regression controls only; exact valuation proof gives full power.
    out[f'{a}/{b}']={'D':D,'prime_factors':factors,'all_squareclasses':ds,'mod8_survivors':[d for d in ds if d%8 in (1,7)],'finite_mod2_14_survivors':[d for d in ds if c2[d]],'finite_mod3_9_survivors':[d for d in ds if c3[d]],'accepted_projective_residues_2':sum(c2.values()),'accepted_projective_residues_3':sum(c3.values())}
print(json.dumps(out,sort_keys=True,indent=2))
