#!/usr/bin/env python3
"""Same-actor exact controls of G104; not native or independent certification."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json, random

def val(a,p=3):
    a=F(a)
    if not a: return None
    n,d=abs(a.numerator),a.denominator; e=0
    while n%p==0: n//=p;e+=1
    while d%p==0: d//=p;e-=1
    return e

def ps(nodes,j):
    return sum((x**j for x in nodes[:2]),F(0))-sum((x**j for x in nodes[2:]),F(0))

def sq(x):
    x=F(x)
    return x>=0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator

rng=random.Random(104)
counts={k:0 for k in ('moment_identities','negative_V_valuation','integral_V_valuation','degenerate_V','sum_two_squares','centered_controls','centered_positive_control')}
for _ in range(16000):
    a=[F(rng.randint(-100,100),rng.randint(1,40)) for _ in range(4)]
    d=ps(a,1)
    if not d: continue
    t=-ps(a,2)/(2*d); a=[x+t for x in a]
    assert ps(a,2)==0
    z=sum(a)/2; V=4*ps(a,3)/d; M=ps(a,4)/d
    u=(a[0]-a[1])/2; v=(a[2]-a[3])/2
    assert M==z*(V-d*d)/3
    assert 144*ps(a,5)/d==5*V*V+5*V*d*d-d**4+60*z*z*(V-d*d)
    assert u*u==(V-d*d)/12+(z-d/2)**2/4
    assert v*v==(V-d*d)/12+(z+d/2)**2/4
    counts['moment_identities']+=5

# No requirement that M itself exists: compute its forced square, then check
# that the 3-adic certificates reject every candidate, including degeneracies.
for d in (F(3), F(9,2), F(27,7),F(729,512),F(729,1024),F(3,2),F(81,125),F(243,128)):
    assert val(d)>0
    x=d*d
    Vset={F(n,q) for n in range(-150,151) for q in range(1,100)}|{x,F(1),(x+1)/5}
    for V in Vset:
        M2=(x+1-5*V)*(V-x)*(V-1)/540
        t=val(V)
        if t is not None and t<0:
            assert val(M2)==3*t-3
            z2=9*M2/(V-1)**2
            avg=(V-1)/12+z2/4+F(1,16)
            assert avg==(15*V*V+(6*x-24)*V+5-x*(x+1))/(240*(V-1))
            assert val(avg)==t
            assert val(M2)%2 or val(avg)%2
            counts['negative_V_valuation']+=1
        else:
            # Select d with V-d^2 a 3-adic unit.
            D=d if val(V-x)==0 else F(1)
            assert val(V-D*D)==0
            if M2 and val(M2)%2:
                counts['integral_V_valuation']+=1
                continue
            z2=9*M2/(V-D*D)**2
            assert not z2 or val(z2)>=0
            avg=(V-D*D)/12+z2/4+D*D/16
            assert val(avg)==-1
            counts['integral_V_valuation']+=1
            if not M2: counts['degenerate_V']+=1

for _ in range(20000):
    a,b=(F(rng.randint(-1000,1000),rng.randint(1,1000)) for _ in range(2))
    if a or b:
        assert val((a*a+b*b)/2)==2*min(val(c) for c in (a,b) if c)
        counts['sum_two_squares']+=1

# p1=0: positive and negative node pairs share a center. Test p2,p3,p4,p5
# and the centered product identity, with independent power sums.
for _ in range(4000):
    c,u,v=(F(rng.randint(-50,50),rng.randint(1,20)) for _ in range(3))
    a=[c+u,c-u,c+v,c-v]
    p2=ps(a,2)
    assert ps(a,1)==0
    assert ps(a,3)==3*c*p2
    assert ps(a,4)==(6*c*c+u*u+v*v)*p2
    assert ps(a,5)==(10*c**3+5*c*(u*u+v*v))*p2
    counts['centered_controls']+=4

# Known positive control for centered-product case, ratio 4/3, from G102.
eta=F(4,3); X=F(3,4)
z=(X*X-eta*eta)/(X*X*(X*X-1))
assert sq(z)
c=F(isqrt(z.numerator),isqrt(z.denominator)); d=F(1)
a=X*c; b=eta*d/X
assert a*b==eta*c*d and a*a+b*b==c*c+d*d
assert a*b*c*d>0
# Since eta has both v2 and v3 nonzero, within each pair one width has
# strictly larger valuation; at p=2 both valuation gaps exceed one.
for p in (2,3):
    vals=[val(q,p) for q in (a,b,c,d)]
    assert min(vals[:2])==min(vals[2:])
    assert vals[0]!=vals[1] and vals[2]!=vals[3]
    if p==2: assert abs(vals[0]-vals[1])>=2 and abs(vals[2]-vals[3])>=2
counts['centered_positive_control']+=1
print(json.dumps(counts,sort_keys=True,indent=2))
