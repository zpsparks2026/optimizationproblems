#!/usr/bin/env python3
"""Minimal positive repeat multiplier for exact mixed-ray tiling.
This is an integer identity check, not a physical cap checker.
"""
from math import gcd, lcm
from itertools import product
import json
from pathlib import Path
DELTA = 137*718 - 9*6
assert DELTA == 98312

def exact_repeat(a,b,d):
    assert a>=0 and b>=0 and d>=1
    p,q = 718*a-9*b, 137*b-6*a
    assert p>=0 and q>=0
    den=DELTA*d
    rp,rq=den//gcd(den,p),den//gcd(den,q)
    h=lcm(rp,rq)
    k,r1=divmod(h*p,den)
    l,r2=divmod(h*q,den)
    assert r1==r2==0
    assert h*a==d*(137*k+9*l)
    assert h*b==d*(6*k+718*l)
    assert den%h==0 and h>=1
    assert (h*p)%den==0 and (h*q)%den==0
    return h,k,l,rp,rq

cases=0; minimality_checks=0; giant_checks=0; controls=0
# All small cone points and fixed d, including exact boundaries and origin.
for a,b in product(range(41),range(81)):
    if 718*a<9*b or 137*b<6*a: continue
    for d in (1,2,7,17):
        h,k,l,rp,rq=exact_repeat(a,b,d)
        # Every candidate divisible by both rp,rq must be divisible by h.
        # Check a bounded prefix of the divisibility characterization as well.
        for t in range(1,11):
            assert (t%h==0)==((t*(718*a-9*b))%(DELTA*d)==0 and (t*(137*b-6*a))%(DELTA*d)==0)
            minimality_checks+=1
        cases+=1
# Arbitrarily large exact ray and interior counts, no materialized leaves.
for k,l,d in product((0,1,10**17),(0,1,10**23),(1,2048,10**17)):
    a,b=137*k+9*l,6*k+718*l
    h,kk,ll,rp,rq=exact_repeat(a,b,d)
    assert d%h==0
    giant_checks+=1
# Targeted invalid cases are rejected; replacing the minimal multiplier by a
# neighboring integer generally violates divisibility (control at a=b=1).
for a,b,d in ((0,1,1),(1,0,1),(-1,1,1),(1,1,0)):
    try: exact_repeat(a,b,d)
    except AssertionError: controls+=1
    else: raise AssertionError('invalid input passed')
h,k,l,rp,rq=exact_repeat(1,1,7)
assert h>1
assert ((h-1)*(718-9))%(DELTA*7)!=0 or ((h-1)*(137-6))%(DELTA*7)!=0
controls+=1
out=dict(scope='exact integer tiling and minimal repeat multiplier only',delta=DELTA,small_cases=cases,bounded_divisibility_checks=minimality_checks,giant_cases=giant_checks,negative_controls=controls,example_a1_b1_d7=dict(multiplier=h,first_ray_chains=k,second_ray_chains=l))
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
