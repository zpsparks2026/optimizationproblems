#!/usr/bin/env python3
"""Bind the actual frozen trace code to the already-proved physical row law.
No walk re-enumeration, inner-price inequalities, or decimal optimization.
Supply the two pinned author scripts in the same directory or on PYTHONPATH.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from itertools import product
import json, alternate_standalone as t, frontier_check as g
assert __debug__
assert sha256(Path(t.__file__).read_bytes()).hexdigest()=='ab5b197715bed54ed58ad65565af1e43a4c905fbb43eadd89638ea6673e17cb0'
assert sha256(Path(g.__file__).read_bytes()).hexdigest()=='a5d5660f23058017eb1e2a09670bb08b38046e567c734e070a5b690a353f55f6'
# Independently specified row geometry, bit tuples in least-significant order.
rows=(209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78)
assert tuple(t.ROWS)==rows and len(set(rows))==27
S=2**48; f=F(5573,2500); tilt=F(100001,100000)
assert (S,f,tilt,138*7+28)==(t.S,t.f,t.tilt,t.DIM)
assert t.Q==S**28==g.Q and g.DIM==994

def bits(r):return tuple((r//(2**k))%2 for k in range(8))
def decode(r,layout):
    b=bits(r);i=b[0];j=1-b[1];h=1-b[4]
    P=3*(i+j)-2;Q=abs(i-j)-2*h*(i+j-1);D=i-j
    ports=(b[layout],1-b[1-layout])
    score=(3*Q,4*P) if layout else (4*P-2*D,3*Q-4*D)
    return (*ports,*score,(1+i,2-i))
# Match the exact port and score convention of the independently checked
# local law, not merely a score histogram or an equivalent weighted total.
for r,layout in product(rows,(0,1)):
    assert decode(r,layout)==t.decode(r,14*layout)
# The old proof had six first-row types, equivalent to the two head thresholds.
types=((0,0,0,0),(0,0,3,1),(0,1,3,0),(1,0,2,1),(1,1,2,0),(1,1,4,1))
threshold=((1,1,1,2,2,2),(2,2,2,1,1,1))
head_checks=0
for r in rows:
    if r==236:continue
    b=bits(r);ty=(b[0],1-b[1],sum(b[k] for k in (2,3,5,6,7)),1-b[4]);j=types.index(ty)
    assert t.decode(r,0)[4]==(threshold[0][j],threshold[1][j]);head_checks+=1
# Independently compute the exact row monomial on retained physical sites.
# Multiply site-by-site, then take one directed integer rounding.
from functools import lru_cache
@lru_cache(None)
def independent_weight(X,Y,marked,ordinary,scalar,up):
    w=F(S)
    for _ in range(marked):w*=X/f**7
    for _ in range(ordinary):w*=(64+Y)/f**7
    w*=F(1 if scalar else 2)/f
    q,r=divmod(w.numerator,w.denominator)
    return q+int(up and r!=0)
def expected_rows(pos,X,Y,s,v,up):
    keep=(2,3,5,6,7);omit=None
    if pos==14:omit=2
    elif pos==27:omit=5
    if omit is not None:keep=tuple(k for k in keep if k!=omit)
    for r in rows:
        b=bits(r)
        if pos==14 and b[2]!=s:continue
        if pos==27 and b[5]!=1-v:continue
        a,z,P,Q,(l,u)=decode(r,int(pos>=14));m=sum(b[k] for k in keep)
        yield (a,z,P,Q,l,u,r==236,independent_weight(X,Y,m,len(keep)-m,b[4],up))
def prices(seed,pars):
    # No inner tests or optimization: only the outer physical monomial inputs.
    z=F(seed);s,v,p,q=(F(k)*F(999999997,10**9) for k in pars)
    return (48+2*(12+44*s)*v)*p,128*q
rounds=[(t.ROUNDS[0][0],t.ROUNDS[0][1],t.ROUNDS[0][2])]+list(g.ROUNDS)
counts=[]
for seed,pars,target in rounds:
    X,Y=prices(seed,pars);checked=0;groups=0
    for u,v,up in ((X,Y,False),(X*tilt**-718,Y*tilt**9,True),(X*tilt**6,Y*tilt**-137,True)):
        for pos,s,d in product(range(28),(0,1),(0,1)):
            got=list(t.rowdata(pos,u,v,s,d,up));want=list(expected_rows(pos,u,v,s,d,up))
            assert got==want,(target,pos,s,d,up);checked+=len(got);groups+=1
    counts.append({'seed':seed,'target':target,'ordered_rows_matched':checked,'groups_matched':groups})
# Adversarial changes to actual input/output interfaces, not new capacity digits.
controls=0
X,Y=prices(rounds[1][0],rounds[1][1]);row=list(expected_rows(14,X,Y,0,0,False))
assert row!=list(expected_rows(14,X,Y,1,0,False));controls+=1
assert list(expected_rows(27,X,Y,0,0,False))!=list(expected_rows(27,X,Y,0,1,False));controls+=1
assert list(expected_rows(0,X,Y,0,0,False))!=list(expected_rows(0,X,Y,0,0,True));controls+=1
assert list(expected_rows(0,X,Y,0,0,False))!=list(expected_rows(0,X,Y,0,0,False))[::-1];controls+=1
print(json.dumps({'scope':'exact binding of real frozen trace source rows to the physical layout and outward rounding; no new spectral or native claim','decode_matches':54,'head_threshold_matches':head_checks,'rounds':counts,'distinct_perturbations':controls},indent=2))
