#!/usr/bin/env python3
"""Independent joint pricing checker; uses previous exact sharp_price.py definitions.
Proof applies to arbitrary nonnegative real weights; tests rational specializations.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
from pathlib import Path
import json
from sharp_price import TH,CAPS,BMAX,K,bound,total,expanded_row,gram,valid,rational_atoms
D=[1-F(t,200) for t in TH];terms=list(product(range(len(TH)),range(len(CAPS))))
M=F(13,100); L=7396-1720*M-115210*M-80*BMAX
rho=max(0,-L)/30000
assert 0<rho<F(3,10) and 2*rho<1
# Exact formula: nonnegative weighted sum of localizer rows is priced by one of the threshold endpoints.
def price(w):
    assert len(w)==len(terms) and min(w)>=0
    candidates=[sum(w[k]*bound(d,CAPS[b]) for k,(i,b) in enumerate(terms) if d<=D[i]) for d in D]
    return max(candidates),candidates
# A second formula independently evaluates the exact equality family by algebraic p²=q²=d*s.
def family(d,b):
    s=(115210-4100*d)/164000; p2=d*s; c=s-1
    V=100*d**3-1720*d*d+7396*d+2*(2050*d-16605)*p2+82000*c*p2-80*b*d
    return -F(301,200)*d*(2-d)**2*V
for d,b in product(D,CAPS):assert family(d,b)==bound(d,b)
rng=Random(291216)
weights=[]
for k in range(21):weights.append([int(j==k) for j in range(21)])
weights += [[0]*21,[1]*21,[1 if i in (0,1,2) else 0 for i,b in terms]]
for _ in range(48):weights.append([rng.randrange(0,10) if rng.randrange(3) else 0 for k in terms])
# Precompute exact row values at all physical rational atoms.
rows=rational_atoms();values=[]
for z in rows:
    assert valid(z);g=[[F(x,1000) for x in r] for r in gram(z)]
    values.append([total(g,CAPS[b],TH[i],expanded_row) for i,b in terms])
checks=0;improved=0;results=[]
for w in weights:
    q,c=price(w);sep=sum(w[k]*bound(D[i],CAPS[b]) for k,(i,b) in enumerate(terms));assert q<=sep
    if q<sep:improved+=1
    assert q==max(sum(w[k]*family(d,CAPS[b]) for k,(i,b) in enumerate(terms) if d<=D[i]) for d in D)
    for vals in values:
        assert sum(a*v for a,v in zip(w,vals))<=q;checks+=1
    results.append(dict(weights=w,price=str(q),separate=str(sep),ratio=float(q/sep) if sep else None,winning_thresholds=[TH[i] for i,x in enumerate(c) if x==q]))
# Negative weights are deliberately outside theorem. A narrow negative row can reward a double pair; reject inputs.
try:price([-1]+[0]*20)
except AssertionError:pass
else:raise AssertionError('negative weight not rejected')
# Strict gain example: only cap4, thresholds174 and180, normalized raw coefficients unit weights.
w=[int(b==0 and i in (0,1)) for i,b in terms];q,c=price(w);sep=sum(w[k]*bound(D[i],CAPS[b]) for k,(i,b) in enumerate(terms));assert q<sep
out=dict(scope='sharp joint localizer-family continuum price only; no unrestricted bound',atoms=len(rows),weight_vectors=len(weights),exact_weighted_atom_checks=checks,strict_gain_vectors=improved,negative_weight_control='rejected',rho=str(rho),double_pair_ratio_bound=str(2*rho),example={'weights':w,'joint':str(q),'separate':str(sep),'ratio':float(q/sep),'gain_percent':float(100*(1-q/sep)),'winning_thresholds':[TH[i] for i,x in enumerate(c) if x==q]},results=results)
Path(__file__).with_name('joint_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='results'},indent=2))
