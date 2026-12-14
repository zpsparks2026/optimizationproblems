#!/usr/bin/env python3
"""Exact finite extraction bridge for the frozen two-hole cap-set certificates.
Uses only the published matrix outputs; does not rerun the walk enumerator.
Run alongside the hash-pinned results.json from self-contained-review.
No eigenvalue approximation, no change of capacity target, no native receipt.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

if not __debug__:
    raise SystemExit('Run with assertions enabled')
source = Path(__file__).with_name('results.json').read_bytes()
assert sha256(source).hexdigest() == '999f03e6523e99d35ca40830e2a2653599897467a90f60a919773ae943048089'
data = json.loads(source)
assert data['dimension'] == 994
Q = int(data['scale_per_macro'])
assert Q == (2**48)**28
assert [r['target'] for r in data['rounds']] == ['2.2296877','2.2296884']
f = F(5573,2500)
delta = F(1,100000)
V = (F(1),F(7477,5000))
W = ((F(1),F(1)),(F(1),F(3,2)))

def mul(m,v):
    a,b,c,d = m
    return (a*v[0]+b*v[1],c*v[0]+d*v[1])

def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def smul(h,v): return tuple(h*x for x in v)
def positive(v): return all(x>0 for x in v)
def floor_at(x,k): return (x*k).__floor__()

def mat(r,key):
    m=tuple(F(int(x),Q) for x in r[key])
    assert len(m)==4 and positive(m)
    return m

def check(r):
    H=(F(r['target'])/f)**994
    h=H*(1+delta)
    L,U,T=(mat(r,k) for k in ('main_lower','tail1_upper','tail2_upper'))
    margins={
        'main_subvector':sub(mul(L,V),smul(h,V)),
        'main_initial':sub(mul(L,(F(1),F(0))),smul(h/2,V)),
        'tail1_supervector':sub(smul(H,W[0]),mul(U,W[0])),
        'tail2_supervector':sub(smul(H,W[1]),mul(T,W[1]))
    }
    assert all(positive(v) for v in margins.values())
    # Perturb the growth factor, initial coefficient, and relevant vectors.
    controls={
        'inflate_main_slack': not positive(sub(mul(L,V),smul(H*F(1001,1000),V))),
        'inflate_initial_coefficient': not positive(sub(mul(L,(F(1),F(0))),smul(h*F(3,5),V))),
        'wrong_main_vector': not positive(sub(mul(L,(F(1),F(1))),smul(h,(F(1),F(1))))),
        'wrong_tail1_vector': not positive(sub(smul(H,(F(1),F(4))),mul(U,(F(1),F(4))))),
        'wrong_tail2_vector': not positive(sub(smul(H,(F(1),F(1))),mul(T,(F(1),F(1)))))
    }
    assert all(controls.values())
    # Display conservative decimal floors as integers, exact signs checked above.
    scale=10**9
    return {'target':r['target'],'positive_coordinate_margins_floor_1e9':{k:[floor_at(x,scale) for x in v] for k,v in margins.items()},'controls':controls}

print(json.dumps({'source_sha256':sha256(source).hexdigest(),'dimension':994,'main_slack':str(delta),'main_subvector':list(map(str,V)),'tail_supervectors':[list(map(str,w)) for w in W],'initial_factor':'1/2','rounds':[check(r) for r in data['rounds']]},indent=2))
