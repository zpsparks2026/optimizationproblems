#!/usr/bin/env python3
"""Separate inclusion-exclusion counting recurrence; exact rational comparisons."""
import json
from pathlib import Path
import inclusion_exclusion as inc
from frontier_check import ROUNDS, prices, vector, F, f, tilt, Q
assert __debug__
ref=json.loads(Path('results.json').read_text())
assert sum(inc.local_law().values())==1614
out=[]
for i,(seed,pars,target) in enumerate(ROUNDS):
    X,Y,_=prices(seed,pars)
    un=inc.matrix(X,Y,False); f1=inc.matrix(X,Y,True,0); f2=inc.matrix(X,Y,True,1)
    L=[a-b-c for a,b,c in zip(un,f1,f2)]
    U=inc.matrix(X*tilt**-718,Y*tilt**9,True); V=inc.matrix(X*tilt**6,Y*tilt**-137,True)
    direct=list(map(int,ref['rounds'][i]['matrices'][0]))
    assert all(a>b for a,b in zip(direct,L))
    assert [list(map(str,k)) for k in (U,V)]==ref['rounds'][i]['matrices'][1:]
    h=(F(target)/f)**994
    assert inc.relation(L,target)==1 and inc.relation(U,target)==inc.relation(V,target)==-1
    vv=[vector(M,r,low) for M,r,low in ((L,h*F(100001,100000),True),(U,h,False),(V,h,False))]
    out.append(dict(target=target,lower=list(map(str,L)),tail_matrix_entries_identical=8,strict_direct_dominance_entries=4,vector_margin_display=[x[1] for x in vv],vectors=[x[0] for x in vv]))
print(json.dumps(dict(scope='separate exact recurrence with same input prices; no independent human or native verification',local_triple_cases=39366,rounds=out),indent=2))
