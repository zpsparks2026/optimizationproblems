#!/usr/bin/env python3
"""Exact local ten-deletion extension of frozen mask 67; uses pinned verifier."""
import verify_final_mask as v
from itertools import permutations, product
import json, time, hashlib, sys
BASE=set(v.D);R=set(v.ROOTS);AUT=[]
for p in permutations(range(5)):
    for s in product((-1,1),repeat=5):
        if {tuple(s[i]*r[p[i]] for i in range(5)) for r in BASE}==BASE:AUT.append((p,s))
assert len(AUT)==8
remain=R-BASE; ORBITS=[]
while remain:
    r=min(remain);orbit={tuple(s[i]*r[p[i]] for i in range(5)) for p,s in AUT}
    assert orbit<=remain
    ORBITS.append((r,len(orbit)));remain-=orbit
assert sum(n for r,n in ORBITS)==31

def partition_all(cell):
    # Same six regions as prior verifier, plus entire closed complement.
    # This is a complete cover regardless of the deletion mask.
    regions=[]
    for i in range(7):
        if i<4:
            cs=[(v.E[0],1),(v.E[4],1),(v.neg(v.CAPS[i]),-2)]
            cs.extend((tuple(x-y for x,y in zip(v.CAPS[j],v.CAPS[i])),0) for j in range(4) if i!=j)
        elif i==4:cs=[(v.neg(v.E[0]),-1)]
        elif i==5:cs=[(v.neg(v.E[4]),-1),(v.E[0],1)]
        else:cs=[(v.E[0],1),(v.E[4],1)]+[(c,2) for c in v.CAPS]
        p=cell
        for c in cs:p=v.clip(p,c)
        p=v.tighten(p)
        if p:regions.append((i,p))
    return regions

def run(index):
    r,size=ORBITS[index];v.D=tuple(sorted(BASE|{r}));v.ROWS=tuple((z,1) for z in v.ROOTS if z not in v.D)
    assert len(v.ROWS)==30
    v.stats.update({k:0 for k in v.stats});v.rank4.cache_clear()
    t=time.monotonic();root=v.initial();cells=partition_all(root);hist=[];attempts=[]
    for it in range(8):
        cells=[z for c in cells for z in v.split(c,it>4)]
        bad=sum(not v.maxdist_lt2(z[0],z[0]) for _,z in cells)
        hist.append([it,len(cells),bad]);print('orbit',index,'iteration',it,'cells',len(cells),'bad',bad,'seconds',round(time.monotonic()-t,1),flush=True)
        if bad or it<7:continue
        if len(cells)>2000:break
        adj=v.graph(cells);result,search=v.no_clique(adj,13)
        edges=sum(a.bit_count() for a in adj)//2
        attempts.append({'iteration':it,'vertices':len(cells),'edges':edges,'no_K13':result,'search':search,'sha256':hashlib.sha256(json.dumps(adj,separators=(',',':')).encode()).hexdigest()})
        print('orbit',index,'graph result',attempts[-1],flush=True)
        if result:
            r2,c2=v.independent_no_clique(adj,13);assert r2;attempts[-1]['independent_calls']=c2
            break
    return {'index':index,'extra_root':r,'orbit_size':size,'initial_vertices':len(root[0]),'history':hist,'attempts':attempts,'closed':bool(attempts and attempts[-1]['no_K13']),'stats':dict(v.stats)}

if __name__=='__main__':
    indices=list(map(int,sys.argv[1:])) or list(range(len(ORBITS)))
    for index in indices:
        result=run(index)
        with open(f'extension_{index}.json','w') as f:json.dump(result,f,indent=2);f.write('\n')
        print('terminal orbit',index,result['closed'],flush=True)
