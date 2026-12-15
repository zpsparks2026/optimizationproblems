#!/usr/bin/env python3
"""Exact local synchronization certificate via pair completion, no foreign code.
The input is the 27 published row masks (bit 0 least significant).
Reconstruct from catalogue Lin2026 entry, not a third-party executable.
"""
from collections import defaultdict
from itertools import combinations_with_replacement
import json
import sys

RANK=(1,2,0,1)
BLOCK=236

def bit(r,k): return (r>>k)&1

def ports(r,layout): return bit(r,layout),1-bit(r,1-layout)

def scores(r,layout):
    i,j=ports(r,0)
    p=3*(i+j)-2
    q=abs(i-j)-2*(1-bit(r,4))*(i+j-1)
    d=i-j
    return (3*q,4*p) if layout else (4*p-2*d,3*q-4*d)

def completion(rows):
    """For each ordered pair u,v, third real mask must be
    (u&v)|s where s ranges over submasks of (~(u|v))&63.
    Each real mask may have multiple possible port assignments.
    """
    bymask=defaultdict(list)
    for r in rows: bymask[r>>2].append(r)
    triples=set()
    for a,b in combinations_with_replacement(sorted(rows),2):
        u,v=a>>2,b>>2
        fixed=u&v; free=63^(u|v)
        sub=free
        while True:
            for c in bymask.get(fixed|sub,[]):
                if b<=c: triples.add((a,b,c))
            if sub==0: break
            sub=(sub-1)&free
    return sorted(triples)

def signature(rows, triples):
    ans={}
    for layout in (0,1):
        cells={}
        for t in triples:
            a,b=map(sum,zip(*(ports(r,layout) for r in t)))
            k=f'{a}->{b}'
            cell=cells.setdefault(k,dict(multisets=0,ordered=0,nonidentical=0,blocker=0,max_S1=None,max_S2=None,examples={}))
            cell['multisets']+=1
            cell['ordered']+=1 if t[0]==t[2] else 3 if t[0]==t[1] or t[1]==t[2] else 6
            cell['nonidentical']+=int(t[0]!=t[2]);cell['blocker']+=int(BLOCK in t)
            for j in (0,1):
                s=sum(scores(r,layout)[j] for r in t); name=f'max_S{j+1}'
                if cell[name] is None or s>cell[name]:
                    cell[name]=s;cell['examples'][name]=list(t)
        ans[str(layout)]={k:cells[k] for k in sorted(cells)}
    return ans

def validate(sigs):
    for cells in sigs.values():
        for k,c in cells.items():
            a,b=map(int,k.split('->'))
            if RANK[a]>RANK[b]: return False
            if RANK[a]==RANK[b]:
                if a in (0,3):
                    if c['nonidentical']:return False
                elif a!=b or c['blocker'] or c[f'max_S{a}']>0:return False
    return True

def main():
    rows=list(map(int,sys.stdin.read().split()))
    assert len(rows)==len(set(rows))==27 and all(0<=r<256 for r in rows)
    assert BLOCK in rows
    triples=completion(rows)
    # Independently compare set equality using the direct Boolean condition,
    # not just equality of counts or total score extrema.
    brute=[t for t in combinations_with_replacement(sorted(rows),3)
           if all(sum(bit(r,k) for r in t)!=2 for k in range(2,8))]
    assert triples==brute
    sig=signature(rows,triples)
    assert validate(sig)
    # Source mutation: alter a real label while keeping its ports; establish
    # that the certificate is sensitive to actual row values.
    mutations=[]
    for i,r in enumerate(rows):
        for b in range(2,8):
            q=r^(1<<b)
            if q in rows:continue
            m=rows.copy();m[i]=q
            ok=validate(signature(m,completion(m)))
            mutations.append((r,q,ok))
    assert any(not ok for _,_,ok in mutations)
    print(json.dumps(dict(source_rows=len(rows),distinct_real_masks=len(set(r>>2 for r in rows)),
        unordered_pairs=len(rows)*(len(rows)+1)//2,compatible_multisets=len(triples),
        ordered_layouts_total=sum(c['ordered'] for d in sig.values() for c in d.values()),
        signature_cells=sum(map(len,sig.values())),signatures=sig,
        one_bit_mutations=len(mutations),rejected_mutations=sum(not ok for _,_,ok in mutations),
        first_rejected=next([r,q] for r,q,ok in mutations if not ok),
        caution='Mutations passing the local law are not invalidated by this certificate; it is not a uniqueness claim.'),indent=2,sort_keys=True))
if __name__=='__main__': main()
