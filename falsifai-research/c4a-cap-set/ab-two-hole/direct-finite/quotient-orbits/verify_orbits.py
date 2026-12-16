#!/usr/bin/env python3
"""Exact profile-preserving compression of the actual binary quotient graph.
Input: original pinned FlagTable.lean, not bundled. No external dependencies.
"""
import hashlib, itertools, json, re, sys
from collections import Counter
from pathlib import Path
from functools import lru_cache

SHA='735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52'
BLOB='57f231d7846da6195f0bce23b5779efb80757313'
WIDTHS=(1,2,2,1,1); START=(0,1,3,5,6); RAD=(1,2,10,50,100); BASE=(0,1,4,7,8)
LOCAL={1:((0,),(0,1)),2:((0,),(0,1),(0,2),(0,3),(0,1,2,3))}
DIM=(0,1,1,1,2)

def require(q,msg):
    if not q: raise ValueError(msg)

def span(vs):
    s={0}
    for v in vs: s |= {x^v for x in s}
    return tuple(sorted(s))

def digits(p): return tuple((p//r)%len(LOCAL[w]) for r,w in zip(RAD,WIDTHS))

def split(p):
    return tuple(sorted(sum(x<<s for x,s in zip(xs,START)) for xs in itertools.product(*(LOCAL[w][d] for w,d in zip(WIDTHS,digits(p))))))

@lru_cache(None)
def profile(H):
    return sum(r*LOCAL[w].index(tuple(sorted({(x>>s)&((1<<w)-1) for x in H if x&((1<<s)-1)==0}))) for w,s,r in zip(WIDTHS,START,RAD))

def load_edges(raw):
    require(hashlib.sha256(raw).hexdigest()==SHA,'source SHA256 mismatch')
    require(hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==BLOB,'source git blob mismatch')
    masks=list(map(int,re.findall(r'\d+',re.search(r'def outgoing\s*:\s*Array ℕ\s*:=\s*#\[([\s\S]*?)\]',raw.decode()).group(1))))
    require(len(masks)==200,'source mask length')
    edges=[]
    for p,mask in enumerate(masks):
        ds=digits(p); row=set(); used=0; blocks=set()
        for i,(d,w) in enumerate(zip(ds,WIDTHS)):
            low=set(LOCAL[w][d])
            for j,vals in enumerate(LOCAL[w]):
                if len(vals)!=2*len(low) or not low.issubset(vals): continue
                bit=BASE[i]+(j-1 if d==0 else 0)
                if mask>>bit&1:
                    row.add(p+(j-d)*RAD[i]);used|=1<<bit;blocks.add(i)
        require(used==mask and len(row)<=2 and len(blocks)<=1,'invalid source row')
        edges.append(row)
    require(sum(map(len,edges))==114,'selected edge count')
    return edges

def image(T,x):
    y=0
    for i in range(7):
        if x>>i&1:y^=T[i]
    return y

def rrefs(rank):
    for pivots in itertools.combinations(range(7),rank):
        free=[(j,k) for j,p in enumerate(pivots) for k in range(p+1,7) if k not in pivots]
        for assignment in range(1<<len(free)):
            rows=[1<<p for p in pivots]
            for i,(j,k) in enumerate(free):
                if assignment>>i&1:rows[j]|=1<<k
            yield pivots,rows

def orbit_weight(p):
    ds=[DIM[d] for d in digits(p)]
    return 1<<sum(ds[i]*(WIDTHS[j]-ds[j]) for i in range(5) for j in range(i+1,5))

def orbit_map(pivots,rows):
    T=[1<<i for i in range(7)]; pieces=[]
    for i,r in zip(pivots,rows):
        s,w=next((s,w) for s,w in zip(START,WIDTHS) if s<=i<s+w)
        piece=r&(((1<<w)-1)<<s)
        pieces.append(piece);T[i]^=r^piece
    return T,span(pieces)

def quotient_graph(H,edges,all_extensions=False):
    # Use the least member of each actual coset as representative.
    reps=[x for x in range(1,128) if x==min(x^h for h in H)]
    require(len(reps)==128//len(H)-1,'quotient coverage')
    lowers=[profile(span((*H,x))) for x in reps]
    adj=[set() for _ in reps]; pairs=0
    for i,j in itertools.combinations(range(len(reps)),2):
        pairs+=1;up=profile(span((*H,reps[i],reps[j])))
        if all_extensions or up in edges[lowers[i]]:adj[i].add(j)
        if all_extensions or up in edges[lowers[j]]:adj[j].add(i)
    arcs=sum(map(len,adj)); bad=None
    for i,js in enumerate(adj):
        for j in js:
            for k in adj[j]:
                if i in adj[k]:bad=[reps[i],reps[j],reps[k]];break
            if bad:break
        if bad:break
    return pairs,arcs,bad

def main(raw):
    edges=load_edges(raw); report=[]; all_counts=Counter(); profile_mutation=None
    for rank in range(3):
        actual=Counter(); seen=set(); checks=0
        for pivots,rows in rrefs(rank):
            H=span(rows); require(H not in seen,'duplicate RREF');seen.add(H)
            p=profile(H); actual[p]+=1
            T,H0=orbit_map(pivots,rows)
            require(H0==split(p),'split representative mismatch')
            require(all((col&((1<<next(s+w for s,w in zip(START,WIDTHS) if s<=i<s+w))-1))==1<<i for i,col in enumerate(T)),'not block-unitriangular')
            require(len({image(T,x) for x in range(128)})==128,'map not bijective')
            require(tuple(sorted(image(T,x) for x in H0))==H,'map does not send H0 to H')
            # All seven coordinates of each basis image are checked above; local profile
            # invariance for every subspace follows from the proved triangular lemma.
            checks+=1
        pcounts={p:orbit_weight(p) for p in range(200) if sum(DIM[d] for d in digits(p))==rank}
        require(actual==pcounts,'orbit cardinality formula mismatch')
        pairs=arcs=wpairs=warcs=0
        for p,multiplicity in sorted(pcounts.items()):
            H0=split(p);require(profile(H0)==p,'canonical representative profile')
            n,a,bad=quotient_graph(H0,edges);require(bad is None,f'actual triangle {p} {bad}')
            pairs+=n;arcs+=a;wpairs+=n*multiplicity;warcs+=a*multiplicity
        report.append(dict(rank=rank,actual_subspaces=len(seen),canonical_orbits=len(pcounts),explicit_map_checks=checks,representative_pairs=pairs,representative_arcs=arcs,reconstructed_pairs=wpairs,reconstructed_arcs=warcs,triangles=0))
    require([r['actual_subspaces'] for r in report]==[1,127,2667],'Gaussian count mismatch')
    require(sum(r['reconstructed_pairs'] for r in report)==1496187,'prior full pair count mismatch')
    require(sum(r['reconstructed_arcs'] for r in report)==1082572,'prior full arc count mismatch')
    _,_,triangle=quotient_graph((0,),edges,True);require(triangle is not None,'all-extension mutation not detected')
    # A swap across block boundaries is invertible but does not preserve profiles.
    T=[2,1,4,8,16,32,64]; H=(0,1);Q=tuple(sorted(image(T,x) for x in H))
    require(profile(H)!=profile(Q),'nontriangular mutation not detected')
    # Intra-block swapping can also alter line identity, not just rank.
    T=[1,4,2,8,16,32,64];H=(0,2);Q=tuple(sorted(image(T,x) for x in H))
    require(profile(H)!=profile(Q),'nonidentity diagonal mutation not detected')
    print(json.dumps(dict(source_sha256=SHA,edge_count=114,ranks=report,total={k:sum(r[k] for r in report) for k in report[0] if k!='rank'},controls=dict(all_extension_triangle=triangle,cross_block_swap='rejected',nonidentity_diagonal='rejected')),sort_keys=True,indent=2))

if __name__=='__main__':main(Path(sys.argv[1]).read_bytes())
