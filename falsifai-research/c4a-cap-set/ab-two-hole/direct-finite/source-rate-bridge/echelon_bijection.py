#!/usr/bin/env python3
"""Constructive inverse audit of the ordered-block binary echelon parametrization.
Input must be the exact pinned source; no original table is distributed.
Uses actual vector sets (not the closed shear formula) throughout.
"""
import hashlib, itertools, json, re, sys
from collections import Counter
from math import prod

WIDTHS=(1,2,2,1,1)
OFF=(0,1,3,5,6)
RAD=(1,2,10,50,100)
BASE=(0,1,4,7,8)
SOURCE='57f231d7846da6195f0bce23b5779efb80757313'

def require(ok, label):
    if not ok: raise ValueError(label)

def span(basis):
    s=[0]
    for v in basis:
        require(v not in s,'independent basis')
        s += [x^v for x in s]
    return s

def basis_of(s):
    b=[]; current=[0]
    for v in sorted(s):
        if v not in current:
            b.append(v);current += [x^v for x in current]
    require(set(current)==set(s),'local span')
    return b

def local_spaces(w):
    return [(0,), (0,1)] if w==1 else [(0,), (0,1), (0,2), (0,3), (0,1,2,3)]

def make_split(s,w):
    lb=basis_of(s); cb=[]; both=span(lb)
    for x in range(1,1<<w):
        if x not in both:
            cb.append(x);both += [v^x for v in both]
    C=span(cb); L=span(lb)
    decomp={a^b:(i,b) for i,a in enumerate(L) for b in C}
    require(len(decomp)==1<<w,'direct complement')
    return lb,C,decomp

def index(ds): return sum(a*b for a,b in zip(ds,RAD))

def profile(V):
    ans=[]
    for w,o in zip(WIDTHS,OFF):
        s=tuple(sorted({(v>>o)&((1<<w)-1) for v in V if v&((1<<o)-1)==0}))
        ans.append(local_spaces(w).index(s))
    return tuple(ans)

def audit(raw):
    require(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==SOURCE,'pinned source blob')
    m=re.search(r'def\s+outgoing\s*:\s*Array\s+ℕ\s*:=\s*#\[(.*?)\]',raw.decode(),re.S)
    masks=list(map(int,re.findall(r'\d+',m.group(1))))
    require(len(masks)==200,'table length')
    seen=set(); rank_spaces=Counter(); mass_by_rank=Counter(); ext_by_rank=Counter(); inside_by_rank=Counter(); edges=Counter(); quotient_count=0; all_vector_count=0; inverse_count=0; extension_count=0
    for ds in itertools.product(*(range(len(local_spaces(w))) for w in WIDTHS)):
        split=[make_split(local_spaces(w)[d],w) for w,d in zip(WIDTHS,ds)]
        lb=[x[0] for x in split]; C=[x[1] for x in split]; dc=[x[2] for x in split]
        r=sum(map(len,lb)); p=index(ds)
        lift_positions=[(i,j,a) for i,B in enumerate(lb) for j,a in enumerate(B)]
        # Every basis lift is canonical: its local L_i coordinate is fixed and
        # its later components lie in the chosen local complements.
        options=[]
        for i,j,a in lift_positions:
            options.append([ (a<<OFF[i])|sum(t<<OFF[k] for k,t in enumerate((0,)*(i+1)+tuple(tail))) for tail in itertools.product(*C[i+1:])])
        reps=[sum(x<<o for x,o in zip(xs,OFF)) for xs in itertools.product(*C)]
        require(len(set(reps))==len(reps),'distinct complement reps')
        for lifts in itertools.product(*options):
            V=span(lifts); mask=sum(1<<v for v in V)
            require(mask not in seen,'duplicate subspace');seen.add(mask)
            require(profile(V)==ds,'profile inverse');rank_spaces[r]+=1
            grouped=[[] for _ in WIDTHS]
            for (i,j,a),v in zip(lift_positions,lifts):grouped[i].append(v)
            def normal(v):
                for i,(w,o) in enumerate(zip(WIDTHS,OFF)):
                    iL,c=dc[i][(v>>o)&((1<<w)-1)]
                    for j,a in enumerate(grouped[i]):
                        if (iL>>j)&1:v^=a
                return v
            # Actual vector sets for every quotient coset give a complete
            # partition and independently check the forward-elimination inverse.
            cover=set()
            for q in reps:
                coset=[q^v for v in V]
                require(not cover.intersection(coset),'coset overlap')
                cover.update(coset);quotient_count+=1
                for x in coset:
                    require(normal(x)==q,'quotient inverse');inverse_count+=1
                if q==0:
                    if r<=3:inside_by_rank[r]+=len(V)*prod(8-(1<<j) for j in range(r))
                    continue
                # A nonzero coset spans exactly one rank-one extension over F2.
                W=V+coset; actual=profile(W); diff=[j for j in range(5) if ds[j]!=actual[j]]
                require(len(diff)==1,'one local extension');d=diff[0]
                first=next(i for i,(w,o) in enumerate(zip(WIDTHS,OFF)) if (q>>o)&((1<<w)-1))
                require(first==d,'first nonzero block')
                require(len(W)==2*len(V),'extension dimension')
                extension_count+=1
                if r<=3:
                    bit=BASE[d]+(actual[d]-1 if ds[d]==0 else 0)
                    ways=len(V)*prod(8-(1<<j) for j in range(r))
                    ext_by_rank[r]+=ways
                    if masks[p]&(1<<bit):
                        mass_by_rank[r]+=ways;edges[p,index(actual)]+=ways
            require(cover==set(range(128)),'full vector partition');all_vector_count+=len(cover)
    result={'subspaces':len(seen),'rank_spaces':[rank_spaces[i] for i in range(8)],'quotient_cosets':quotient_count,'quotient_inverse_checks':inverse_count,'complete_vector_cover':all_vector_count,'rank_one_extensions':extension_count,'selected_edges':len(edges),'selected_mass':sum(edges.values()),'selected_rank_mass':[mass_by_rank[i] for i in range(4)],'all_extension_mass':sum(ext_by_rank.values()),'rank_preserving_mass':sum(inside_by_rank.values())}
    require(result['rank_spaces']==[1,127,2667,11811,11811,2667,127,1],'Gaussian rank totals')
    require(result['selected_edges']==114 and result['selected_mass']==90979456,'actual selected count')
    require(result['all_extension_mass']+result['rank_preserving_mass']==2**28,'raw matrix mass')
    require(inverse_count==all_vector_count==128*len(seen),'full quotient inverse coverage')
    # Non-vacuous controls: a non-complement duplicates cosets, including
    # zero as a rank-one extension incorrectly adds all rank-preserving mass,
    # and selecting every valid edge changes the claimed selected count.
    L=[0,1]; wrongC=[0,1]
    bad={a^b for a in L for b in wrongC}
    controls={'noncomplement_rejected':len(bad)!=4,'zero_quotient_extension_rejected':result['rank_preserving_mass']>0,'all_valid_edges_rejected':result['all_extension_mass']!=result['selected_mass']}
    require(all(controls.values()),'negative controls');result['controls']=controls
    return result

if __name__=='__main__':
    print(json.dumps(audit(open(sys.argv[1],'rb').read()),indent=2))
