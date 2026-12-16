#!/usr/bin/env python3
"""Independent exact nested-kernel count for Wu's pinned flag table.
No source masks included. Input: exact original FlagTable.lean, not executed.
This verifies the finite window count, graph interface, and finite rate constants;
it is not a proof of the physical cap construction or a native receipt.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256, sha1
from itertools import product, combinations
from math import comb, prod
from pathlib import Path
import json, re, sys

DIGEST='735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52'
BLOB='57f231d7846da6195f0bce23b5779efb80757313'
WIDTHS=(1,2,2,1,1)
SUB={1:(frozenset({0}),frozenset({0,1})),2:(frozenset({0}),frozenset({0,1}),frozenset({0,2}),frozenset({0,3}),frozenset({0,1,2,3}))}
DIRS=tuple((i,k) for i,w in enumerate(WIDTHS) for k in range(1,2**w))

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read_masks(raw):
    require(sha256(raw).hexdigest()==DIGEST,'source SHA256 mismatch')
    require(sha1(b'blob '+str(len(raw)).encode()+b'\x00'+raw).hexdigest()==BLOB,'source Git blob mismatch')
    s=raw.decode('utf8'); m=re.search(r'def outgoing[^\n]*#\[([^\]]+)\]',s)
    require(m is not None,'source outgoing array missing')
    a=tuple(map(int,re.findall(r'\d+',m.group(1))))
    require(len(a)==200 and all(0<=v<512 for v in a),'source shape')
    return a

def dimension(s):
    return len(s).bit_length()-1

def profiles(widths):
    # The source uses the first block as least significant mixed-radix digit.
    return [tuple(reversed(p)) for p in product(*(SUB[w] for w in reversed(widths)))]

def rank(p):
    return sum(map(dimension,p))

def included(p,q):
    return all(a<=b for a,b in zip(p,q))

def join(p,q):
    return tuple(frozenset(x^y for x in a for y in b) for a,b in zip(p,q))

def selected_edges(masks):
    ps=profiles(WIDTHS); es=set()
    for p,mask in zip(ps,masks):
        require(rank(p)<=3 or mask==0,'selected lower rank')
        for bit,(i,v) in enumerate(DIRS):
            if mask>>bit&1:
                require(v not in p[i] or (dimension(p[i])==1 and v==1 and WIDTHS[i]==2),'invalid direction')
                # On a plane line the source's first slot uniquely denotes the whole plane,
                # even when its representative 1 is already in the line.
                if WIDTHS[i]==2 and dimension(p[i])==1:
                    require(v==1,'noncanonical line-extension slot')
                    w=SUB[2][-1]
                else:
                    w=frozenset({0,v})
                require(dimension(w)==dimension(p[i])+1 and p[i]<=w,'invalid rank-one edge')
                q=p[:i]+(w,)+p[i+1:]
                require((p,q) not in es,'duplicate selected edge')
                es.add((p,q))
    return es

def count_nested(p,q,widths,lower_dim,ambient_dim):
    """Number of full row matrices with the two specified local-image profiles.
    At a prefix, L<=U are kernels of the restriction of previous rows to the
    original lower/upper domain. Their dimensions are l,u. The block map on L
    must surject onto p[i]. Extend to U and then the full ambient domain.
    """
    if not included(p,q): return 0
    l,u=lower_dim,ambient_dim; n=1
    require(u-l in (0,1),'only codimension-one inputs supported')
    for a,b,w in zip(p,q,widths):
        d,e=dimension(a),dimension(b)
        if d>l or e>u or e-d>u-l: return 0
        n*=prod((1<<l)-(1<<j) for j in range(d))
        if u>l:
            n*=len(a) if a==b else len(b)-len(a)
        n*=1<<(w*(ambient_dim-u))
        l-=d;u-=e
        require(u-l in (0,1),'kernel nesting broken')
    return n

def graph_checks(es,ps):
    incoming={p:[] for p in ps};outgoing={p:[] for p in ps}
    def change(p,q):
        z=[i for i,(a,b) in enumerate(zip(p,q)) if a!=b]
        require(len(z)==1,'not a single block change'); return z[0]
    for p,q in es:
        outgoing[p].append(q);incoming[q].append(p)
    for p in ps:
        require(len(incoming[p])<=2 and len(outgoing[p])<=2,'degree exceeds two')
        require(len({change(q,p) for q in incoming[p]})<=1,'incoming block mismatch')
        require(len({change(p,q) for q in outgoing[p]})<=1,'outgoing block mismatch')
    pairs=arcs=opposed=0
    for p in ps:
        if rank(p)>2:continue
        vs=[q for q in ps if rank(q)==rank(p)+1 and included(p,q)]
        adj={q:set() for q in vs}
        for a,b in product(vs,repeat=2):
            if a==b:continue
            pairs+=1
            if (a,join(a,b)) in es:
                adj[a].add(b);arcs+=1
        for a in vs:
            for b in adj[a]:
                if a in adj[b]:
                    opposed+=1
                    require(change(p,a)==change(p,b),'opposed arcs change distinct blocks')
                for c in adj[b]:
                    require(a not in adj[c],'directed triangle')
    return dict(ordered_pairs=pairs,arcs=arcs,opposed_arcs_ordered=opposed)

def actual_profile(rows,widths,domain_dim):
    # Independent exhaustive enumeration of actual image vectors, not ranks.
    words=[sum(((r&c).bit_count()%2)<<i for i,r in enumerate(rows)) for c in range(1<<domain_dim)]
    offset=0;out=[]
    for w in widths:
        out.append(frozenset((v>>offset)&((1<<w)-1) for v in words if (v&((1<<offset)-1))==0))
        offset+=w
    return tuple(out)

def small_replay():
    # All 4x4 binary row matrices, lower domain fixed as first 3 columns.
    widths=(2,2); ps=profiles(widths); hist=Counter()
    for rows in product(range(16),repeat=4):
        p=actual_profile(rows,widths,3);q=actual_profile(rows,widths,4)
        hist[p,q]+=1
    for p,q in product(ps,repeat=2):
        require(hist[p,q]==count_nested(p,q,widths,3,4),'small actual-matrix count mismatch')
    return dict(actual_matrices=16**4,profile_pairs=len(ps)**2,positive_pairs=len(hist))

def exact_rates(mass):
    eta=Q(10661655,33554432); B=Q(320731,10**6)
    require(Q(mass,2**28)*Q(15,16)==eta,'one-zero density mismatch')
    # Independently generate all affine planes via nonzero normal and offset.
    planes={tuple(x for x in range(8) if (x&v).bit_count()%2==c) for v in range(1,8) for c in range(2)}
    require(len(planes)==14 and all(len(set(a)&set(b))<=2 for a,b in combinations(planes,2)),'affine plane code')
    shift=sum((Q(1,2**sum(x-i for i,x in enumerate(a))) for a in planes),Q(0))
    require(shift==Q(72785,65536),'shift factor')
    # For all k, product_(j<=k)(1-2^-j) >= product_(j<=32)...*(1-2^-32).
    product_floor=prod(Q((1<<j)-1,1<<j) for j in range(1,33))*Q((1<<32)-1,1<<32)
    # At b>=131 the excluded two binomial tails are bounded by their b=131 values.
    tail=Q(2*sum(comb(131,k) for k in range(5)),2**131)
    infinite_lower=shift*product_floor*(1-tail)
    finite_lower=infinite_lower-Q(1,2**135)
    require(finite_lower>B,'finite nozero target not supported')
    require(eta>Q(1,16),'finite one-zero truncation fails')
    require(finite_lower-B>Q(224073,10**12),'reported strict margin fails')
    require(finite_lower<Q(320732,10**6),'overstated certificate unexpectedly passes')
    return dict(eta=str(eta),B=str(B),shift_sum=str(shift),nozero_margin_floor_1e12=int((finite_lower-B)*10**12),nozero_finite_lower_decimal_floor_1e12=int(finite_lower*10**12),finite_rank_cutoff='R=2b+4; N=R+7',raised_B_control_rejected=True)

def main(path):
    raw=Path(path).read_bytes();m=read_masks(raw);es=selected_edges(m);ps=profiles(WIDTHS)
    all_counts={(p,q):count_nested(p,q,WIDTHS,3,4) for p,q in product(ps,repeat=2)}
    require(sum(all_counts.values())==2**28,'global partition mass mismatch')
    require(len(es)==114 and all(all_counts[pq]>0 for pq in es),'selected edge count')
    mass=sum(all_counts[pq] for pq in es);require(mass==90979456,'window mass')
    # Check edgewise against the source's separate shear-count formula;
    # the primary count above never uses that formula.
    for p,q in es:
        d=tuple(map(dimension,p));free=tuple(w-r for w,r in zip(WIDTHS,d))
        ch=next(i for i,(a,b) in enumerate(zip(p,q)) if a!=b)
        shear=sum(d[i]*sum(free[i+1:]) for i in range(5))
        independent_source=(1<<(shear+sum(free[ch+1:])+sum(d)))*prod(8-2**i for i in range(sum(d)))
        require(all_counts[p,q]==independent_source,'source formula disagreement')
    try:read_masks(raw+b'\n')
    except ValueError:source_mutation=True
    else:raise ValueError('altered source accepted')
    require(all(mass-all_counts[pq]<mass for pq in es),'edge removal not detected')
    print(json.dumps(dict(source_sha256=DIGEST,source_blob=BLOB,full_profile_pairs=len(all_counts),positive_profile_pairs=sum(x>0 for x in all_counts.values()),full_matrix_mass=sum(all_counts.values()),selected_edges=len(es),selected_matrix_mass=mass,edgewise_formula_agreement=len(es),graph=graph_checks(es,ps),small_matrix_replay=small_replay(),rates=exact_rates(mass),controls=dict(source_byte_rejected=source_mutation,edge_removals_detected=len(es))),indent=2,sort_keys=True))

if __name__=='__main__':main(sys.argv[1])
