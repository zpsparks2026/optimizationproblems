#!/usr/bin/env python3
"""Independent exact hyperplane-chart review of Gu's two endpoint readers.
Input: lawful pinned FlagTable.lean; no third-party table bundled. Stdlib only.
Usage: python3 -I -B verify_reader_normals.py FlagTable.lean
No Python assert is used for acceptance, so -O cannot suppress checks.
"""
import hashlib,itertools,json,re,sys
from collections import defaultdict,Counter
from pathlib import Path

def require(p,msg):
    if not p: raise ValueError(msg)

def bits(n):
    while n:
        t=n&-n; yield t.bit_length()-1; n^=t

def source(raw):
    require(hashlib.sha256(raw).hexdigest()=='735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52','source SHA256')
    require(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='57f231d7846da6195f0bce23b5779efb80757313','source Git blob')
    masks=list(map(int,re.findall(r'\d+',re.search(r'def outgoing\s*:[^\n]*#\[(.*?)\]',raw.decode(),re.S).group(1))))
    require(len(masks)==200,'mask count')
    widths=(1,2,2,1,1); bases=(0,1,4,7,8); rad=(2,5,5,2,2)
    ds=(1,3,5,9,15); edges=[]
    for n,mask in enumerate(masks):
        p=[]; k=n
        for r in rad: p.append(k%r); k//=r
        for b in bits(mask):
            i=max(i for i,s in enumerate(bases) if s<=b)
            q=p[:]; e=q[i]
            require((e==0 and b-bases[i] < (3 if widths[i]==2 else 1)) or (widths[i]==2 and e in (1,2,3) and b==bases[i]),'invalid edge')
            q[i]=b-bases[i]+1 if e==0 else 4
            edges.append((tuple(ds[v] for v in p),tuple(ds[v] for v in q)))
    require(len(edges)==114 and len(set(edges))==114,'edge count')
    return widths,edges

def blocks(widths):
    off=0; result=[]
    for w in widths: result.append((off,w,((1<<w)-1)<<off)); off+=w
    return result

def rev(v,w): return sum(((v>>i)&1)<<(w-1-i) for i in range(w))

def orth_rev(l,w):
    return sum(1<<rev(v,w) for v in range(1<<w) if all((v&u).bit_count()%2==0 for u in bits(l)))

def profile_dual(p,widths): return tuple(orth_rev(l,w) for l,w in zip(p,widths))[::-1]

def enumerate_spaces(n):
    # Extend a known subspace by each vector outside it, deduplicate by exact set.
    levels=[{1}]
    for _ in range(n):
        nex=set()
        for s in levels[-1]:
            vs=tuple(bits(s)); done=s
            for v in range(1,1<<n):
                if (done>>v)&1: continue
                coset=sum(1<<(v^x) for x in vs); done|=coset
                nex.add(s|coset)
        levels.append(nex)
    return levels

def piv(s): return sum(1<<i for i in {((v&-v).bit_length()-1) for v in bits(s) if v})

def profile(s,bs):
    vs=list(bits(s))
    return tuple(sum(1<<v for v in {(x&mask)>>off for x in vs if x&((1<<off)-1)==0}) for off,w,mask in bs)

def tables(widths,edges):
    out=defaultdict(list); inc=defaultdict(list)
    for p,q in edges:
        diff=[i for i in range(len(p)) if p[i]!=q[i]]
        require(len(diff)==1,'not one block')
        d=diff[0]; require(p[d]&q[d]==p[d] and q[d].bit_count()==2*p[d].bit_count(),'not one dimension')
        out[p].append((q,d)); inc[q].append((p,d))
    for tab in (out,inc):
        for seq in tab.values(): require(len(seq)<=2 and len({d for _,d in seq})==1,'two-sided condition')
    return out,inc

def reader(q,pu,px,n,bs,out,inc):
    # Reader input q and pu is endpoint-local; px is the uniquely decoded codeword.
    # n is computed from the endpoint's actual vectors, not a guessed partner.
    e=px&~pu; require(e.bit_count()==1 and n&e,'normal/decoder')
    require(inc[q],'no predecessor')
    d=inc[q][0][1]; off,w,mask=bs[d]
    if e&mask:
        require(w==2 and q[d].bit_count()==2,'inside line')
        p=q[:d]+(1,)+q[d+1:]
        choices=sorted(v[d] for v,j in out[p] if j==d)
        require(q[d] in choices and len(choices)<=2,'inside choices')
        return choices.index(q[d]),None,d
    forbidden=0
    for p,j in inc[q]: forbidden|=p[d]
    cand=q[d]&~forbidden
    require(cand,'outside cover')
    local=(cand&-cand).bit_length()-1
    z=(local<<off)&pu
    return (n&z).bit_count()%2,z,d

def audit(widths,edges,levels,ps,zero_masks):
    bs=blocks(widths); prof={s:profile(s,bs) for s in ps};out,inc=tables(widths,edges)
    ctr=Counter()
    for level in levels[2:]:
        for X in level:
            px=ps[X]; normals=[]; m=px
            while m:
                U=X&zero_masks[m]; pu=ps[U]
                require(px&~pu==1<<(m.bit_length()-1),'rightmost normal pivot')
                normals.append((m,U,pu,prof[U])); m=(m-1)&px
            ctr['normal_charts']+=len(normals)
            for i,(a,U,pu,u) in enumerate(normals):
                for b,V,pv,v in normals[i+1:]:
                    ctr['hyperplane_pairs']+=1
                    S=U&V; s=prof[S]
                    if not out.get(s): continue
                    candidates=[q for q,_ in out[s]]
                    if u not in candidates or v not in candidates: continue
                    ctr['selected_pairs']+=1
                    d=out[s][0][1];off,w,mask=bs[d];sx=ps[S]
                    e1=px&~pu; e2=px&~pv
                    require((pu&~sx).bit_count()==1 and (pv&~sx).bit_count()==1,'rank-one edges')
                    require((pu&~sx)&mask and (pv&~sx)&mask,'selected pivot block')
                    require((px&~sx).bit_count()==2,'rank-two difference')
                    require(bool(e1&mask)==bool(e2&mask),'branch agreement')
                    g1,z1,d1=reader(u,pu,px,a,bs,out,inc);g2,z2,d2=reader(v,pv,px,b,bs,out,inc)
                    require(d==d1==d2 and g1!=g2,'reader collision')
                    if e1&mask:
                        ctr['inside_pairs']+=1
                        require(s[d]==1 and u[d]!=v[d] and u[d].bit_count()==2 and v[d].bit_count()==2,'inside geometry')
                        require((px&~sx)&mask==px&~sx,'inside missing pivots')
                    else:
                        ctr['outside_pairs']+=1
                        require(e1==e2 and pu==pv and u==v and z1==z2,'outside common chart')
                        require(e1>mask,'outside omitted coordinate must follow block')
                        require((a^b).bit_length()-1 in bits(mask),'normal difference leading coordinate')
                        require(((a^b)&z1).bit_count()%2==1,'normal functional separates')
                        # Compare the coefficient reader with the actual unique endpoint vector.
                        for H,P,Z,e,g in ((U,pu,z1,e1,g1),(V,pv,z2,e2,g2)):
                            matches=[x for x in bits(H) if x&P==Z]
                            require(len(matches)==1 and bool(matches[0]&e)==bool(g),'canonical vector disagreement')
                            ctr['canonical_lift_comparisons']+=1
                        # Deliberate constant reader must collide in each such pair.
                        ctr['constant_reader_counterexamples']+=1
    return dict(sorted(ctr.items()))

def main():
    raw=Path(sys.argv[1]).read_bytes(); widths,edges=source(raw)
    levels=enumerate_spaces(7); require([len(x) for x in levels]==[1,127,2667,11811,11811,2667,127,1],'subspaces count')
    ps={s:piv(s) for lev in levels for s in lev}
    zero_masks=[sum(1<<x for x in range(128) if (x&m).bit_count()%2==0) for m in range(128)]
    d_edges=[(profile_dual(q,widths),profile_dual(p,widths)) for p,q in edges]
    result={'source_sha256':hashlib.sha256(raw).hexdigest(),'actual_subspaces':len(ps),'original':audit(widths,edges,levels,ps,zero_masks),'dual':audit(widths[::-1],d_edges,levels,ps,zero_masks)}
    # Source mutation, forbidden 3rd predecessor and false outside order controls.
    controls=0
    try: source(raw+b'\n')
    except ValueError: controls+=1
    # A 2-plane, three lines feeding the full plane violates predecessor degree.
    try: tables((2,),[((3,),(15,)),((5,),(15,)),((9,),(15,))])
    except ValueError: controls+=1
    # If only leftmost normal pivot is used, hyperplane x0+x1=0 refutes it.
    H=zero_masks[3];require(piv(H)&3==1 and (3&~piv(H))==2,'leftmost negative control'); controls+=1
    require(controls==3,'negative controls')
    result['negative_controls']=controls
    print(json.dumps(result,sort_keys=True,indent=2))

if __name__=='__main__': main()
