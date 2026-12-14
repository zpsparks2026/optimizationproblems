#!/usr/bin/env python3
"""Exact finite normal-form proof companion. Requires original pinned Wu file.
No third-party code/data embedded. See WINDOW_BIJECTION.md for universal counting proof.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import hashlib, json, re, sys

W=(1,2,2,1,1)
OFF=(0,1,3,5,6)
RAD=(2,5,5,2,2)
STR=(1,2,10,50,100)
FIRST=(0,1,4,7,8)
SLOT_BLOCK=(0,1,1,1,2,2,2,3,4,)
BLOB='57f231d7846da6195f0bce23b5779efb80757313'


def git_blob(raw):
    return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()


def pinned_masks(path):
    raw=Path(path).read_bytes()
    if git_blob(raw)!=BLOB:
        raise ValueError('wrong source blob')
    m=re.search(r'def outgoing\s*:[^#]*#\[([\s\S]*?)\]',raw.decode())
    if not m or not re.fullmatch(r'[\d,\s]+',m[1]):
        raise ValueError('bad source shape')
    masks=tuple(map(int,re.findall(r'\d+',m[1])))
    if len(masks)!=200 or not all(0<=v<512 for v in masks):
        raise ValueError('bad table')
    return masks


def span(basis):
    s={0}
    for v in basis:
        s |= {x^v for x in s}
    return frozenset(s)


def local_bases(w,d):
    if d==0:
        return (),tuple(1<<j for j in range(w))
    if d==4:
        assert w==2
        return (1,2),()
    assert 1<=d<(1<<w)
    return (d,),(() if w==1 else (next(x for x in (1,2,3) if x!=d),))


def digits(n):
    return tuple(n//s%r for s,r in zip(STR,RAD))


def code(p):
    return sum(a*s for a,s in zip(p,STR))


def lift_data(p):
    lc=[local_bases(w,d) for w,d in zip(W,p)]
    lo=[tuple(x<<o for x in l) for (l,c),o in zip(lc,OFF)]
    co=[tuple(x<<o for x in c) for (l,c),o in zip(lc,OFF)]
    pivots=[(i,v) for i,vs in enumerate(lo) for v in vs]
    tails=[tuple(c for j in range(i+1,5) for c in co[j]) for i,_ in pivots]
    return lo,co,pivots,tails


def shear_bits(p):
    _,_,_,tails=lift_data(p)
    return sum(map(len,tails))


def build(p,mask):
    _,_,pivots,tails=lift_data(p)
    basis=[]
    k=0
    for (_,v),t in zip(pivots,tails):
        for c in t:
            if mask>>k&1:
                v ^= c
            k+=1
        basis.append(v)
    assert 0<=mask<(1<<k)
    return tuple(basis)


def direct_profile(V):
    p=[]
    for w,o in zip(W,OFF):
        image={v>>o&((1<<w)-1) for v in V if v&((1<<o)-1)==0}
        if image=={0}: d=0
        elif len(image)==2: d=next(v for v in image if v)
        else:
            assert w==2 and image=={0,1,2,3}
            d=4
        p.append(d)
    return tuple(p)


def decode(V):
    # Independent direct profile plus exact search for normalized lifts.
    p=direct_profile(V)
    _,co,pivots,tails=lift_data(p)
    comps=[span(c) for c in co]
    k=mask=0
    lifts=[]
    for (i,v),t in zip(pivots,tails):
        low=(1<<(OFF[i]+W[i]))-1
        matches=[u for u in V if u&low==v and
                 all((u&(((1<<W[j])-1)<<OFF[j])) in comps[j] for j in range(i+1,5))]
        assert len(matches)==1
        u=matches[0]
        z=u^v
        # complement bases can be nonstandard (line {0,3}), so use exact coordinate solve
        coeffs=[a for a in range(1<<len(t)) if xor_selected(t,a)==z]
        assert len(coeffs)==1
        mask |= coeffs[0]<<k
        k+=len(t)
        lifts.append(u)
    return p,mask,tuple(lifts)


def xor_selected(basis,a):
    z=0
    for i,v in enumerate(basis):
        if a>>i&1: z^=v
    return z


def predicted_extension(p,x):
    # x is a nonzero vector in the direct-sum complement.
    for i,(w,o) in enumerate(zip(W,OFF)):
        a=x>>o&((1<<w)-1)
        if a:
            assert p[i]!=4
            if p[i]==0:
                d=a
            else:
                assert w==2 and a!=p[i]
                d=4
            q=list(p); q[i]=d
            return tuple(q),i
    raise AssertionError('zero extension')


def selected_targets(p,mask):
    q={}
    for k in range(9):
        if mask>>k&1:
            i=SLOT_BLOCK[k]
            d=p[i]
            assert d!=4
            assert d==0 or (W[i]==2 and k==FIRST[i])
            pp=list(p); pp[i]=k-FIRST[i]+1 if d==0 else 4
            assert pp[i] < RAD[i]
            q[tuple(pp)]=i
    assert len(q)==mask.bit_count()
    return q


def gaussian(n,k):
    return prod((2**n-2**j) for j in range(k))//prod((2**k-2**j) for j in range(k))


def plane_mass():
    weights=[]
    for p in combinations(range(8),4):
        if p[0]^p[1]^p[2]^p[3]==0:
            shift=sum(p)-6
            weights.append(1<<(16-shift))
    assert len(weights)==14
    return sum(weights)


def rates(mass):
    eta=Fraction(mass,2**28)*Fraction(15,16)
    assert eta==Fraction(10661655,33554432)
    plane=plane_mass()
    assert plane==72785
    tail=sum(comb(131,k) for k in range(5))
    nozero=Fraction(prod((1<<j)-1 for j in range(1,33))*(2**32-1)*plane*(2**131-2*tail),2**707)
    B=Fraction(320731,10**6)
    assert nozero>B+Fraction(224073,10**12)
    return {'eta':str(eta),'plane_numerator':plane,'sign_tail_count':tail,'nozero_floor':str(nozero),'nozero_margin_floor_1e12':int((nozero-B)*10**12)}


def run(masks):
    counts=Counter(); spaces=set(); accepted_mass=0; edges=0; all_cosets=0; checked_selected_cosets=0
    per_profile=[]
    for n in range(200):
        p=digits(n); lo,co,pivots,tails=lift_data(p)
        r=len(pivots); s=sum(map(len,tails)); dim_complement=sum(map(len,co))
        assert r+dim_complement==7
        c_basis=tuple(v for vs in co for v in vs)
        C=span(c_basis)
        targets=selected_targets(p,masks[n])
        if targets: assert r<=3
        edges+=len(targets)
        by_profile=Counter(predicted_extension(p,x)[0] for x in C if x)
        for q,i in targets.items():
            assert by_profile[q]==1<<sum(len(c) for c in co[i+1:])
        # This formula is the compact certificate, not an enumeration-based estimate.
        mass=sum(1<<(s+r+sum(len(c) for c in co[i+1:])) for i in targets.values())*prod(8-(1<<j) for j in range(r)) if targets else 0
        accepted_mass+=mass
        per_profile.append(mass)
        counts[r]+=1<<s
        for m in range(1<<s):
            basis=build(p,m); V=span(basis)
            assert len(V)==1<<r
            assert V not in spaces
            spaces.add(V)
            assert decode(V)==(p,m,basis)
            assert V&C=={0}
            # Distinct cosets are represented uniquely by C. Check directly, including nonselected edges.
            seen=set()
            actual=Counter()
            for x in C:
                coset=frozenset(x^v for v in V)
                assert not seen.intersection(coset)
                seen.update(coset)
                if x:
                    E=V|coset
                    q,i=predicted_extension(p,x)
                    assert direct_profile(E)==q
                    actual[q]+=1
                    all_cosets+=1
                    if q in targets:
                        checked_selected_cosets+=1
            assert len(seen)==128 and actual==by_profile
    assert counts==Counter({k:gaussian(7,k) for k in range(8)})
    assert len(spaces)==sum(counts.values())==29212
    assert edges==114
    assert accepted_mass==90979456
    assert checked_selected_cosets==97450
    return {'profile_count':200,'space_count':len(spaces),'rank_counts':[counts[k] for k in range(8)],'normal_form_roundtrips':len(spaces),'nonzero_coset_profile_checks':all_cosets,'selected_cosets':checked_selected_cosets,'source_edges':edges,'window_mass':accepted_mass,'rates':rates(accepted_mass),'profile_mass_sha256':hashlib.sha256(json.dumps(per_profile,separators=(',',':')).encode()).hexdigest()}


def controls(masks):
    # Pinning control; selected-edge removal changes the compact mass.
    p=digits(0); target=selected_targets(p,masks[0]); assert target
    q,i=next(iter(target.items()))
    _,co,_,_=lift_data(p)
    lost=1<<sum(len(c) for c in co[i+1:])
    assert lost>0
    # Complement vectors can be skewed by a lower lift; the raw vector then
    # is no longer in the canonical complement. Reject as canonical representative.
    p=(0,3,0,0,0); lo,co,_,_=lift_data(p)
    c=co[1][0]; v=lo[1][0]
    assert c!=c^v and c^v not in span(co[1])
    # Deliberately invalid selector: both nonzero directions on a 1D block.
    try: selected_targets((0,0,0,1,0),1<<7)
    except AssertionError: pass
    else: raise AssertionError('invalid saturated block accepted')
    return {'removed_edge_positive_mass_loss':lost,'noncanonical_representative_rejected':True,'invalid_saturated_selector_rejected':True}


if __name__=='__main__':
    if len(sys.argv)!=2: raise SystemExit('usage: window_bijection.py PINNED_FlagTable.lean')
    if not __debug__: raise SystemExit('assertions must be enabled')
    masks=pinned_masks(sys.argv[1])
    result=run(masks); result['controls']=controls(masks)
    print(json.dumps(result,indent=2))
