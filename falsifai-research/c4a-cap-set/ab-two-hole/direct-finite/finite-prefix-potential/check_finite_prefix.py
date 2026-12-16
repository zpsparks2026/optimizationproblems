#!/usr/bin/env python3
"""Exact arithmetic for a finite (not infinite-row) stopped-prefix proof.
Run: python3 check_finite_prefix.py window_count.json
The source-window count is inherited, not re-enumerated here.
"""
import hashlib, json, sys
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
from pathlib import Path

def require(p, msg):
    if not p: raise ValueError(msg)

EXPECTED_BLOB='57f231d7846da6195f0bce23b5779efb80757313'
ETA=F(10661655,33554432); B=F(320731,10**6)

def potential(l):
    require(l>=3,'bad rank')
    return F(15,16)/(1-F(1,2**(l+1)))

def advance(l):
    return 1-F(1,2**l), F(1,2**(l+1)), F(1,2**(l+1))

def rank_loss(b,R): return F(2**b-1,2**R)

def plane_sum():
    planes=[p for p in combinations(range(8),4) if p[0]^p[1]^p[2]^p[3]==0]
    require(len(planes)==14,'plane count')
    require(all(len(set(p)&set(q))<=2 for p,q in combinations(planes,2)),'distance')
    return sum((F(1,2**sum(x-i for i,x in enumerate(p))) for p in planes),F(0))

def nozero_bound(b,shift):
    product=prod(1-F(1,2**j) for j in range(1,33))*(1-F(1,2**32))
    tail=F(2*sum(comb(b,i) for i in range(5)),2**b)
    return shift*product*(1-tail)

def finite_chain(h,n):
    # State -1 is rejection, 3 is success. This checks the finite potential law
    # without simulating or appealing to an infinite stopping time.
    masses={h:F(1)}
    for _ in range(n):
        nxt={}
        def add(s,p): nxt[s]=nxt.get(s,F(0))+p
        for l,m in masses.items():
            if l in (-1,3): add(l,m); continue
            a,s,r=advance(l); add(l-1,m*a); add(l,m*s); add(-1,m*r)
        require(sum(nxt.values())==1,'mass conservation')
        require(sum(p*potential(l) for l,p in nxt.items() if l!=-1)==potential(h),'potential conservation')
        masses=nxt
    return masses

def main():
    raw=Path(sys.argv[1]).read_bytes(); source=json.loads(raw)
    require(hashlib.sha256(raw).hexdigest()=='ee8df1a872c10ecb9156b80f20bab4ec79d6be108025575f0415a2535ec552a1','source result digest')
    require(source['source_blob']==EXPECTED_BLOB,'source blob')
    require(source['selected_matrix_mass']==90979456 and source['full_matrix_mass']==2**28,'source mass')
    q=F(source['selected_matrix_mass'],source['full_matrix_mass'])
    require(q*F(15,16)==ETA,'one-zero source rate')
    shift=plane_sum(); require(shift==F(72785,65536),'shift sum')
    require(ETA>F(1,16),'rank-loss margin')
    results=[]; identities=0; checks=0
    for b in (131,141,181,249,637):
        R=2*b+4; loss=rank_loss(b,R)
        require(loss<F(1,2**(b+4)),'rank union bound')
        require(nozero_bound(b,shift)-loss>B,'finite nozero margin')
        # Exact margin, including every possible oriented one-zero plus count.
        min_h=None; minimum=None
        for h in range(3,b):
            if h>3:
                a,s,r=advance(h)
                require(a+s+r==1 and a*potential(h-1)+s*potential(h)==potential(h),'harmonic identity')
                identities+=1
            margin=q*potential(h)-loss-ETA
            require(margin>0,'finite one-zero margin')
            require(margin>(ETA-F(1,16))*F(1,2**b),'uniform scaled margin')
            if minimum is None or margin<minimum: minimum=margin; min_h=h
            checks+=1
        results.append({'b':b,'random_rows':R+7,'all_h_checked':b-3,'least_margin_at_h':min_h,
                        'scaled_onezero_margin_floor_1e9':int(minimum*2**b*10**9),
                        'nozero_margin_floor_1e12':int((nozero_bound(b,shift)-loss-B)*10**12)})
    # Finite exact state-mass checks, including unsuccessful/unfinished states.
    chain_cases=0
    for h in range(3,13):
        for n in range(0,21):
            m=finite_chain(h,n); success=m.get(3,F(0)); unfinished=sum(p for l,p in m.items() if l>3)
            require(success<=potential(h)<=success+unfinished,'finite stopping inequality')
            chain_cases+=1
    # Negative controls: impossible zero-step success, overstated B,
    # and too-short cutoff; no candidate digits changed.
    require(finite_chain(4,0).get(3,F(0))==0,'zero-step control')
    require(nozero_bound(131,shift)-rank_loss(131,266)<F(320732,10**6),'overstated B control')
    require(q*potential(130)-rank_loss(131,131)<ETA,'short cutoff control')
    print(json.dumps({'scope':'Finite-prefix probability proof; source counts inherited; not a full cap witness or native receipt',
      'source_sha256':hashlib.sha256(raw).hexdigest(),'source_blob':EXPECTED_BLOB,'eta':str(ETA),'B':str(B),
      'plane_shift':str(shift),'oriented_counts_checked':checks,'harmonic_identities_checked':identities,
      'finite_state_cases':chain_cases,'negative_controls':3,'rows':results},indent=2,sort_keys=True))
if __name__=='__main__': main()
