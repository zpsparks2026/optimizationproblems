#!/usr/bin/env python3
"""Independent GF(2) elimination of the Gu/Lu alphabet colour constraints.
Input: pinned Gu verify.py (default), or its exact SEED text extract (--extract).
No original source data are bundled. This is a finite geometry check, not a capacity proof.
"""
import sys, re, hashlib, json
from pathlib import Path
from collections import Counter
from itertools import combinations, combinations_with_replacement

GU_BLOB='da9b944b0a9221bae547a89a6f5c4e0249f93be7'
LU_NORMALIZED='01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44'
def require(b,msg):
    if not b: raise ValueError(msg)

def seed(raw,extract):
    if not extract:
        require(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==GU_BLOB,'wrong Gu blob')
        match=re.search(r'SEED\s*=\s*"""(.*?)"""',raw.decode(),re.S)
        require(match is not None,'SEED not found'); s=match.group(1)
    else:s=raw.decode()
    rows=[x.split() for x in s.strip().splitlines()]
    require(len(rows)==9 and all(len(row)==4 and int(row[0])==i for i,row in enumerate(rows)),'row index/width')
    masks=[int(m,16) for row in rows for m in row[1:]]
    require(all(0<=m<2**81 for m in masks),'mask range')
    digest=hashlib.sha256(' '.join(format(m,'x') for m in masks).encode()).hexdigest()
    require(digest==LU_NORMALIZED,'Gu/Lu normalized table mismatch')
    return {i*81+j for i,m in enumerate(masks) for j in range(81) if (m>>j)&1},digest

N=3**7; powers=[3**j for j in range(7)]
D=[tuple((x//p)%3 for p in powers) for x in range(N)]
def third(a,b):return sum((-(u+v)%3)*p for u,v,p in zip(D[a],D[b],powers))
def lines(A):
    A=set(A);return [(a,b,c) for a,b in combinations(sorted(A),2) if (c:=third(a,b))>b and c in A]
def active(A):return set(x for l in lines(A) for x in l)
def cap(A):return not lines(A)
def histogram(C):return [sum(c==i for c in C.values()) for i in range(3)]
def preserves(C,L):return all(sum(C[x] for x in l)%3==0 for l in L)

# A colour is zero on the chosen Z, and 1 or 2 elsewhere. Represent signs
# by bits 0 and 1. On each line, either 3 signs coincide or 2 signs differ.
# Solve the simultaneous linear equations by high-pivot binary elimination;
# no sign graph propagation is used. Put nominated source anchors first so
# the smallest free bit in each component is the canonical positive gauge.
def colour(A,Z,anchors=()):
    A=set(A);Z=set(Z);require(Z<=A,'zero outside parent')
    L=lines(A);order=list(anchors)+sorted((A-Z)-set(anchors));require(len(set(order))==len(order) and set(order)==A-Z,'anchors')
    ix={v:i for i,v in enumerate(order)};eq=[];piv={}
    for l in L:
        w=[v for v in l if v not in Z];require(len(w)!=1,'two zeros on a line')
        for a,b in combinations(w,2):eq.append(((1<<ix[a])^(1<<ix[b]),int(len(w)==2)))
    for mask,rhs in eq:
        while mask:
            k=mask.bit_length()-1
            if k not in piv:piv[k]=(mask,rhs);break
            m,v=piv[k];mask^=m;rhs^=v
        else:require(rhs==0,'inconsistent colour equations')
    sol=0
    for k,(m,v) in sorted(piv.items()):
        if ((sol&m).bit_count()&1)!=v:sol|=1<<k
    require(all(((sol&m).bit_count()&1)==v for m,v in eq),'equation replay')
    C={x:0 for x in Z};C.update({x:1+((sol>>i)&1) for i,x in enumerate(order)})
    require(preserves(C,L),'nonadditive colour')
    # A single sign flip at every nonzero point of positive line degree must
    # break additivity. This probes actual equation necessity, not just sizes.
    deg=Counter(x for l in L for x in l);mutants=0
    for x in order:
        if deg[x]:
            C[x]=3-C[x];require(not preserves(C,L),'sign mutant passed');C[x]=3-C[x];mutants+=1
    return C,{'points':len(A),'lines':len(L),'equations':len(eq),'rank':len(piv),'free_bits':len(order)-len(piv),'fibres':histogram(C),'sign_mutants_rejected':mutants}

def run(raw,extract):
    T,digest=seed(raw,extract);E={9,18,81,162};C={247,494,733,973,975,980,1222,1466,1706,1946,1948,1950}
    M=T|E|C|{4,972,1952,8,976,1944};U=set(range(N))-{third(a,b) for a,b in combinations_with_replacement(T,2)}
    require((len(T),len(M),len(U))==(160,182,200),'alphabet sizes')
    pairs=0
    for a,b in combinations_with_replacement(sorted(M),2):
        require(third(a,b) not in U,'physical exclusion');pairs+=1
    UA=active(U);deg=Counter(x for l in lines(U) for x in l);UZ={x for x,n in deg.items() if n==10}
    u,ur=colour(UA,UZ);require(len(U-UA)==64 and ur['fibres']==[8,64,64],'U fibres')
    require(all(cap({x for x in u if u[x]==i}) for i in range(3)),'U fibre cap')
    require(active(E|C)==C and len(E)==4,'E isolation')
    phi={x:(D[x][1]+D[x][6])%3 for x in C};require(histogram(phi)==[4,4,4] and preserves(phi,lines(C)),'C colour')
    require(all(cap({x for x in C if phi[x]==i}) for i in range(3)),'C fibre cap')
    m,mr=colour(M,E|C,[4]);require(mr['fibres']==[16,83,83],'M fibres')
    sides=[];stars=[]
    for i,center,anchor in [(1,1952,972),(2,976,1944)]:
        A={x for x in M if m[x]==i};AA=active(A);require(len(A-AA)==24 and len(AA)==59,'side isolation')
        side,sr=colour(AA,{center},[anchor]);require(sr['fibres']==[1,29,29],'side fibres');sides.append(sr)
        for j in [1,2]:
            child={x for x in AA if side[x]==j};L=lines(child);d=Counter(x for l in L for x in l)
            centers=[x for x,n in d.items() if n==11];require(len(centers)==1 and len(L)==11 and Counter(d.values())=={11:1,1:22},'star degree')
            z=centers[0];require(all(z in l for l in L),'nonstar line');leaves=[tuple(v for v in l if v!=z) for l in L]
            require(len({x for p in leaves for x in p})==22 and len(child-set(d))==6,'star disjoint leaves/isolation')
            S={z:0};S.update({p[k]:k+1 for p in leaves for k in [0,1]})
            require(histogram(S)==[1,11,11] and preserves(S,L),'star colours')
            require(all(cap({x for x in S if S[x]==k}) for k in [0,1,2]),'star fibre cap')
            stars.append({'points':len(child),'isolated':6,'lines':len(L),'active_fibres':histogram(S)})
    # Cross-source identity + tampering check in normalized mask coordinates.
    bad=raw.replace(b'6c36000',b'6c36001',1);require(bad!=raw,'mask mutation missing')
    try:seed(bad,extract)
    except ValueError: rejected=True
    else:rejected=False
    require(rejected,'tampered source accepted')
    return {'scope':'Gu/Lu cross-source finite geometry only; not human review, capacity proof or native receipt','gu_blob_expected':GU_BLOB,'input_mode':'connector-derived SEED extract' if extract else 'full blob','input_sha256':hashlib.sha256(raw).hexdigest(),'normalized_lu_sha256':digest,'alphabet_sizes':[len(T),len(M),len(U)],'marked_pair_exclusions_including_diagonal':pairs,'U':ur,'U_isolated':64,'C':{'points':len(C),'lines':len(lines(C)),'fibres':histogram(phi),'E_isolated':4},'M':mr,'M_sign_sides':sides,'stars':stars,'sign_mutants_rejected':ur['sign_mutants_rejected']+mr['sign_mutants_rejected']+sum(s['sign_mutants_rejected'] for s in sides),'source_mutant_rejected':rejected}
if __name__=='__main__':
    require(len(sys.argv) in (2,3),'usage: verify_geometry.py GU_VERIFY_PY [--extract]')
    require(len(sys.argv)==2 or sys.argv[2]=='--extract','invalid argument')
    print(json.dumps(run(Path(sys.argv[1]).read_bytes(),len(sys.argv)==3),sort_keys=True,indent=2))
