"""Exact cycle-screen redundancy for the pinned N=43 profile containing boxes.
Run: python verify.py TABLES.json (with pinned closed_oracle.py alongside).
"""
import itertools as it, json, math, sys
from fractions import Fraction as F
from functools import lru_cache, cmp_to_key
from hashlib import sha256
from pathlib import Path
from closed_oracle import path, cmp, cycle_test
Q=10000; D=2000; H=(1125,1200,1300,1400,1440,1460); C=(0,1,2,3,4,6)
EDGES=tuple(it.combinations(range(4),2)); I={e:i for i,e in enumerate(EDGES)}
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=='48aa85a0b2910fa7115737e6c832bd062cd58880353b6bebb1b3058eac3cdee5'
T={(r['h'],r['k']):r for r in json.loads(raw)}
for r in T.values():r['effective']=[(F(l),F(u),tuple(p),a,b,c)for l,u,p,a,b,c in r['effective']]
OLD=[(kind,h,k,c)for kind in ('self','union','cross')for h in H for k in H if (h<=k if kind=='self' else h<k)for c in C]
NEW=[(kind,h,k,c)for kind in ('union','intersection','cross')for h in H for k in H if h<k for c in C]
L={r:i for i,r in enumerate(OLD)}; N={r:306+i for i,r in enumerate(NEW)}
assert len(L)==306 and len(N)==270

def edge(i,j):return I[tuple(sorted((i,j)))]
def masks():
    P=[tuple(edge(p[i],p[j])for i,j in EDGES)for p in it.permutations(range(4))]
    tri=[tuple(edge(i,j)for i,j in it.combinations(t,2))for t in it.combinations(range(4),3)]
    return [m for m in it.product(range(7),repeat=6)if not any(all(m[i]for i in t)for t in tri)and m==min(tuple(m[i]for i in p)for p in P)]
def flags(m,i,j):
    h=lambda u,v:H[m[edge(u,v)]-1] if m[edge(u,v)] else 0
    return tuple((h(i,k),h(j,k))for k in range(4)if k not in (i,j))
def canon(f):return min(tuple(sorted(f)),tuple(sorted((b,a)for a,b in f)))
@lru_cache(None)
def context(f):
    out=[]
    for ((ix,jx),(iy,jy)) in (f,tuple((b,a)for a,b in f)):
        for h,k in T:
            a=int(h<=ix and k<=jx);b=int(h<=iy and k<=jy);e=int(k<=ix and h<=jx);g=int(k<=iy and h<=jy)
            if a+b+e+g:out.append((h,k,a,b,e,g))
    return tuple(out)
def vector(ctx,S):
    A={};K=40
    def add(i,v):
        if v:A[i]=A.get(i,0)+v
    for h,k,a,b,e,f in ctx:
        cu,ca,U,J,V=S[h,k];dx=max(a,e);dy=max(b,f);xx=a*e;yy=b*f
        add(L['self',h,k,ca],(ca-1)*(a+b)-2*K*a*b)
        if h==k:continue
        add(L['union',h,k,cu],(cu-1)*(a+b)-K*(a*dy+b*dx))
        add(L['cross',h,k,ca],ca*(a+b)-xx-yy-K*(a*f+b*e))
        add(N['union',h,k,cu],(U-1)*(a+b)-K*(a*dy+b*dx))
        add(N['intersection',h,k,cu],(J-1)*(xx+yy)-K*(xx*dy+yy*dx))
        add(N['cross',h,k,ca],V*(a+b)-xx-yy-K*(a*f+b*e))
    return tuple(sorted((i,v)for i,v in A.items()if v))
def allowed(f,u):
    for a,b in f:
        if not a*b:continue
        d=a*b*Q-u*D*D
        if d>=0 and d*d>=(D*D-a*a)*(D*D-b*b)*Q*Q:return False
    return True

def cells(keys):
    events={}
    for k in keys:
        for l,u,p,a,b,c in T[k]['effective']:events.setdefault((l,u,p),[]).append((k,a,b,c))
    roots=sorted(events);assert all(roots[i][1]<roots[i+1][0]for i in range(len(roots)-1))
    S={k:T[k]['first_open']for k in keys};last=F(-1)
    for l,u,p in roots:
        yield last,u,S.copy()
        singular=S.copy()
        for k,a,b,c in events[l,u,p]:assert S[k]==a;singular[k]=b;S[k]=c
        yield l,u,singular;last=l
    yield last,F(1,2),S.copy()
    yield F(1,2),F(1,2),{k:T[k]['half']for k in keys}
@lru_cache(None)
def options(f):
    ctx=context(f);keys=sorted({(h,k)for h,k,*_ in ctx});out={}
    for l,u,S in cells(keys):
        l,u=max(-5625,math.floor(Q*l)),math.ceil(Q*u)
        if l>u or not allowed(f,u):continue
        v=vector(ctx,S)
        if v in out:l,u=min(l,out[v][0]),max(u,out[v][1])
        out[v]=(l,u)
    return out

def box(m):return {e:(-(H[z]*5 if z<6 else Q),-H[z-1]*5)if z else (-5625,5000)for e,z in zip(EDGES,m)}
CYCLES=((0,1,2,3),(0,2,1,3),(0,3,1,2))
def two_all(b,e,A,f,B):
    assert not(set(e)&set(f));checks=0
    for i,j,k,l in CYCLES:
        P=[tuple(sorted((i,j))),tuple(sorted((j,k)))];R=[tuple(sorted((i,l))),tuple(sorted((l,k)))];assert not(e in P and f in P)and not(e in R and f in R)
        def ranges(edges):
            if e in edges:V=A;v=e
            elif f in edges:V=B;v=f
            else:return [path(*(b[x]for x in edges),Q)]
            return [path(*(t if x==v else b[x]for x in edges),Q)for t in V]
        p,r=ranges(P),ranges(R);checks+=len(p)+len(r)
        maxlo=lambda a:max((z[0]for z in a),key=cmp_to_key(cmp))
        minhi=lambda a:min((z[1]for z in a),key=cmp_to_key(cmp))
        if cmp(maxlo(p),minhi(r))>0 or cmp(maxlo(r),minhi(p))>0:return False,checks
    return True,checks
@lru_cache(None)
def star_pair(h,k):
    f=canon(((h,k),(0,0)));A=options(f)
    lo,hi=path((-5*h,-5*h),(-5*k,-5*k),Q)
    assert cmp(hi,(Q*Q//2,0,0))>0
    for l,u in A.values():assert cmp(lo,(u*Q,0,0))<=0 and cmp((l*Q,0,0),hi)<=0
    return len(A)

def main():
    counts={k:[0,0,0]for k in range(4)};patterns=masks();assert len(patterns)==462
    local=paths=0;contexts=set();details=[]
    for m in patterns:
        es=[(e,canon(flags(m,*e)))for e in EDGES if not m[I[e]]and any(a*b for a,b in flags(m,*e))]
        k=len(es);counts[k][0]+=1;b=box(m);opts=[options(f)for e,f in es];n=math.prod(map(len,opts));local+=sum(map(len,opts));counts[k][1]+=n;contexts.update(f for e,f in es)
        if k==0:ok=cycle_test(b,Q)
        elif k==1:
            e=es[0][0];ok=True
            for v in opts[0].values():b[e]=v;ok=ok and cycle_test(b,Q)
        elif k==2:ok,checks=two_all(b,es[0][0],opts[0].values(),es[1][0],opts[1].values());paths+=checks
        else:
            assert k==3
            marked=[(e,z)for e,z in zip(EDGES,m)if z];assert len(marked)==3 and set.intersection(*(set(e)for e,z in marked))
            for e,f in es:
                (h,j),=tuple((a,b)for a,b in f if a*b);assert star_pair(*sorted((h,j)))==len(options(f))
            ok=True
        assert ok,m;details.append([m,k,n]);counts[k][2]+=int(not ok)
    # Nontrivial control: a previously published rank-two-only exclusion.
    b={(0,1):(-Q,Q//2),(2,3):(-Q,Q//2),(0,2):(-8000,-8000),(0,3):(-8000,-8000),(1,2):(-8000,-8000),(1,3):(5000,5000)}
    assert not cycle_test(b,Q) and not two_all(b,(0,1),[b[0,1]],(2,3),[b[2,3]])[0]
    assert [counts[i][0]for i in range(4)]==[28,21,357,56]
    assert [counts[i][1]for i in range(4)]==[28,1501,2920292,30849379] and local==74399
    result={'mask_counts':counts,'active_tuples':sum(counts[k][1]for k in (1,2,3)),'local_options':local,'two_anchor_path_endpoint_evaluations':paths,'distinct_flag_contexts':len(contexts),'negative_controls':1,'details':details}
    Path('RESULT.json').write_text(json.dumps(result,indent=2)+'\n');print({k:v for k,v in result.items()if k!='details'},flush=True)
    # Independent global cut sweep: equality of exact local vector -> upper maps.
    G=[(math.ceil(Q*u),S)for l,u,S in cells(sorted(T))];matched=0
    for f in sorted(contexts):
        g={};ctx=context(f)
        for u,S in G:
            if allowed(f,u):
                v=vector(ctx,S);g[v]=max(g.get(v,-Q),u)
        assert g=={v:u for v,(l,u)in options(f).items()},f
        matched+=len(g)
    result['global_sweep']={'cells':len(G),'contexts':len(contexts),'exact_vector_upper_comparisons':matched,'discrepancies':0}
    Path('RESULT.json').write_text(json.dumps(result,indent=2)+'\n');print(result['global_sweep'],flush=True)
if __name__=='__main__':main()
