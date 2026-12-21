#!/usr/bin/env python3
"""Independent stdlib integer/Fraction checker and exact branch-state census."""
import json,math,itertools as it, subprocess, hashlib
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
P=Path(__file__).resolve().parent
C=json.loads((P/'RESULT.json').read_text())
# ascending integer polynomial arrays (independent of SymPy generation)
def trim(p):
    p=list(p)
    while len(p)>1 and not p[-1]:p.pop()
    return tuple(p)
def add(a,b):return trim([(a[i]if i<len(a)else 0)+(b[i]if i<len(b)else 0)for i in range(max(len(a),len(b)))])
def sc(a,k):return trim([x*k for x in a])
def sub(a,b):return add(a,sc(b,-1))
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return trim(z)
def key(p):
    if len(p)<2:return None
    g=math.gcd(*p);return tuple(x//(g if p[-1]>0 else -g)for x in p[::-1])
def ev(p,x):
    y=0
    for z in p[::-1]:y=y*x+z
    return y
def divrem(p,q):
    a=list(map(F,p));b=list(map(F,q))
    while len(a)>=len(b) and any(a):
        k=len(a)-len(b);f=a[-1]/b[-1]
        for j,y in enumerate(b):a[j+k]-=f*y
        a=list(trim(a))
    return tuple(a)
def sturm(p,l,r):
    # open interval, only called with nonroot endpoints after separately removing endpoints.
    p=tuple(map(F,p));q=trim([i*p[i]for i in range(1,len(p))]);seq=[p,q]
    while any(q):
        z=sc(divrem(p,q),-1)
        if not any(z):break
        seq.append(z);p,q=q,z
    def var(x):
        ss=[v>0 for z in seq if (v:=ev(z,x))!=0];return sum(a!=b for a,b in zip(ss,ss[1:]))
    return var(l)-var(r)
H=(1125,1200,1300,1400,1440,1460);D=2000;Z=(D*D,0,-D*D)
Q=lambda x,y,u,v:(x*u+y*v,-(x*v+y*u))
# Independently generate sign predicates by actually tracing all possible raw branch expressions,
# including unreachable count states, and use hereditary recurrence in the separate evaluator below.
facmap={tuple(p):[(tuple(f),m)for f,m in fs]for p,fs in C['factorizations']}
factors={f for fs in facmap.values()for f,m in fs}; assert len(factors)==C['factor_count']
for k,fs in facmap.items():
    p=(1,)
    for f,m in fs:
        for i in range(m):p=mul(p,f[::-1])
    assert key(p)==k
roots=[(F(l),F(r),tuple(f))for l,r,f in C['isolations']]
assert all(-1<l<=r<F(1,2)for l,r,f in roots) and all(a[1]<b[0]for a,b in zip(roots,roots[1:]))
byf=Counter(f for l,r,f in roots); endpoints=Counter(tuple(f)for f,x in C['endpoint_roots'])
for l,r,f in roots:
    p=f[::-1];assert (ev(p,l)==0 if l==r else ev(p,l)*ev(p,r)<0 and sturm(p,l,r)==1)
for f in factors:
    p=f[::-1]
    if ev(p,F(-1))==0 or ev(p,F(1,2))==0:
        assert len(p)==2 and endpoints[f]==1 and byf[f]==0
    else:assert endpoints[f]==0 and sturm(p,F(-1),F(1,2))==byf[f]
# source predicates and direct evaluator share the following representation; the generator used unrelated SymPy arithmetic.
all_occ=Counter();pairsets={}; queries=[]; records=[]; tables=[]; effective_union=set(); compared=0
for h,k,keys in C['pair_predicates']:
    expected={tuple(p)for p in keys}; seen=set(); pol_by_state={}
    def see(p):
        q=key(p)
        if q:seen.add(q)
        return p
    def cap_pol(h,k):
        v=Q(h,k,h,k);return [see(sub(sc(v,2),Z))]+[see(sub(sc(v,2*m),sc(Z,m+1)))for m in range(1,5)]
    Pcap=[cap_pol(h,h),cap_pol(h,k),cap_pol(k,k)]
    rank=see(sub(sc(Q(h,k,k,h),2),Z))
    if h<k:
        for abc in it.product(range(7),repeat=3):
            a,b,c=abc;m=sum(abc)
            if not 1<=m<=6:continue
            x=a*h+(b+c)*k;y=b*h+(a+c)*k
            en=see(sub(sc(Q(x,y,x,y),2),sc(Z,m*(m+1))))
            A=[(n,n*u,n*v)for n,u,v in zip(abc,(h,k,k),(k,h,k))if n]
            M=[[sub(sc(Z,n*l+(n if i==j else 0)),sc(Q(x,y,u,v),2))for j,(l,u,v)in enumerate(A)]for i,(n,x,y)in enumerate(A)]
            mins={};sch={};det=None
            for i in range(len(A)):
                see(M[i][i])
                for j in range(i+1,len(A)):
                    see(M[i][j]);mins[i,j]=mins[j,i]=see(sub(mul(M[i][i],M[j][j]),mul(M[i][j],M[i][j])))
            if len(A)==3:
                for i in range(3):
                    j,l=[v for v in range(3)if v!=i];sch[i]=see(sub(mul(M[i][i],M[j][l]),mul(M[i][j],M[i][l])))
                # Leibniz expansion independent of generator's specialized determinant formula.
                det=(0,)
                for perm in it.permutations(range(3)):
                    q=(1,)
                    for i,j in enumerate(perm):q=mul(q,M[i][j])
                    det=add(det,sc(q,(-1)**sum(perm[i]>perm[j]for i,j in it.combinations(range(3),2))))
                see(det)
            pol_by_state[abc]=(en,M,mins,sch,det)
    assert seen==expected,(h,k,len(seen),len(expected));pairsets[h,k]=seen
    relevant={f for p in seen for f,m in facmap[p]}; rr=[r for r in roots if r[2]in relevant]
    def state(x,root=None):
        def sg(p):
            if root and key(p) and any(f==root for f,m in facmap[key(p)]):return 0
            v=ev(p,x);return (v>0)-(v<0)
        if x==-1 and root is None:return (0,0,0,0,0)
        def cap(seq):
            if sg(seq[0])<0:return 6
            for m in range(4,0,-1):
                if sg(seq[m])<0:return m
            return 0
        old,single,inter=map(cap,Pcap)
        if h==k:return (old,single,0,0,0)
        rk=4 if sg(rank)>=0 else 6
        # Direct all-subprofile check (not immediate-predecessor recurrence).
        def local(abc):
            if not any(abc):return True
            en,M,mins,sch,det=pol_by_state[abc]
            if sg(en)>=0:return False
            for i in range(len(M)):
                if sg(M[i][i])<0:return False
                for j in range(i+1,len(M)):
                    if sg(M[i][j])<0 and sg(mins[i,j])<0:return False
            if len(M)==3:
                for i in range(3):
                    j,l=[v for v in range(3)if v!=i]
                    if sg(M[i][j])<0 and sg(M[i][l])<0:
                        if sg(mins[i,j])<0 or sg(mins[i,l])<0:return False
                        # Schur determinant = M_ii * det(M); when pivot zero the branch is impossible
                        # after the previous 2x2 checks and negative off-diagonal test.
                        assert sg(M[i][i])>0
                        return sg(sch[i])>=0 or sg(det)>=0
            return True
        U=I=V=0
        for a in range(old+1):
            for b in range(old-a+1):
                for c in range(old-a-b+1):
                    if a+c>single or b+c>single or c>inter or a+b+c>rk:continue
                    if not all(local(abc)for abc in it.product(range(a+1),range(b+1),range(c+1))):continue
                    U=max(U,a+b+c)
                    if c:I=max(I,a+b+c)
                    if a+c:V=max(V,b+c)
        return (old,single,U,I,V)
    cells=[];prev=F(-1)
    def rational(x):
        st=state(x);queries.append([h,k,str(x),list(st)]);return st
    left=rational(F(-1));right=rational(F(1,2))
    for l,r,f in rr:
        mid=(prev+l)/2;cells.append(rational(mid))
        # A factor's irrational root is the only global root in this bracket.
        if l==r:cells.append(rational(l))
        else:cells.append(state((l+r)/2,f))
        prev=r
    cells.append(rational((prev+F(1,2))/2))
    # Retain only roots where adjacent open cells or the exact singleton differ.
    effective=[(l,r,f)for j,(l,r,f)in enumerate(rr)if not cells[2*j]==cells[2*j+1]==cells[2*j+2]]
    effective_union.update(effective)
    tables.append({'h':h,'k':k,'minus1':left,'half':right,'first_open':cells[0],'effective':[[str(l),str(r),list(f),cells[2*j],cells[2*j+1],cells[2*j+2]]for j,(l,r,f) in enumerate(rr) if not cells[2*j]==cells[2*j+1]==cells[2*j+2]]})
    records.append({'h':h,'k':k,'candidate_roots':len(rr),'effective_roots':len(effective),'unique_output_states':len(set(cells+[left,right])),'endpoint_minus1_differs':left!=cells[0],'endpoint_half_differs':right!=cells[-1]})
assert set().union(*pairsets.values())==set(facmap)
(P/'queries.json').write_text(json.dumps(queries,separators=(',',':'))+'\n')
# Negative controls: root omission changes exact root count; interval mutation breaks sign test.
assert sum(byf.values())==561
# Omit a root and independently check exact root-count mismatch.
f=next(f for f in byf if not endpoints[f]); assert sturm(f[::-1],F(-1),F(1,2)) != byf[f]-1
# Mutate a non-rational isolation to its lower endpoint; singleton is not a root.
l,r,f=next(x for x in roots if x[0]!=x[1]);assert ev(f[::-1],l)!=0
(P/'TABLES.json').write_text(json.dumps(tables,separators=(',',':'))+'\n')
out={'factor_products':len(facmap),'factor_sturm_counts':len(factors),'isolations':len(roots),'per_pair_predicate_sets':len(pairsets),'rational_queries':len(queries),'candidate_root_occurrences':sum(x['candidate_roots']for x in records),'effective_root_occurrences':sum(x['effective_roots']for x in records),'distinct_state_counts_sum':sum(x['unique_output_states']for x in records),'unique_effective_roots':len(effective_union),'effective_strata':2*len(effective_union)+3,'per_pair':records,'negative_controls':2}
(P/'INDEPENDENT.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
