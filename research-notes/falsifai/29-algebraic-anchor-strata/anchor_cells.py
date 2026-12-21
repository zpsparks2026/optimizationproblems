#!/usr/bin/env python3
"""Exact algebraic partition for the pinned negative-anchor compiler. Not a global optimizer."""
from itertools import product,combinations
from math import gcd
from functools import reduce
from collections import Counter
import json, hashlib, time
from pathlib import Path
import sympy as s
T=s.Symbol('t'); H=(1125,1200,1300,1400,1440,1460); D=2000
P=s.Poly(D*D*(1-T*T),T,domain=s.ZZ)
Q=lambda x,y,u,v:s.Poly(x*u+y*v-(x*v+y*u)*T,T,domain=s.ZZ)
counts=Counter(); raw=set(); per_pair={}
def canonical(p):
    if p.is_zero or p.degree()==0:return None
    p=p.primitive()[1]
    if p.LC()<0:p=-p
    return tuple(map(int,p.all_coeffs()))
def collect(h,k):
    ps=set()
    def add(kind,p):
        counts[kind]+=1;z=canonical(p)
        if z: ps.add(z);raw.add(z)
    for a,b in ((h,h),(h,k),(k,k)):
        u=Q(a,b,a,b)
        add('ck_special',2*u-P)
        for m in range(1,5):add('ck_loop',2*m*u-(m+1)*P)
    add('rank',2*Q(h,k,k,h)-P)
    if h==k:return ps
    for a,b,c in product(range(7),repeat=3):
        m=a+b+c
        if not 1<=m<=6:continue
        x=a*h+(b+c)*k;y=b*h+(a+c)*k
        add('energy',2*Q(x,y,x,y)-m*(m+1)*P)
        A=[(n,n*u,n*v)for n,u,v in ((a,h,k),(b,k,h),(c,k,k))if n]
        M=[[(n*l+(n if i==j else 0))*P-2*Q(x,y,u,v)for j,(l,u,v)in enumerate(A)]for i,(n,x,y)in enumerate(A)]
        for i in range(len(A)):
            add('diag',M[i][i])
            for j in range(i+1,len(A)):
                add('offdiag',M[i][j]);add('minor2',M[i][i]*M[j][j]-M[i][j]**2)
        if len(A)==3:
            for i in range(3):
                j,k1=[v for v in range(3)if v!=i]
                add('schur_offdiag',M[i][i]*M[j][k1]-M[i][j]*M[i][k1])
            a,b,c=M[0];d,e=M[1][1:];f=M[2][2]
            # det Schur = pivot * det M; pivot sign is itself included.
            add('det3',a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b)
    return ps

def build():
    for i,h in enumerate(H):
        for k in H[i:]:per_pair[(h,k)]=collect(h,k)
    factors={}; facmap={}
    for coeffs in sorted(raw):
        p=s.Poly.from_list(coeffs,T,domain=s.ZZ); fs=s.factor_list(p)[1]
        prodp=s.Poly(1,T,domain=s.ZZ); ff=[]
        for f,m in fs:
            key=canonical(f);factors[key]=s.Poly.from_list(key,T,domain=s.ZZ);prodp*=f**m;ff.append((key,m))
        assert canonical(prodp)==coeffs;facmap[coeffs]=ff
    intervals=[]; endpoint=[]
    for key,p in sorted(factors.items()):
        # Isolate real roots exactly in closed [-1,1/2], then refine so all root intervals are disjoint.
        for (l,r),m in p.intervals(eps=s.Rational(1,10**15),inf=-1,sup=s.Rational(1,2)):
            assert m==1
            if l==r and l in (-1,s.Rational(1,2)):endpoint.append((key,str(l)));continue
            assert -1<l<=r<s.Rational(1,2)
            if l==r:assert p.eval(l)==0
            else:assert p.count_roots(l,r)==1 and p.eval(l)*p.eval(r)<0
            intervals.append((l,r,key))
    intervals.sort(); assert all(a[1]<b[0] for a,b in zip(intervals,intervals[1:])), 'overlapping isolations'
    # Verify independently with exact Sturm root counts for each factor, including those with no roots.
    expected=Counter(x[2]for x in intervals);expected.update(x[0]for x in endpoint)
    for key,p in factors.items():assert p.count_roots(-1,s.Rational(1,2))==expected[key],(key,expected[key])
    # Pair-specific partition sizes. No claim that every root changes a reachable state.
    pairs=[]
    for (h,k),ps in sorted(per_pair.items()):
        fs={f for p in ps for f,m in facmap[p]};nr=sum(expected[f]for f in fs)-sum(f in fs for f,x in endpoint)
        pairs.append({'h':h,'k':k,'predicates':len(ps),'factors':len(fs),'interior_roots':nr})
    out={'source_sha256':hashlib.sha256(Path(__file__).with_name('compiler.js').read_bytes()).hexdigest(),'predicate_occurrences':dict(counts),'unique_nonconstant_polynomials':len(raw),'factor_count':len(factors),'factor_degrees':dict(Counter(len(f)-1 for f in factors)),'interior_roots':len(intervals),'endpoint_roots':endpoint,'open_intervals':len(intervals)+1,'point_strata':len(intervals)+2,'total_strata':2*len(intervals)+3,'pair_stats':pairs,'isolations':[[str(l),str(r),list(key)]for l,r,key in intervals], 'factorizations':[[list(p),[[list(f),m]for f,m in fs]]for p,fs in facmap.items()], 'pair_predicates':[[h,k,[list(p)for p in sorted(ps)]]for (h,k),ps in sorted(per_pair.items())]}
    Path(__file__).with_name('RESULT.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items()if k not in ('isolations','factorizations','pair_predicates')},indent=2))
if __name__=='__main__':build()
