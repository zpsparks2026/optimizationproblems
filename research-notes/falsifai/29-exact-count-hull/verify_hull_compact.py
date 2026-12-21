#!/usr/bin/env python3
"""Exact count-moment convex hull; requires the pinned census verify.py and certificate.
All proof checks are exact integer arithmetic; no numerical solver is needed.
"""
import json, itertools as it, sys, hashlib, base64, zlib, math
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/"29-exact-threshold-census"))
import verify as v
DECOMP=[(50,[0,1,232],[9,2,10],21),(51,[8,29,232],[39,1,39],79),(109,[0,2,334],[9,2,10],21),(111,[15,95,334],[39,1,39],79),(153,[0,3,378],[9,2,10],21),(156,[21,146,378],[39,1,39],79),(184,[0,4,391],[9,2,10],21),(188,[26,182,391],[39,1,39],79),(253,[232,233,334],[9,2,10],21),(283,[232,234,378],[9,2,10],21),(306,[232,235,391],[9,2,10],21),(347,[334,335,378],[9,2,10],21),(363,[334,336,391],[9,2,10],21),(384,[378,379,391],[9,2,10],21)]
I=list(it.combinations_with_replacement(range(8),2))
def independent(c):
    f=[[int(k>=t) for k in c] for t in (1,2,3,4,6,7,8)]
    H=[[4]+[602*sum(x) for x in f]]+[[602*sum(x)]+[0]*7 for x in f]
    for i,x in enumerate(f,1):
        for j,y in enumerate(f,1):
            same=sum(a*b for a,b in zip(x,y)); dis=sum(x[k]*y[5-k] for k in range(6))
            H[i][j]=12341*sum(x)*sum(y)-11739*same+481299*dis
    rows=[[-b,*a] for a,b in zip(v.A,v.bs)]
    lin=[sum(H[0][k]*a[k] for k in range(8)) for a in rows]
    def q(a,b):return sum(a[i]*H[i][j]*b[j] for i in range(8) for j in range(8))
    L=lin+[q(rows[i],rows[j]) for i,j in it.combinations(range(10),2)]+[q(a,a)-l for a,l in zip(rows,lin)]
    return L,H

def rank_mod(A,p=1000003):
    A=[[x%p for x in row] for row in A]; r=0
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k]; f=pow(A[r][j],-1,p); A[r]=[x*f%p for x in A[r]]
        for k in range(r+1,len(A)):
            f=A[k][j]
            if f:A[k]=[(x-f*y)%p for x,y in zip(A[k],A[r])]
        r+=1
    return r

def main():
    # Census completeness is inherited from the pinned proof; replay before use.
    w,_=v.verify(); D={}
    for c in w:
        L,H=independent(c);assert (L,H)==v.features(c)
        key=tuple(H[i][j] for i,j in I)
        if key in D:assert D[key]==tuple(L)
        else:D[key]=tuple(L)
    V=list(D); L=list(D.values()); assert len(V)==392 and len(set(zip(V,L)))==392
    removed={i for i,_,_,_ in DECOMP}; assert len(removed)==14
    for i,J,a,d in DECOMP:
        assert len(J)==len(a) and min(a)>0 and sum(a)==d and not removed.intersection(J)
        for X in (V,L):
            assert all(d*x==sum(k*X[j][t] for k,j in zip(a,J)) for t,x in enumerate(X[i]))
    path=P/'compact_separators.zlib.b64'
    raw=zlib.decompress(base64.b64decode(path.read_text()))
    cert=json.loads(raw);div=cert['divisors'];sep=cert['directions']
    assert div==[math.gcd(*col) for col in zip(*V)] and min(div)>0
    U=[tuple(x//d for x,d in zip(row,div)) for row in V]
    assert len(sep)==378 and {i for i,_,_ in sep}==set(range(392))-removed
    checks=0
    for i,z,m in sep:
        assert len(z)==36 and all(type(x) is int for x in z)
        a=sum(x*y for x,y in zip(U[i],z)); margins=[a-sum(x*y for x,y in zip(row,z)) for j,row in enumerate(U) if j!=i]
        assert min(margins)==m>0;checks+=len(margins)
    # Negative control: a reversed exposing functional cannot pass.
    i,z,m=sep[0];a=sum(x*y for x,y in zip(U[i],z));assert min(sum(x*y for x,y in zip(row,z))-a for j,row in enumerate(U) if j!=i)<0
    assert rank_mod(V)==36 and all(row[0]==4 for row in V)
    result={'distinct':392,'redundant':14,'vertices':378,'affine_dimension':35,'exact_decomposition_coordinate_checks':14*101,'exact_strict_separation_checks':checks,'min_integer_margin':min(m for _,_,m in sep),'separator_sha256':hashlib.sha256(raw).hexdigest(),'scope':'count-moment-only; never delete physical atoms from joint polynomial optimization'}
    print(json.dumps(result,indent=2));(P/'hull_result.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
