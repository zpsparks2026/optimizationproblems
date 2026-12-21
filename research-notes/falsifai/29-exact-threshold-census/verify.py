#!/usr/bin/env python3
"""Standalone integer verifier for the fixed-43 eight-threshold quartet census.
No third-party inputs, packages, floating-point calculation, or optimizer needed.
"""
import base64, gzip, hashlib, itertools as it, json, math, sys, zlib
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parent
D=5000
B=(2500,-2505,-2750,-3000,-3500,-4312,-4350,-4750,-4950,-5000)
E=tuple(it.combinations(range(4),2));ix={e:i for i,e in enumerate(E)}
perms=[tuple(ix[tuple(sorted((p[i],p[j])))]for i,j in E)for p in it.permutations(range(4))]
triangles=[tuple(ix[e]for e in it.combinations(s,2))for s in it.combinations(range(4),3)]
lo=B[1:];hi=B[:-1]
def orbit(c):return {tuple(c[i]for i in p)for p in perms}
def category(z,d):return tuple(sum(x*D<=t*d for t in B[1:-1])for x in z)
def tri_ok(c):
    # D^4 times the determinant evaluated at every possible edge optimum.
    if all(lo[j]<=0<=hi[j]for j in c):return True
    for k in range(3):
        i,j=[v for v in range(3)if v!=k]
        if lo[c[i]]<=0<=hi[c[i]] and lo[c[j]]<=0<=hi[c[j]]:return True
        for x,y in it.product((lo[c[i]],hi[c[i]]),(lo[c[j]],hi[c[j]])):
            z=max(D*lo[c[k]],min(D*hi[c[k]],x*y))
            if D**4+2*x*y*z-(x*x+y*y)*D**2-z*z>=0:return True
    return False

def bareiss(a):
    a=[list(r)for r in a];s=1;prev=1;n=len(a)
    for k in range(n-1):
        if a[k][k]==0:
            j=next((j for j in range(k+1,n)if a[j][k]),None)
            if j is None:return 0
            a[k],a[j]=a[j],a[k];s=-s
        q=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                v=a[i][j]*q-a[i][k]*a[k][j];assert v%prev==0;a[i][j]=v//prev
        for i in range(k+1,n):a[i][k]=0
        prev=q
    return s*a[-1][-1]

def valid_witness(c,z,d):
    if d<=0 or len(z)!=6 or any(x < -d or 2*x>d for x in z) or category(z,d)!=c:return False
    G=[[d if i==j else z[ix[tuple(sorted((i,j)))]]for j in range(4)]for i in range(4)]
    return all(bareiss([[G[i][j]for j in s]for i in s])>=0 for r in range(1,5)for s in it.combinations(range(4),r))

def box_upper(c,terms):
    assert terms and all(w>0 and len(v)==4 and any(v)for w,v in terms)
    Q=[[sum(w*v[i]*v[j]for w,v in terms)for j in range(4)]for i in range(4)]
    return D*sum(Q[i][i]for i in range(4))+2*sum(Q[i][j]*(hi[k]if Q[i][j]>=0 else lo[k])for k,(i,j)in zip(c,E))

def vector_reject(c):
    # Independent integer enumeration of all small primitive directions.
    for v in V:
        if box_upper(c,[(1,v)])<0:return True
    return False
V=[]
for v in it.product(range(-2,3),repeat=4):
    nz=[x for x in v if x]
    if len(nz)>=3 and nz[0]>0 and math.gcd(*nz)==1:V.append(v)

def graph_ok(c):
    near={e for e,k in zip(E,c)if k>=5};strong={e for e,k in zip(E,c)if k>=6}
    deg={i:sum(i in e for e in near)for i in range(4)}
    return max(deg.values())<=2 and len(near)<=3 and not any(set(it.combinations(s,2))<=near for s in it.combinations(range(4),3)) and all(deg[i]==deg[j]==1 for i,j in strong)

def cover():
    tr={c:tri_ok(c)for c in it.combinations_with_replacement(range(9),3)}
    rem=set();ct=[0,0,0,0]
    for c in it.product(range(9),repeat=6):
        if not graph_ok(c):ct[0]+=1;continue
        if any(not tr[tuple(sorted(c[i]for i in t))]for t in triangles):ct[1]+=1;continue
        rem.add(c)
    kept=set()
    while rem:
        c=min(rem);o=orbit(c);assert o<=rem;rem-=o
        if vector_reject(c):ct[2]+=len(o)
        else:kept.add(c);ct[3]+=len(o)
    assert sum(ct)==9**6
    return kept,ct,sum(tr.values())

# Exact raw count-moment feature map: weights of ordered edge-pair coincidences.
T=(1,2,3,4,6,7,8)
A=((1,0,0,0,0,0,-1),(0,1,0,0,0,0,-1),(0,0,1,0,0,0,-1),(2,0,0,0,0,0,1),(1,0,0,0,0,1,0),(0,1,0,0,1,0,0),(0,0,2,0,1,0,0),(0,0,0,2,1,0,0),(1,0,0,0,1,0,0),(0,0,0,0,-1,0,0));bs=(17,6,3,78,51,40,61,26,51,-21)
def features(c):
    f=[[int(k>=t)for k in c]for t in T]
    a=[[sum(x*y for x,y in zip(row,col))for col in zip(*f)]for row in A];s=list(map(sum,a))
    def bil(x,y):
        same=sum(u*v for u,v in zip(x,y));dis=sum(x[i]*y[j]for i,e in enumerate(E)for j,g in enumerate(E)if not set(e)&set(g));return 602*same+12341*(sum(x)*sum(y)-same-dis)+493640*dis
    lin=[602*u-4*b for u,b in zip(s,bs)]
    def q(i,j):return bil(a[i],a[j])-602*(bs[i]*s[j]+bs[j]*s[i])+4*bs[i]*bs[j]
    L=lin+[q(i,j)for i,j in it.combinations(range(10),2)]+[q(i,i)-lin[i]for i in range(10)]
    H=[[4]+[602*sum(x)for x in f]]+[[602*sum(x)]+[bil(x,y)for y in f]for x in f]
    return L,H

def price(c,alpha,W):
    assert len(alpha)==65 and len(W)==8 and all(len(row)==8 for row in W) and all(W[i][j]==W[j][i]for i in range(8)for j in range(8))
    L,H=features(c);return sum(x*y for x,y in zip(alpha,L))+sum(W[i][j]*H[i][j]for i in range(8)for j in range(8))

def verify():
    # The shipped certificate is exact JSON; compressed transport is lossless.
    path=P/'certificate.json';raw=path.read_bytes() if path.exists() else zlib.decompress(base64.b64decode((P/'certificate.zlib.b64').read_text()))
    C=json.loads(raw);d=C['denominator'];w={tuple(c):z for c,z in C['witnesses']};ex={tuple(c):(t,u)for c,t,u in C['exclusions']}
    assert len(w)==len(C['witnesses']) and len(ex)==len(C['exclusions']) and not set(w)&set(ex)
    kept,ct,tri=cover();assert kept==set(w)|set(ex)
    assert all(valid_witness(c,z,d)for c,z in w.items())
    assert all(box_upper(c,t)==u<0 for c,(t,u)in ex.items())
    # Controls: corrupt coordinate, and reverse the strict exclusion sign.
    c,z=next(iter(w.items()));bad=z.copy();bad[0]=d;assert not valid_witness(c,bad,d)
    c,(terms,u)=next(iter(ex.items()));assert box_upper(c,terms)!=-u
    V=set();classes={};n=0
    for c in w:
        L,H=features(c);key=tuple(L+[H[i][j]for i in range(8)for j in range(i,8)])
        classes.setdefault(key,c);n+=len(orbit(c))
        for q in orbit(c):assert features(q)==(L,H)
    out={'physical_orbits':len(w),'physical_labelled_cells':n,'excluded_after_outer_cover':len(ex),'outer_orbits':len(kept),'outer_counts':ct,'triangle_types_allowed':tri,'exact_principal_minor_checks':15*len(w),'exact_box_exclusion_checks':len(ex),'physical_price_vectors':len(classes),'exact_relabel_checks':n,'certificate_sha256':hashlib.sha256(raw).hexdigest(),'negative_controls':2}
    print(json.dumps(out,indent=2));return w,out
if __name__=='__main__':
    w,out=verify()
    if len(sys.argv)>1:
        x=json.loads(Path(sys.argv[1]).read_text());a=list(map(F,x['alpha']));W=[list(map(F,r))for r in x['W']];m,c=max((price(c,a,W),c)for c in w);n,e=min((price(c,a,W),c)for c in w);print(json.dumps({'max':str(m),'max_code':c,'min':str(n),'min_code':e},indent=2))
