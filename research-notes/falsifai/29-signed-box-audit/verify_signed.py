"""Exact supplemental control for the 2026-12-21 correlated-profile oracle.
Run: python verify_signed.py TABLES.json; no third-party modules.
TABLES.json reconstructed by the pinned algebraic-anchor-strata generator.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys,json,math
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=='48aa85a0b2910fa7115737e6c832bd062cd58880353b6bebb1b3058eac3cdee5'
T={(r['h'],r['k']):r for r in json.loads(raw)}
H=(1125,1200,1300,1400,1440,1460); C=(0,1,2,3,4,6);Q=10000
for r in T.values():
    r['effective']=[(F(l),F(u),tuple(p),a,b,c) for l,u,p,a,b,c in r['effective']]
O=[(kind,h,k,c) for kind in ('self','union','cross') for h in H for k in H if (h<=k if kind=='self' else h<k) for c in C]
N=[(kind,h,k,c) for kind in ('union','intersection','cross') for h in H for k in H if h<k for c in C]
assert len(O)==306 and len(N)==270
L={r:i for i,r in enumerate(O)}; R={r:306+i for i,r in enumerate(N)}
def local(hmax,kmax,S):
    out=[0]*576
    for i,j in ((hmax,kmax),(kmax,hmax)):
        for h,k in S:
            a=int(h<=i and k<=j);e=int(k<=i and h<=j)
            if not a+e:continue
            cu,ca,U,J,V=S[h,k];ix=a*e
            out[L['self',h,k,ca]]+=(ca-1)*a
            if h==k:continue
            out[L['union',h,k,cu]]+=(cu-1)*a
            out[L['cross',h,k,ca]]+=ca*a-ix
            out[R['union',h,k,cu]]+=(U-1)*a
            out[R['intersection',h,k,cu]]+=(J-1)*ix
            out[R['cross',h,k,ca]]+=V*a-ix
    return tuple((i,v)for i,v in enumerate(out)if v)
def options(hmax,kmax):
    keys=[(h,k)for h,k in T if h<=min(hmax,kmax) and k<=max(hmax,kmax)]
    roots=sorted({(l,u,p)for key in keys for l,u,p,*_ in T[key]['effective']})
    assert all(roots[i][1]<roots[i+1][0]for i in range(len(roots)-1))
    S={key:T[key]['first_open'] for key in keys};groups={};a,b=F(hmax,2000),F(kmax,2000)
    def add(lo,hi,v):
        d=a*b-hi
        if d>=0 and d*d>=(1-a*a)*(1-b*b):return
        l,u=math.floor(Q*lo),math.ceil(Q*hi)
        if v in groups:l,u=min(l,groups[v][0]),max(u,groups[v][1])
        groups[v]=(l,u)
    add(F(-1),F(-1),local(hmax,kmax,{k:T[k]['minus1']for k in keys}))
    last=F(-1)
    for l,u,p in roots:
        add(last,u,local(hmax,kmax,S))
        singular=S.copy(); following=S.copy()
        for key in keys:
            for ll,uu,pp,left,point,right in T[key]['effective']:
                if (ll,uu,pp)==(l,u,p):
                    assert S[key]==left
                    singular[key]=point;following[key]=right
        add(l,u,local(hmax,kmax,singular));S=following;last=l
    add(last,F(1,2),local(hmax,kmax,S))
    add(F(1,2),F(1,2),local(hmax,kmax,{k:T[k]['half']for k in keys}))
    return groups
specs=[(1125,1300,[(5,10),(11,5),(17,5),(131,5),(137,5),(221,6),(227,6),(311,5),(317,5),(491,6),(497,6)],(4926,5000)),(1125,1400,[(5,10),(11,5),(17,5),(22,3),(131,5),(137,5),(143,5),(221,6),(227,6),(232,4),(311,5),(317,5),(323,3),(491,6),(497,6),(502,4)],(4926,5000)),(1300,1400,[(2,2),(8,2),(128,2),(134,2),(140,1),(218,2),(229,1),(253,1),(271,1),(308,2)],(-878,-688))]
for h,k,v,expected in specs:
    group=options(h,k);assert group[tuple(v)]==expected
    print('group',h,k,len(group),expected)
U=[[10000,5000,5000,-5625],[5000,10000,-688,-6500],[5000,-688,10000,-7000],[-5625,-6500,-7000,10000]]
B=[[10000,4926,4926,-6000],[4926,10000,-878,-7000],[4926,-878,10000,-7200],[-6000,-7000,-7200,10000]]
h=[F(9,16),F(13,20),F(7,10)]
# Exhibit a positive definite matrix P <= U/Q entrywise (strict copositivity of U).
P=[[F(x,Q)for x in row]for row in U]
for j in (1,2):P[0][j]=P[j][0]=h[0]*h[j]
assert all(P[i][j]<=F(U[i][j],Q) for i in range(4)for j in range(4))
S=[[P[i][j]-h[i]*h[j]for j in range(3)]for i in range(3)]
assert S[0][1]==S[0][2]==0 and all(S[i][i]>0 for i in range(3))
det=S[1][1]*S[2][2]-S[1][2]**2
assert det==F(125991,6250000)>0
# Signed bound: choose U for nonnegative products and B for negative ones.
y=(1,-4,-4,-5)
value=sum(y[i]*y[j]*(U[i][j]if y[i]*y[j]>=0 else B[i][j])for i in range(4)for j in range(4))
assert value==-832
# A known physical box (D5 quartet) must never be rejected.
G=[[10000,0,0,0],[0,10000,0,0],[0,0,10000,0],[0,0,0,10000]]
assert sum(y[i]*y[j]*G[i][j]for i in range(4)for j in range(4))>0
print('Schur minor:',det,'signed upper numerator:',value)
