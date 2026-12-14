#!/usr/bin/env python3
"""Standalone citation-dependent two-hole cap-set certificate.
Exact integer polynomial trace, with only one directed rounding per row.
Uses printed catalogue masks and Lu Table 2; no imports of earlier verifiers.
Run: python3 check.py > results.json (assertions must be enabled).
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json

if not __debug__:
    raise SystemExit('Run with assertions enabled')
ROWS = (209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78)
BLOCK = 236
THRESH = ((1,1,1,2,2,2),(2,2,2,1,1,1))
TYPES = ((0,0,0,0),(0,0,3,1),(0,1,3,0),(1,0,2,1),(1,1,2,0),(1,1,4,1))
ETA = F(313436531305,10**12)
B = {144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS = (
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),
 ('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884'),
)
DIM = 994
F0 = F(5573,2500)
TILT = F(100001,100000)
S = 2**48
Q = S**28

def bit(r,j): return (r>>j)&1

def ports(r,layout): return bit(r,layout),1-bit(r,1-layout)

def typ(r):
    i,j=ports(r,0)
    return i,j,sum(bit(r,k) for k in (2,3,5,6,7)),1-bit(r,4)

def scores(r,layout):
    i,j,m,h=typ(r)
    p=3*(i+j)-2
    q=abs(i-j)-2*h*(i+j-1)
    d=i-j
    return (3*q,4*p) if layout else (4*p-2*d,3*q-4*d)

def local_law():
    rank={2:0,0:1,3:1,1:2}
    transitions=Counter()
    for layout in (0,1):
        for triple in product(ROWS,repeat=3):
            if any(sum(bit(r,k) for r in triple)==2 for k in range(2,8)):
                continue
            a,b=map(sum,zip(*(ports(r,layout) for r in triple)))
            transitions[a,b]+=1
            assert rank[a]<=rank[b]
            if rank[a]==rank[b]:
                if a in (0,3):
                    assert len(set(triple))==1
                else:
                    assert a==b and BLOCK not in triple
                    assert sum(scores(r,layout)[a-1] for r in triple)<=0
    assert set(typ(r) for r in ROWS if r!=BLOCK)==set(TYPES)
    assert min(v for group in THRESH for v in group)>0
    assert sum(transitions.values())==1614
    return {f'{a}->{b}':v for (a,b),v in sorted(transitions.items())}

def prices(seed,pars):
    z=F(seed);s,v,p,q=map(F,pars);beta=z/3
    assert 1<z<3 and min(s,v,p,q)>0
    def test(b,t,h):
        return h*h < beta*ETA*t*h+beta**2*ETA*F(B[b],10**12)
    D=12+44*s; N=48+2*D*v; x=(4+4*z)/N; y=F(1,16)
    U=beta*ETA*(3*x+180*y); V=beta*F(B[183],10**12)
    # Unnormalized third-child stage: a,b,c are the three nonzero entries.
    h=p**9*q**718
    a=beta*ETA*(3*V*U**2+178*y*U**3)
    b=beta*ETA*U**3
    c=beta*F(B[182],10**12)*U**3
    return (test(252,F(251,22),s**251),test(641,640/D,v**640),
            test(144,137*x+6*y,p**137*q**6),h*h<a*h+b*c),N*p,128*q

def trace_polynomial(X,Y,s,t,up,fail=None):
    """Trace of a product of integer Laurent-polynomial 2x2 matrices.
    For failure counts retain the first-row type and one score variable.
    All coefficients are exact integers: no intermediate rounding.
    """
    cache={}
    for deleted in (0,1):
        for j in range(6-deleted):
            for scalar in (0,1):
                w=(X/F0**7)**j*((64+Y)/F0**7)**(5-deleted-j)*F(2-scalar)/F0
                numerator=w.numerator*S
                cache[deleted,j,scalar]=(numerator+(w.denominator-1 if up else 0))//w.denominator
    dp={(0,0,-1,0):1,(1,1,-1,0):1}
    for pos in range(28):
        layout=int(pos>=14)
        omit=2 if pos==14 else 5 if pos==27 else None
        edge=[defaultdict(int),defaultdict(int)]
        for r in ROWS:
            if fail is not None and r==BLOCK: continue
            if pos==14 and bit(r,2)!=s:continue
            if pos==27 and 1-bit(r,5)!=t:continue
            a,b=ports(r,layout)
            j=sum(bit(r,k) for k in (2,3,5,6,7) if k!=omit)
            h=TYPES.index(typ(r)) if fail is not None and pos==0 else -1
            g=scores(r,layout)[fail] if fail is not None else 0
            edge[a][b,h,g]+=cache[int(omit is not None),j,bit(r,4)]
        out=defaultdict(int)
        for (start,a,h,g),value in dp.items():
            for (b,h1,g1),w in edge[a].items():
                out[start,b,h if h1==-1 else h1,g+g1]+=value*w
        dp=out
    return sum(v for (start,end,h,g),v in dp.items()
               if start==end and (fail is None or g<THRESH[fail][h]))

def matrix(X,Y,up,fail=None):
    return [trace_polynomial(X,Y,s,t,up,fail) for s,t in product((0,1),repeat=2)]

def relation(M,target):
    assert min(M)>0
    a,b,c,d=M
    H=Q*(F(target)/F0)**DIM
    if H<=max(a,d):return 1
    diff=(H-a)*(H-d)-b*c
    return 1 if diff<0 else -1 if diff>0 else 0

def main():
    local=local_law()
    assert F(ROUNDS[0][0]) < F('2.229206468135675727981404')
    assert F(ROUNDS[1][0])<F(ROUNDS[0][2])
    out=[]
    for seed,pars,target in ROUNDS:
        price,X,Y=prices(seed,pars)
        assert all(price)
        controls=0
        for i in range(4):
            bad=list(map(F,pars));bad[i]*=F(1001,1000)
            assert not all(prices(seed,bad)[0]);controls+=1
        un=matrix(X,Y,False)
        l1=matrix(X,Y,True,0);l2=matrix(X,Y,True,1)
        L=[a-b-c for a,b,c in zip(un,l1,l2)]
        U=matrix(X*TILT**(-718),Y*TILT**9,True)
        V=matrix(X*TILT**6,Y*TILT**(-137),True)
        assert (relation(L,target),relation(U,target),relation(V,target))==(1,-1,-1)
        assert relation(L,'2.22970')!=1
        assert relation(U,'2.228')!=-1 and relation(V,'2.228')!=-1
        controls+=3
        out.append(dict(seed=seed,target=target,price_checks=list(price),spectral_checks=[1,-1,-1],
                        negative_controls=controls,main_lower=[str(x) for x in L],
                        tail1_upper=[str(x) for x in U],tail2_upper=[str(x) for x in V]))
    print(json.dumps(dict(scale_per_row=str(S),scale_per_macro=str(Q),dimension=DIM,
                          compatible_transitions=local,rounds=out),indent=2))

if __name__=='__main__':main()
