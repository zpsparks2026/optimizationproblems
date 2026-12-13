"""Exact A/B two-port path certificate. Python 3, assertions enabled.
Uses pinned own verify.py for Lu price inequalities; no competitor code.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
import json
import verify as v
R=v.R; b=v.b; f=v.f; Q=10**40; n=28; dim=994
T=sorted(set(map(v.ht,v.live))); idx={h:i for i,h in enumerate(T)}
H={1:(1,1,1,2,2,2),2:(2,2,2,1,1,1)}
def step(r,k):
    i,j=v.src(r),v.dst(r)
    return (1-j,1-i) if k else (i,j)
def score(r,k,q):
    i,j=v.src(r),v.dst(r); p=3*(i+j)-2; h=1-b(r,4)
    z=abs(i-j)-2*h*(i+j-1); d=i-j
    return (3*z if k else 4*p-2*d) if q==1 else (4*p if k else 3*z-4*d)
def finite():
    verts=list(product((0,1),repeat=3)); edges=[]; heads={1:set(),2:set()}
    for k in (0,1):
        for t in product(R,repeat=3):
            if v.witness(*t)&252: continue
            a,c=zip(*(step(r,k) for r in t)); edges.append((k,t,a,c))
    reach={(a,a) for a in verts}|{(a,c) for k,t,a,c in edges}
    for u in verts:
        reach|={(a,c) for a in verts for c in verts if (a,u) in reach and (u,c) in reach}
    count=0
    for k,t,a,c in edges:
        if (c,a) not in reach: continue
        s=sum(a); z=sum(c)
        assert s==z or {s,z}<={0,3}
        if s in (0,3): assert len(set(t))==1
        else:
            assert all(r in v.live for r in t)
            assert sum(score(r,k,s) for r in t)<=0
            if k==0: heads[s].add(tuple(sorted(idx[v.ht(r)] for r in t)))
        count+=1
    assert all(sum(H[q][j] for j in t)>0 for q in (1,2) for t in heads[q])
    assert all(any(sum(0 for j in t)<=0 for t in heads[q]) for q in (1,2))
    return {'compatible_edges':len(edges),'cyclic_edges':count,'head_triples':{q:sorted(h) for q,h in heads.items()}}
def matrix(X,Y,upper,loss=0,reverse=False):
    A=X/f**7; B=(64+Y)/f**7
    M=[]
    def rnd(x): return (x+Q-1)//Q if upper else x//Q
    for s,t in product(range(2),repeat=2):
        trans=[]
        for p in range(n):
            om=2 if p==14 else 5 if p==27 else None
            groups=defaultdict(int)
            for r in R:
                if loss and r not in v.live: continue
                if p==14 and b(r,2)!=s or p==27 and 1-b(r,5)!=t: continue
                j=sum(b(r,i) for i in (2,3,5,6,7) if i!=om)
                w=A**j*B**(5-(om is not None)-j)*F(2-b(r,4))/f
                w=(w.numerator*Q+(w.denominator-1 if upper else 0))//w.denominator
                a,c=step(r,p>=14)
                h=idx[v.ht(r)] if loss and p==0 else -1
                g=score(r,p>=14,loss) if loss else 0
                if reverse: a,c=c,a
                groups[a,c,h,g]+=w
            trans.append(groups)
        dp={(a,a,-1,0):Q for a in (0,1)}
        for groups in (reversed(trans) if reverse else trans):
            nd=defaultdict(int)
            for (a,c,h,g),w in groups.items():
                for (start,port,head,total),z in dp.items():
                    if port==a: nd[start,c,h if h>=0 else head,total+g]+=z*w
            dp={k:rnd(z) for k,z in nd.items() if rnd(z)}
        M.append(sum(z for (a,c,h,g),z in dp.items() if a==c and (not loss or g<H[loss][h])))
    return M
def cmp(M,target):
    a,b,c,d=M; h=(F(target)/f)**dim*Q
    if h<=max(a,d) and (h<max(a,d) or b*c>0): return 1
    k=(h-a)*(h-d)-b*c
    return 1 if k<0 else -1 if k>0 and h>max(a,d) else 0
ROUNDS=[
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),
 ('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884')]
def main():
    law=finite(); out=[]; t=F('1.00001'); controls=2
    assert F(ROUNDS[1][0])<F(ROUNDS[0][2])
    for seed,params,target in ROUNDS:
        tests,X,Y=v.pricecheck(seed,params);assert all(tests)
        for i in range(4):
            p=list(map(F,params));p[i]*=F(1001,1000)
            assert not all(v.pricecheck(seed,p)[0]);controls+=1
        for rev in (False,True):
            all0=matrix(X,Y,False,reverse=rev)
            l1=matrix(X,Y,True,1,rev);l2=matrix(X,Y,True,2,rev)
            L=[a-b-c for a,b,c in zip(all0,l1,l2)]
            U=matrix(X*t**(-718),Y*t**9,True,reverse=rev)
            V=matrix(X*t**6,Y*t**(-137),True,reverse=rev)
            assert min(L+U+V)>0
            assert cmp(L,target)==1 and cmp(U,target)==cmp(V,target)==-1
            assert cmp(L,'2.22970')!=1 and cmp(U,'2.228')!=-1 and cmp(V,'2.228')!=-1;controls+=3
            out.append(dict(seed=seed,params=params,target=target,reverse=rev,price_tests=tests,unrestricted_lower=all0,loss1_upper=l1,loss2_upper=l2,main_lower=L,tail1_upper=U,tail2_upper=V))
            print('PASS',seed,target,'reverse',rev,flush=True)
    json.dump(dict(claim='Lambda > '+ROUNDS[-1][2],dimension=dim,scale=Q,finite=law,negative_controls=controls,rounds=out),open('alternating_exact.json','w'),indent=2)
if __name__=='__main__':main()
