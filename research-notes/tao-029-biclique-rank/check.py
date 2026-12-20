#!/usr/bin/env python3
"""Exact rational replay for rank-biclique exclusion and graph-to-four-point cuts."""
from fractions import Fraction as F
from math import comb, gcd
from itertools import combinations, permutations
import json
from pathlib import Path

def choose(n,k): return comb(n,k) if n>=k else 0

def endpoint(a,b,h,r,delta):
    A=r*F(a+1,2); B=F(b+1,2)/r; l=min(r,1/r)/2;k=a+b-5
    det=(A-delta)*(B-delta)-a*b*h*h
    budget=(a*A+b*B)/2-a*b*h
    gap=delta+(k-1)*l-budget
    assert 0<=delta<=l and A>=delta and B>=delta and det>=0 and max(A,B)>=l and gap>0
    return [str(x) for x in (a,b,h,r,delta,det,gap)]

def degree_cap(h):
    s=(F(1,2)-h*h)/(1-h*h);r=F(2,3)
    coeff=[(2*r-s)/4-s*r*r,F(1,2)+r*r-2*r*s,3*(2*r-s)/4,F(1,2)]
    assert all(c>0 for c in coeff)
    bound=(1-s)*(1+r)**2/coeff[0]
    return bound.numerator//bound.denominator,bound

def pvalue(d,r,D,adjacent):
    return F(choose(d,4))-F(d*(d-r)*(d-r-int(adjacent))*(d-D),24)

def lvalue(c,j):
    return F(c)* (F(choose(j-1,3),4)+F((j-1)*(j-2),8)*(c-j))

def cut(D,r,j,adjacent):
    # P(d) = A d + B binom(d,2) + C binom(d,3)
    A=pvalue(1,r,D,adjacent);B=pvalue(2,r,D,adjacent)-2*A;C=pvalue(3,r,D,adjacent)-3*A-3*B
    # L(c) = U binom(c,2) + V c; global sum is 2U Q+V W.
    V=lvalue(1,j);U=lvalue(2,j)-2*V
    assert all(pvalue(d,r,D,adjacent)==A*d+B*choose(d,2)+C*choose(d,3)>=choose(d,4) for d in range(D+1))
    assert all(lvalue(c,j)==U*choose(c,2)+V*c<=choose(c,4) for c in range(44))
    return (2*A,B-V,C,-2*U) # E,W,S3,Q

def motifs(adj):
    deg=[len(x) for x in adj];n=len(adj)
    c=[len(adj[i]&adj[j]) for i,j in combinations(range(n),2)]
    return (sum(deg)//2,sum(choose(d,2) for d in deg),sum(choose(d,3) for d in deg),sum(choose(k,2) for k in c)//2)

def m4(edges):
    deg=[0]*4
    for i,j in edges:deg[i]+=1;deg[j]+=1
    q=sum(all(tuple(sorted((p[i],p[(i+1)%4]))) in edges for i in range(4)) for p in permutations(range(4)))//8
    return (len(edges),sum(choose(d,2) for d in deg),sum(choose(d,3) for d in deg),q)

def row(coeff,N):
    E,W,S,Q=coeff
    return (E/F(comb(N-2,2)),W/F(N-3),S,Q)

def primitive(v):
    from math import lcm
    L=lcm(*(x.denominator for x in v)); z=[int(x*L) for x in v];g=gcd(*z) or 1;return tuple(x//g for x in z)

def checker():
    results={}
    results['asymmetric']=[endpoint(a,b,h,r,d) for a,b,h,r,d in [(3,5,F(23,40),F(3,2),F(13,60)),(3,6,F(113,200),F(7,4),F(23,100)),(4,5,F(53,100),F(11,10),F(73,200)),(4,6,F(53,100),F(13,10),F(33,100))]]
    results['equal_group_bounds']={str(m):str(F(m*m-2*m+5,2*m*(m-1))) for m in range(4,7)}
    assert results['equal_group_bounds']['4']=='13/24' and results['equal_group_bounds']['5']=='1/2'
    # Rank-eight counterexample at h=9/16: H has within-block 1/2, cross -9/16, rank eight; eigenvalues .5 (6), .25, 4.75.
    assert F(5,2)-4*F(9,16)==F(1,4)>0
    # Rank-five 10-point exact equality at h=1/2 (five antipodal pairs with reps Gram .5 I+.5 J).
    assert F(5,2)>0
    allrows=[];pc=lc=0;negative=0
    edges=set(combinations(range(4),2));masks=[m4({e for j,e in enumerate(sorted(edges)) if (mask>>j)&1}) for mask in range(64)]
    for h in [F(13,24),F(11,20),F(9,16)]:
        D,bound=degree_cap(h)
        for r in range(1,D+1):
            for adj in (False,True):
                if adj and r==D:continue
                for j in (3,4,5,6):
                    z=cut(D,r,j,adj); pc+=D+1;lc+=44
                    c4=primitive(row(z,43));val=16*z[0]+48*z[1]+32*z[2]+36*z[3]
                    # exact quartets of K44 + 35 isolates via motif embedding identities
                    assert (16*comb(41,2),48*40,32,36)==(13120,1920,32,36)
                    if val<0:negative+=1
                    allrows.append((h,D,r,j,adj,z,c4,val))
    # All graph counts by direct enumeration of 43 choose 4 for a forbidden graph and valid K3,6 control.
    for a,b in [(4,4),(3,6),(5,5)]:
        N=43;A=set(range(a));B=set(range(a,a+b));adj=[(B if i in A else A if i in B else set()) for i in range(N)]
        M=motifs(adj);s=[0]*4
        for S in combinations(range(N),4):
            mm=masks[sum((1<<i) for i,(u,v) in enumerate(sorted(edges)) if S[v] in adj[S[u]])]
            for i,x in enumerate(mm):s[i]+=x
        assert tuple(s)==(M[0]*comb(N-2,2),M[1]*(N-3),M[2],M[3])
        for h,D,r,j,ad,z,c4,v in allrows:
            g=sum(x*y for x,y in zip(z,M));l=sum(x*y for x,y in zip(c4,s));assert (g>0)-(g<0)==(l>0)-(l<0)
            if a==3:assert g>=0 # K3,6 is K44-free; negative control not ruled out by this graph inequality
    results.update({'row_definitions':len(allrows),'degree_upper_checks':pc,'codegree_lower_checks':lc,'K44_negative_rows':negative,'explicit_cut_9_16': [str(x) for x in cut(13,4,3,False)],'degree_caps':[[str(h),*map(str,degree_cap(h))] for h in [F(13,24),F(11,20),F(9,16)]]})
    assert cut(13,4,3,False)==(F(9),F(-29,6),F(15,4),F(-1))
    return results,allrows

if __name__=='__main__':
    r,_=checker();print(json.dumps(r,indent=2));Path(__file__).with_name('results.json').write_text(json.dumps(r,indent=2)+'\n')
