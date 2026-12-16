#!/usr/bin/env python3
"""Independent exact half-walk convolution; no external row table bundled."""
import argparse, bisect, hashlib, json, pathlib
from collections import defaultdict
RADIX_BITS = 208
MASK = (1 << RADIX_BITS) - 1
EXPECTED = '37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840'
def require(cond, msg):
    if not cond: raise ValueError(msg)
def bit(r,k): return (r >> k) & 1
def edges(rows,j,s,t,mut=''):
    for r in rows:
        if j==14 and bit(r,2)!=s: continue
        if j==27 and (bit(r,5) if mut=='uncomplemented' else 1-bit(r,5))!=t: continue
        i,jj=bit(r,0),1-bit(r,1)
        h=1-bit(r,4)
        P=3*(i+jj)-2
        Q=abs(i-jj)-2*h*(i+jj-1)
        marked=sum(bit(r,k) for k in (2,3,5,6,7)
                   if not ((j,k) in ((14,2),(27,5)) and mut!='retain_holes'))
        start,end,lo,hi=(i,jj,4*P-2*(i-jj),3*Q-4*(i-jj)) if j<14 else (1-jj,1-i,3*Q,4*P)
        yield start,end,lo,hi,marked,h,r==236 and mut!='no_blocker'
def half(rows, start, indices, s=None,t=None,mut=''):
    D={(start,0,0,False):1}
    for j in indices:
        by=[[],[]]
        for u,v,g,h,m,k,b in edges(rows,j,s,t,mut):
            by[u].append((v,g,h,RADIX_BITS*m+k,b))
        N=defaultdict(int)
        for (u,x,y,b),w in D.items():
            for v,g,h,shift,c in by[u]:
                N[v,x+g,y+h,b or c]+=w<<shift
        D=N
    return D
def summarize(D, end):
    plain={}; total=0
    for (v,x,y,b),w in D.items():
        if v!=end: continue
        total+=w
        if not b: plain[x,y]=w
    return plain,total
def suffix_query(B):
    if not B: return lambda x,y:0
    xs=sorted({x for x,y in B}); ys=sorted({y for x,y in B})
    xidx={x:i for i,x in enumerate(xs)}; yidx={y:i for i,y in enumerate(ys)}
    T=[[0]*(len(ys)+1) for _ in range(len(xs)+1)]
    for (x,y),v in B.items(): T[xidx[x]][yidx[y]]=v
    for i in range(len(xs)-1,-1,-1):
        for j in range(len(ys)-1,-1,-1):
            T[i][j]+=T[i+1][j]+T[i][j+1]-T[i+1][j+1]
    return lambda x,y:T[bisect.bisect_left(xs,x)][bisect.bisect_left(ys,y)]
def decode(v, n):
    require(v>=0,'negative packed polynomial')
    out=[]
    for _ in range(n): out.append(v & MASK); v >>= RADIX_BITS
    require(v==0,'excess degree'); require(sum(out)<=54**28,'total bound')
    return out
def split(rows,mut='',cells=None):
    AH={r:half(rows,r,range(14),mut=mut) for r in (0,1)}
    A={(r,m):summarize(AH[r],m) for r in (0,1) for m in (0,1)}
    ans={}; pairs=0; states=0
    for s,t in (cells if cells is not None else [(0,0),(0,1),(1,0),(1,1)]):
        B={m:half(rows,m,range(14,28),s,t,mut) for m in (0,1)}
        total=good=0
        for root in (0,1):
            for middle in (0,1):
                a,at=A[root,middle]; b,bt=summarize(B[middle],root)
                ap,bp=sum(a.values()),sum(b.values())
                total+=at*bt
                good+=at*bt-ap*bp
                query=suffix_query(b)
                L,H=(2+root,2-root) if mut=='threshold' else (1+root,2-root)
                for (x,y),w in a.items(): good+=w*query(L-x,H-y)
                pairs+=len(a)*len(b); states+=len(a)+len(b)
        n=141 if mut=='retain_holes' else 139
        ans[s,t]={'admitted':decode(good,n),'unrestricted':decode(total,n)}
    return ans,pairs,states
def main():
    p=argparse.ArgumentParser();p.add_argument('rows');p.add_argument('coefficients');p.add_argument('--controls',action='store_true');a=p.parse_args()
    rows=list(map(int,pathlib.Path(a.rows).read_text().split()))
    require(len(rows)==len(set(rows))==27 and all(0<=x<256 for x in rows),'row structure')
    raw=pathlib.Path(a.coefficients).read_bytes(); require(hashlib.sha256(raw).hexdigest()==EXPECTED,'coefficient source digest')
    original=json.loads(raw); reference={(v['in'],v['out']):{k:list(map(int,v[k])) for k in ('admitted','unrestricted')} for v in original['cells']}
    require(54**28 < 1<<RADIX_BITS,'radix too small')
    got,pairs,states=split(rows)
    require(got==reference,'independent split polynomial mismatch')
    result={'coefficient_sha256':EXPECTED,'radix_bits':RADIX_BITS,'exact_cells':4,'exact_coefficients':4*2*139,'nonblock_score_pair_products_avoided':pairs,'half_score_states':states,'cells':{str(k):{j:str(sum(vv)) for j,vv in v.items()} for k,v in got.items()}}
    if a.controls:
        rejected={}
        for mut in ('uncomplemented','threshold','no_blocker','retain_holes'):
            bad,_,_=split(rows,mut,cells=[(0,0)])
            rejected[mut]=bad[0,0]!=reference[0,0]
        require(all(rejected.values()),'mutation not rejected')
        result['negative_controls']=rejected
    print(json.dumps(result,sort_keys=True,indent=2))
if __name__=='__main__': main()
