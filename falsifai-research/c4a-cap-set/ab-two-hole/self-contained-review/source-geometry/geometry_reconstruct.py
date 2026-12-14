#!/usr/bin/env python3
"""Independent GPT local reconstruction from Lu arXiv:2611.30110v1 Appendix B.
Pass a 9x3 whitespace-delimited transcription of Table 4, without headers.
No source mask table is redistributed; no imported prior verifier.
"""
import sys,json,hashlib
from pathlib import Path
from collections import Counter,defaultdict,deque
from itertools import combinations
Q=3**7
POW=[3**i for i in range(7)]
DIG=[tuple((a//p)%3 for p in POW) for a in range(Q)]
def third(a,b): return sum(((-x-y)%3)*p for x,y,p in zip(DIG[a],DIG[b],POW))
def lines(A):
    return [(a,b,c) for a,b in combinations(sorted(A),2) if (c:=third(a,b))>b and c in A]
def degree(A,L):
    d=Counter(v for t in L for v in t);return {v:d[v] for v in A}
def coloring(A,L,zero,anchors):
    # A ternary line with no zero-colored point has all equal nonzero colors;
    # a line with exactly one zero has opposite nonzero colors. Two zeros impossible.
    G=defaultdict(list); c={v:0 for v in zero}
    for t in L:
        z=len(set(t)&zero); R=[v for v in t if v not in zero]
        assert z!=2
        if z==3:continue
        for a,b in combinations(R,2):
            sign=-1 if z else 1
            G[a].append((b,sign)); G[b].append((a,sign))
    for a,val in [*sorted(anchors.items()),*((v,1) for v in sorted(A-zero))]:
        if a in c:
            if a in anchors:assert c[a]==anchors[a]
            continue
        c[a]=val;q=deque([a])
        while q:
            x=q.popleft()
            for y,s in G[x]:
                want=c[x]*s
                if y in c: assert c[y]==want
                else: c[y]=want;q.append(y)
    assert set(c)==A and all(sum(c[v] for v in t)%3==0 for t in L)
    assert all(c[v]==val for v,val in anchors.items())
    return c
def fiber(c,v):return {a for a in c if c[a]==v}
def summary(A):
    L=lines(A);d=degree(A,L);return {'size':len(A),'lines':len(L),'degree_histogram':dict(sorted(Counter(d.values()).items()))}
def verify(table):
    assert len(table)==27 and all(0<=x<2**81 for x in table)
    T={81*i+k for i,x in enumerate(table) for k in range(81) if x>>k&1}
    assert len(T)==160
    # Small explicitly named auxiliary sets from Appendix B. User supplies Table 4.
    E={9,18,81,162};C={247,494,733,973,975,980,1222,1466,1706,1946,1948,1950}
    Dp={4,972,1952};Dm={8,976,1944}
    M=T|E|C|Dp|Dm;U=set(range(Q))-{third(a,b) for a in T for b in T}
    assert len(M)==182 and len(U)==200 and M.isdisjoint(U)
    assert all(third(a,b) not in U for a in M for b in M)
    UL=lines(U); ud=degree(U,UL);UI={v for v in U if ud[v]==0};UA=U-UI;UZ={v for v in UA if ud[v]==10}
    assert len(UL)==80 and len(UI)==64 and len(UZ)==8
    uc=coloring(UA,UL,UZ,{})
    assert [len(fiber(uc,k)) for k in (-1,0,1)]==[64,8,64]
    assert all({uc[v] for v in t}=={-1,0,1} for t in UL)
    ML=lines(M); mc=coloring(M,ML,E|C,{**dict.fromkeys(Dp,1),**dict.fromkeys(Dm,-1)})
    assert [len(fiber(mc,k)) for k in (-1,0,1)]==[83,16,83]
    assert Counter(tuple(sorted(mc[v] for v in t)) for t in ML)=={(-1,0,1):258,(0,0,0):8,(1,1,1):35,(-1,-1,-1):35}
    second={}
    for k,anchors in [(1,{4:-1,1952:0,972:1}),(-1,{8:-1,976:0,1944:1})]:
        A=fiber(mc,k);L=lines(A);d=degree(A,L);I={v for v in A if d[v]==0};B=A-I
        assert len(I)==24 and len(B)==59
        c=coloring(B,L,{v for v in anchors if anchors[v]==0},{v:w for v,w in anchors.items() if w})
        assert [len(fiber(c,j)) for j in (-1,0,1)]==[29,1,29]
        assert Counter(tuple(sorted(c[v] for v in t)) for t in L)=={(-1,0,1):13,(-1,-1,-1):11,(1,1,1):11}
        stars={}
        for j in (-1,1):
            R=fiber(c,j);RL=lines(R);rd=degree(R,RL);h=Counter(rd.values())
            assert h=={0:6,1:22,11:1}
            center=next(v for v in R if rd[v]==11)
            assert all(center in t for t in RL)
            ends=[tuple(v for v in t if v!=center) for t in RL];assert len({v for t in ends for v in t})==22
            stars[str(j)]=summary(R)
        second[str(k)]={'isolated':len(I),'fibers':[len(fiber(c,j)) for j in (-1,0,1)],'stars':stars}
    Z=fiber(mc,0);ZL=lines(Z);zd=degree(Z,ZL)
    assert Z==E|C and {v for v in Z if zd[v]==0}==E and len(ZL)==8
    proj=lambda v:(DIG[v][1]+DIG[v][6])%3
    assert Counter(map(proj,C))=={0:4,1:4,2:4}
    assert all({proj(v) for v in t}=={0,1,2} for t in ZL)
    return {'T0':summary(T),'M':summary(M),'U':summary(U),'two_marked_one_ordinary_ordered_pairs_excluded':len(M)**2,
            'ordinary_active_fibers':[len(fiber(uc,k)) for k in (-1,0,1)],'marked_fibers':[len(fiber(mc,k)) for k in (-1,0,1)],
            'second_level':second,'zero_fiber':summary(Z),'zero_projection_fibers':[4,4,4]}
def main():
    if not __debug__: raise SystemExit('assertions must be enabled')
    raw=Path(sys.argv[1]).read_text(); t=[int(x,16) for x in raw.split()];res=verify(t)
    rejects=0
    # Drop one actual seed point, add one absent point, and swap a pair (preserving size).
    a=next(i for i,x in enumerate(t) if x);i=(t[a]&-t[a]).bit_length()-1
    b=next(j for j,x in enumerate(t) if x!=(1<<81)-1);k=next(k for k in range(81) if not(t[b]>>k&1))
    for edits in [[(a,i)],[(b,k)],[(a,i),(b,k)]]:
        bad=t.copy()
        for j,l in edits:bad[j]^=1<<l
        try:verify(bad)
        except AssertionError:rejects+=1
        else:raise AssertionError('mutated table unexpectedly passed')
    canonical=' '.join(f'{x:x}' for x in t)
    res.update({'source':'Lu arXiv:2611.30110v1 Appendix B Table 4 (manually transcribed)','canonical_table_sha256':hashlib.sha256(canonical.encode()).hexdigest(),'negative_controls_rejected':rejects,'scope':'geometry only; no source node law, native receipt or human attestation'})
    print(json.dumps(res,indent=2,sort_keys=True))
if __name__=='__main__':main()
