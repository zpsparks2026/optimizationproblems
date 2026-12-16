#!/usr/bin/env python3
"""Verify new dual transport identities, not the original graph or rates.
Source table must be obtained lawfully from the immutable pin in PROOF.md.
"""
import hashlib, itertools, json, re, sys
from pathlib import Path

def ck(x,msg):
    if not x: raise RuntimeError(msg)

def rev(x,n):
    return int(f'{x:0{n}b}'[::-1],2)

def parity(x):return x.bit_count()&1

def perp(H,n):return frozenset(x for x in range(1<<n) if all(not parity(x&h) for h in H))

def dual(H,n):return frozenset(rev(x,n) for x in perp(H,n))

def rank(H):return len(H).bit_length()-1

def loc(H,bs):
    a=0; ans=[]
    for w in bs:
        ans.append(frozenset((x>>a)&((1<<w)-1) for x in H if x&((1<<a)-1)==0));a+=w
    return tuple(ans)

def dprof(p,bs):return tuple(dual(H,w) for H,w in zip(p,bs))[::-1]

def pivotmask(H):
    p=0
    for x in H:
        if x:p|=x&-x
    return p

def plus(H,v):return frozenset(H|{h^v for h in H})

raw=Path(sys.argv[1]).read_bytes()
ck(hashlib.sha256(raw).hexdigest()=='735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52','source digest')
bs=(1,2,2,1,1); n=sum(bs)
spaces=tuple(tuple(map(frozenset,([ [0],[0,1] ] if w==1 else [[0],[0,1],[0,2],[0,3],[0,1,2,3]]))) for w in bs)
prof=list(itertools.product(*spaces))
prof.sort(key=lambda p:sum(a*b for a,b in zip((s.index(v) for s,v in zip(spaces,p)),(1,2,10,50,100))))
masks=list(map(int,re.findall(r'\d+',raw.decode().split('def outgoing : Array ℕ := #[')[1].split(']')[0])))
ck(len(prof)==len(masks)==200,'source table shape')

def diff(p,q):
    ds=[i for i in range(len(p)) if p[i]!=q[i]]
    ck(len(ds)==1,'edge differs in one block');i=ds[0]
    ck(p[i]<q[i] and len(q[i])==2*len(p[i]),'edge rank inclusion');return i

edges=set()
for p,m in zip(prof,masks):
    valid={}
    for i in range(5):
        for q in spaces[i]:
            if p[i]<q and len(q)==2*len(p[i]):
                k=(0,1,4,7,8)[i]+(spaces[i].index(q)-1 if len(p[i])==1 else 0)
                ck(k not in valid,'edge slot collision');valid[k]=p[:i]+(q,)+p[i+1:]
    ck(m&~sum(1<<k for k in valid)==0,'invalid mask')
    edges.update((p,q) for k,q in valid.items() if m>>k&1)
ck(len(edges)==114,'source edge count')
dp={p:dprof(p,bs) for p in prof}; dps=set(dp.values())
ck(len(dps)==200,'profile dual bijection')
for p in prof: ck(dprof(dp[p],bs[::-1])==p,'profile involution')
de={(dp[q],dp[p]) for p,q in edges}
ck(len(de)==114,'dual edge bijection')
for p,q in edges:ck(diff(dp[q],dp[p])==4-diff(p,q),'dual direction')
# This verifies the incoming degree property needed by the one-sided lemma,
# which is not explicitly certified by the original rows_ok assertion.
def degrees(ps,es):
    inc={p:[] for p in ps};out={p:[] for p in ps}
    for p,q in es:out[p].append((q,diff(p,q)));inc[q].append((p,diff(p,q)))
    for M in (inc,out):
        for ds in M.values():ck(len(ds)<=2 and len({i for _,i in ds})<=1,'degree/block property')
    return inc,out
inc,out=degrees(prof,edges);di,do=degrees(dps,de)
for p in prof:
    ck(len(inc[p])==len(do[dp[p]]) and len(out[p])==len(di[dp[p]]),'degree swap')
# Actual binary spaces, not only abstract profiles. Enumerate each once;
# orthogonal complement by intersecting precomputed parity bitsets.
levels=[{frozenset((0,))}]
for d in range(n):levels.append({plus(H,v) for H in levels[-1] for v in range(1,1<<n) if v not in H})
ck([len(l) for l in levels]==[1,127,2667,11811,11811,2667,127,1],'subspace counts')
ortho_mask=[sum(1<<x for x in range(1<<n) if not parity(x&h)) for h in range(1<<n)]
rvs=[rev(x,n) for x in range(1<<n)]
def dfast(H):
    m=(1<<(1<<n))-1
    for h in H:m&=ortho_mask[h]
    return frozenset(rvs[x] for x in range(1<<n) if (m>>x)&1)
count=0; piv=0; local=0; double=0
for level in levels:
    for H in level:
        D=dfast(H); count+=1
        ck(rank(D)==n-rank(H),'dual rank')
        ck(dfast(D)==H,'double dual');double+=1
        ck(pivotmask(D)==rev(((1<<n)-1)^pivotmask(H),n),'pivot complement');piv+=1
        ck(loc(D,bs[::-1])==dprof(loc(H,bs),bs),'actual local image duality');local+=len(bs)
# Distance-four code transport at lower boundary, interior, upper boundary.
# All add/delete-one balls checked for collision, and the reversed-complement
# mapping of every neighbor checked. The symbolic proof is for every k.
planes=[p for p in itertools.combinations(range(8),4) if p[0]^p[1]^p[2]^p[3]==0]
ck(len(planes)==14,'plane count')
R=2*131+11;full=(1<<R)-1
revbits=[1<<(R-1-i) for i in range(R)]
def dualmask(x):
    y=full^x; z=0
    while y:
        bit=y&-y;z|=revbits[bit.bit_length()-1];y^=bit
    return z
codewords=0; neighbor_count=0
for k in (5,65,126):
    C={((1<<(k-4))-1)|sum(1<<(k-4+i) for i in p) for p in planes};DC={dualmask(x) for x in C}
    ck(len(C)==len(DC)==14,'code size');codewords+=len(C)
    ck(all((x^y).bit_count()>=4 for x,y in itertools.combinations(DC,2)),'dual distance')
    orig={}; dd={}
    for x in C:
        y=dualmask(x)
        for i in range(R):
            z=x^(1<<i); dz=y^revbits[i]
            ck(z not in orig and dz not in dd,'ambiguous one-error decoding')
            orig[z]=x;dd[dz]=y
            ck(dualmask(z)==dz,'add/delete duality');neighbor_count+=1
# Negative controls: a line not invariant under row reversal; wrong complement
# without reversal fails the actual pivot relation; distance-two code collision.
H=frozenset((0,1));D=dfast(H)
ck(pivotmask(D)!=((1<<n)-1)^pivotmask(H),'no reversal mutation')
ck(pivotmask(D)!=rev(pivotmask(H),n),'no complement mutation')
# Two constant-weight codewords 0011,0101 share deletion neighbor 0001.
ck((0b0011&0b0101)==0b0001 and (0b0011^0b0101).bit_count()==2,'distance two mutation')
print(json.dumps(dict(source_profiles=len(prof),source_edges=len(edges),dual_profiles=len(dps),dual_edges=len(de),edge_direction_checks=len(edges),degree_swap_checks=2*len(prof),actual_subspaces=count,double_duals=double,pivot_checks=piv,local_block_checks=local,codewords=codewords,one_error_neighbors=neighbor_count,controls=3),sort_keys=True,indent=2))
