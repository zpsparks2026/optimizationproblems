#!/usr/bin/env python3
"""Source-bound integrated finite node map; exact finite controls, not a universal proof.
Usage: python3 verify_node_composition.py /path/to/pinned/FlagTable.lean
No third-party table bundled. Do not interpret sampled matrices as a rate estimate.
"""
import hashlib, itertools, json, random, re, sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

SOURCE_SHA = '735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52'

def require(x, msg):
    if not x: raise ValueError(msg)

def bits(v):
    while v:
        t = v & -v
        yield t.bit_length()-1
        v ^= t

def rref(vectors):
    d={}
    for v in vectors:
        while v:
            p=(v&-v).bit_length()-1
            if p in d: v ^= d[p]
            else: d[p]=v; break
    for p in sorted(d, reverse=True):
        for q in d:
            if q<p and (d[q]>>p)&1: d[q]^=d[p]
    return tuple(d[p] for p in sorted(d))

def piv(B): return tuple((v&-v).bit_length()-1 for v in B)

def pmask(B): return sum(1<<p for p in piv(B))

def span(vs):
    s={0}
    for v in vs: s |= {x^v for x in s}
    return frozenset(s)

WIDTH=(1,2,2,1,1)
BASE=(0,1,4,7,8)
RADIX=(2,5,5,2,2)
SUB={1:(frozenset({0}),frozenset({0,1})),2:(frozenset({0}),frozenset({0,1}),frozenset({0,2}),frozenset({0,3}),frozenset({0,1,2,3}))}

def source_tables(path):
    raw=Path(path).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==SOURCE_SHA,'source hash mismatch')
    nums=list(map(int,re.findall(r'\d+',raw.decode().split('def outgoing : Array ℕ := #[')[1].split(']')[0])))
    require(len(nums)==200,'wrong table size')
    edges=[]
    for idx,m in enumerate(nums):
        p=[]; a=idx
        for r,w in zip(RADIX,WIDTH): p.append(SUB[w][a%r]); a//=r
        p=tuple(p)
        for t in bits(m):
            j=max(j for j,k in enumerate(BASE) if k<=t)
            s=p[j]; w=WIDTH[j]
            q=SUB[w][t-BASE[j]+1] if len(s)==1 else SUB[w][-1]
            require(s<q and len(q)==2*len(s),'invalid selected edge')
            v=list(p);v[j]=q;edges.append((p,tuple(v)))
    require(len(edges)==114,'unexpected edge count')
    return make_table(edges,WIDTH),make_table([(dual_profile(q,WIDTH),dual_profile(p,WIDTH)) for p,q in edges],WIDTH[::-1])

def rev(v,n):
    # Fixed-width reversal including zero padding.
    return sum(1<<(n-1-j) for j in bits(v))

def dual_profile(p,W):
    return tuple(frozenset(rev(v,w) for v in range(1<<w) if all((v&u).bit_count()%2==0 for u in s)) for s,w in reversed(tuple(zip(p,W))))

def make_table(edges,W):
    inc=defaultdict(list); out=defaultdict(list)
    for p,q in edges: inc[q].append(p);out[p].append(q)
    def changed(p,q): return tuple(j for j in range(len(W)) if p[j]!=q[j])
    for d in (inc,out):
        for q,ps in d.items():
            require(1<=len(ps)<=2,'degree')
            require(len(changed(q,ps[0]))==1 and all(changed(q,p)==changed(q,ps[0]) for p in ps),'common block')
    return set(edges),inc,out,W

def profile(B,start,W):
    pp=list(zip(piv(B),B));q=[]; s=start
    for w in W:
        q.append(span((v>>s)&((1<<w)-1) for p,v in pp if s<=p<s+w));s+=w
    return tuple(q)

def start_of(B,h):
    require(h>=3 and len(B)>=h-3,'invalid level')
    return 0 if h==3 else piv(B)[h-4]+1

def dual_basis(B,n):
    P=piv(B); ps=set(P)
    D=[]
    for j in range(n):
        if j in ps: continue
        v=(1<<j)|sum(1<<p for p,w in zip(P,B) if (w>>j)&1)
        D.append(rev(v,n))
    return rref(D)

PLANES=tuple(c for c in itertools.combinations(range(8),4) if c[0]^c[1]^c[2]^c[3]==0)
require(len(PLANES)==14,'affine planes')
@lru_cache(None)
def code(b,k):
    if not 5<=k<=b-5: return ()
    return tuple(((1<<(k-4))-1)|sum(1<<(k-4+j) for j in c) for c in PLANES)

def sort_key(p): return tuple(sum(1<<u for u in s) for s in p)

def upper_reader(B,s,table,codewords):
    _,inc,out,W=table
    P=pmask(B)
    cs=[c for c in codewords if (P&c)==P and (P^c).bit_count()==1]
    require(len(cs)<=1,'ambiguous decoder')
    if not cs: return 0,'default'
    e=(P^cs[0]).bit_length()-1
    q=profile(B,s,W)
    prev=inc.get(q,[])
    if not prev: return 0,'default'
    j=next(j for j in range(5) if q[j]!=prev[0][j]); a=s+sum(W[:j]); w=W[j]
    if a<=e<a+w:
        p=list(q);p[j]=frozenset({0});p=tuple(p)
        nxt=sorted(out.get(p,[]),key=sort_key)
        if q not in nxt: return 0,'default'
        return nxt.index(q),'inside'
    candidates=[u for u in q[j] if all(u not in p[j] for p in prev)]
    if not candidates: return 0,'default'
    x=min(candidates); v=0
    for t,z in zip(piv(B),B):
        if a<=t<a+w and (x>>(t-a))&1: v ^= z
    require(((v>>a)&((1<<w)-1))==x,'canonical vector does not restrict to w')
    return (v>>e)&1,'outside'

def original_lower_reader(B,s,table,codewords):
    # Direct Gu Sec. 3.4, not the orthogonal-complement algorithm.
    _,inc,out,W=table
    P=pmask(B)
    cs=[c for c in codewords if (P&c)==c and (P^c).bit_count()==1]
    require(len(cs)<=1,'ambiguous delete-one decoder')
    if not cs: return 0,'default'
    e=(P^cs[0]).bit_length()-1
    p=profile(B,s,W); nxt=out.get(p,[])
    if not nxt:return 0,'default'
    j=next(j for j in range(5) if p[j]!=nxt[0][j]);a=s+sum(W[:j]);w=W[j]
    if a<=e<a+w:
        q=list(p);q[j]=frozenset(range(1<<w));q=tuple(q)
        prev=sorted(inc.get(q,[]),key=sort_key)
        if p not in prev:return 0,'default'
        return prev.index(p),'inside'
    forms=[v for v in range(1<<w) if all((v&u).bit_count()%2==0 for u in p[j]) and all(any((v&u).bit_count()%2 for u in q[j]) for q in nxt)]
    if not forms:return 0,'default'
    v=B[piv(B).index(e)]
    return (((v>>a)&min(forms)).bit_count()%2),'outside'

class Node:
    def __init__(self,b,cols,table,dual,stats):
        self.b=b;self.n=2*b+11;self.cols=cols;self.table=table;self.dual=dual;self.stats=stats
        self.good=len(rref(v&((1<<(2*b+4))-1) for v in cols))==b
        self.full=(1<<b)-1
        self.basis=lru_cache(None)(self.basis)
        self.edge=lru_cache(None)(self.edge)
        self.f=lru_cache(None)(self.f);self.g=lru_cache(None)(self.g);self.orig_f=lru_cache(None)(self.orig_f)
    def basis(self,X): return rref(self.cols[j] for j in bits(X))
    def edge(self,S,i):
        h=S.bit_count()
        if not self.good or h<3 or (S>>i)&1: return False
        U=S|(1<<i); A=self.basis(S);B=self.basis(U)
        s=start_of(A,h)
        if start_of(B,h)!=s: return False
        p=profile(A,s,WIDTH);q=profile(B,s,WIDTH)
        return (p,q) in self.table[0]
    def f(self,S):
        h=S.bit_count();A=self.basis(S);s=start_of(A,h)
        D=dual_basis(A,self.n);sd=self.n-s-7
        require(profile(D,sd,WIDTH[::-1])==dual_profile(profile(A,s,WIDTH),WIDTH),'reversed window mismatch')
        self.stats['actual_dual_window_checks']+=1
        if profile(D,s,WIDTH[::-1])!=dual_profile(profile(A,s,WIDTH),WIDTH):self.stats['wrong_window_mutant_detected']+=1
        C=tuple(rev(((1<<self.n)-1)^c,self.n) for c in code(self.b,h-1))
        return upper_reader(D,sd,self.dual,C)
    def orig_f(self,S):
        A=self.basis(S);h=S.bit_count()
        return original_lower_reader(A,start_of(A,h),self.table,code(self.b,h-1))
    def g(self,U):
        h=U.bit_count()-1;B=self.basis(U);s=start_of(B,h)
        return upper_reader(B,s,self.table,code(self.b,h+2))
    def nozero(self,X): return self.good and pmask(self.basis(X)) in code(self.b,X.bit_count())
    def onezero(self,S,i):
        if S.bit_count()<3:S=self.full^S^(1<<i)
        if not self.edge(S,i):return None
        U=S|(1<<i);f,_=self.f(S);g,_=self.g(U)
        return 1 if f==g else 2
    def mixed(self,X,i,j,lower):
        # Common-lower iff i,j in X; common-upper iff i,j outside X.
        if not self.nozero(X): return
        I,J=1<<i,1<<j
        if lower: S=X^I^J; T=S
        else: S=X|J;T=X|I
        c1=self.onezero(S,i);c2=self.onezero(T,j)
        self.stats['mixed_trials_nozero_admitted']+=1
        if c1 is None or c2 is None: return
        if lower:
            u1=S|I;u2=T|J;a,ka=self.g(u1);b,kb=self.g(u2);tag='L'
        else:
            a,ka=self.f(S);b,kb=self.f(T);tag='U'
            oa,oka=self.orig_f(S);ob,okb=self.orig_f(T)
            require(oa!=ob and oka==okb==ka,'direct and dual lower-reader separation mismatch')
            self.stats['original_lower_reader_separations']+=1
            self.stats['lower_bits_differ_but_both_separate']+=int(a!=oa)
        require(ka==kb and ka!='default','mixed branch not locally determined')
        require(a!=b and (c1+c2)%3==0,'mixed collision')
        self.stats[f'{tag}_{ka}']+=1
        self.stats[f'b{self.b}_{tag}_{ka}']+=1
        self.stats['constant_reader_mutant_collisions']+=1
    def cycles(self,A,i,j,k):
        if A.bit_count()<2:return
        self.stats['cycle_trials']+=1
        E=[self.edge(A|1<<i,j),self.edge(A|1<<j,k),self.edge(A|1<<k,i)]
        require(not all(E),'source-bound cyclic acceptance')
        if sum(E)>=2:self.stats['cycles_two_selected']+=1

def full_ternary_replay(M):
    # Independent from exceptional-column classification: enumerate actual words,
    # then check every same-sum pair by coordinatewise F3 completion.
    b=M.b;allbits=M.full;C={};groups=[[],[],[]]
    for P in range(1<<b):
        if M.nozero(P):C[P,0]=0
        for i in bits(allbits^P):
            c=M.onezero(P,i)
            if c is not None:C[P,1<<i]=c
    for (P,Z),c in C.items():
        groups[(2*P.bit_count()+Z.bit_count()-b)%3].append((P,Z,allbits^P^Z,c))
    M.stats['ternary_full_map_admitted_words']+=len(C)
    M.stats['ternary_full_map_matrices']+=1
    for group in groups:
        for i,(P,Z,N,c) in enumerate(group):
            for Q,Y,K,d in group[i+1:]:
                M.stats['ternary_same_sum_pairs']+=1
                T=(P&Q)|(Z&K)|(N&Y);W=(Z&Y)|(P&K)|(N&Q)
                e=C.get((T,W))
                if e is None:continue
                require((c+d+e)%3==0 and not c==d==e,'actual ternary node-law violation')
                M.stats['ternary_nontrivial_admitted_lines_times3']+=1

def small(b,rng,table,dual,stats,n):
    for matrix_index in range(n):
        M=Node(b,[rng.getrandbits(2*b+11) for _ in range(b)],table,dual,stats)
        require(M.good,'deterministic matrix rank failure')
        stats['small_full_rank_matrices']+=1
        # Exhaust all actual oriented edges and verify that their endpoint windows agree.
        for S in range(1<<b):
            if S.bit_count()<3:continue
            for i in bits(M.full^S):
                if M.edge(S,i):
                    U=S|(1<<i);stats['small_selected_edges']+=1
                    # one edge is reachable from its direct sign orientation; both endpoint readers local.
                    M.f(S);M.g(U)
        for X in range(1<<b):
            if M.nozero(X):
                stats['small_nozero_admitted']+=1
                for i,j in itertools.combinations(bits(X),2): M.mixed(X,i,j,True)
                for i,j in itertools.combinations(bits(M.full^X),2): M.mixed(X,i,j,False)
            if X.bit_count()>=2:
                for i,j,k in itertools.combinations(bits(M.full^X),3):
                    M.cycles(X,i,j,k);M.cycles(X,i,k,j)
        # All actual one-zero words with low plus counts must orient to the complement.
        for S in range(1<<b):
            if S.bit_count()>=3:continue
            for i in bits(M.full^S):
                T=M.full^S^(1<<i)
                require(M.onezero(S,i)==M.onezero(T,i),'orientation mismatch')
                stats['reverse_orientation_checks']+=1
        if matrix_index<3:full_ternary_replay(M)

def large(b,rng,table,dual,stats,n):
    for _ in range(n):
        M=Node(b,[rng.getrandbits(2*b+11) for _ in range(b)],table,dual,stats)
        require(M.good,'deterministic matrix rank failure')
        stats['large_full_rank_matrices']+=1
        for _ in range(60):
            X=rng.getrandbits(b)
            for lower in (True,False):
                pool=list(bits(X if lower else M.full^X))
                if len(pool)>=2:
                    i,j=rng.sample(pool,2);M.mixed(X,i,j,lower)
            pool=list(bits(M.full^X))
            if len(pool)>=3:
                i,j,k=rng.sample(pool,3);M.cycles(X,i,j,k)
        # explicit rank-deficient first R rows with independent suffix; must be empty even if full total rank.
        cols=M.cols[:];cols[-1]=cols[0]^(1<<(2*b+5));bad=Node(b,cols,table,dual,stats)
        require(len(rref(cols))==b and not bad.good and not bad.nozero(X) and not bad.edge((1<<5)-1,6),'rank-failure empty map')
        stats['bad_prefix_controls']+=1

if __name__=='__main__':
    tab,du=source_tables(sys.argv[1]);rng=random.Random(0x4A20261216);st=Counter()
    small(10,rng,tab,du,st,12)
    large(131,rng,tab,du,st,6)
    require(all(st[f'{a}_{k}']>0 for a in 'LU' for k in ('inside','outside')),'missing reader branch')
    print(json.dumps(dict(sorted(st.items())),indent=2))
