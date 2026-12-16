#!/usr/bin/env python3
"""Actual Lu alphabet recursive constructor; finite k<=2 test oracle only.
Supply the original Table 4 transcription separately. No third-party table bundled.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import hashlib, json, sys
from pathlib import Path
from collections import defaultdict, Counter
Q=2187
D=tuple(tuple((a//3**j)%3 for j in range(7)) for a in range(Q))

def need(test,msg):
    if not test: raise ValueError(msg)

def third(a,b): return sum((-(x+y)%3)*3**j for j,(x,y) in enumerate(zip(D[a],D[b])))
def lines(A):
    A=set(A)
    return [(a,b,c) for a,b in combinations(sorted(A),2) if (c:=third(a,b))>b and c in A]

def isolate(A):
    L=lines(A); used={a for t in L for a in t}
    return sorted(set(A)-used), sorted(used), L

def colors(A,L,Z,anchors):
    # Propagate signed equality/difference as two-colour graph constraints.
    A=set(A); Z=set(Z); C={z:0 for z in Z}; G=defaultdict(list)
    for t in L:
        rest=[a for a in t if a not in Z]
        need(len(rest)!=1,'two-zero line')
        for a,b in combinations(rest,2):
            sign=2 if len(rest)==2 else 1
            G[a].append((b,sign)); G[b].append((a,sign))
    for a in list(anchors)+sorted(A-Z):
        if a in C:
            need(a not in anchors or C[a]==anchors[a],'anchor conflict'); continue
        C[a]=anchors.get(a,1); stack=[a]
        while stack:
            u=stack.pop()
            for v,s in G[u]:
                c=C[u]*s%3
                if v in C: need(C[v]==c,'color conflict')
                else: C[v]=c; stack.append(v)
    need(set(C)==A and all(sum(C[v] for v in t)%3==0 for t in L),'nonadditive color')
    return C

def groups(C): return tuple(tuple(sorted(a for a,c in C.items() if c==i)) for i in range(3))

def scatter(k, positions, values):
    out=[None]*k
    for P,V in zip(positions,values):
        need(len(P)==len(V),'length')
        for j,a in zip(P,V):
            need(out[j] is None,'overlap'); out[j]=a
    need(all(a is not None for a in out),'missing coordinate'); return tuple(out)

# Exact product count is independently calculated before scatter. Deduplication is
# never used to conceal a collision: distinct records must have distinct outputs.
counts={}
def lift(name,k, C, words, builders):
    need(len(set(words))==len(words),'duplicate scalar words')
    out=set(); expected=0
    for w in words:
        need(len(w)==k and all(v in (0,1,2) for v in w),'word domain')
        pos=tuple(tuple(i for i in range(k) if w[i]==c) for c in range(3))
        caps=tuple(builders[c](len(pos[c])) for c in range(3))
        for c, cap in enumerate(caps):
            need(all(len(t)==len(pos[c]) and all(C.get(a)==c for a in t) for t in cap),'wrong physical fiber')
        expected+=len(caps[0])*len(caps[1])*len(caps[2])
        for vals in product(*caps):
            v=scatter(k,pos,vals); need(v not in out,'overlapping color records'); out.add(v)
    need(len(out)==expected,'product count mismatch')
    counts[f'{name}/lift/{k}']=expected
    return frozenset(out)

def add_isolated(name,k,I,active):
    out=set(); expected=0
    for j in range(k+1):
        cap=active(j)
        for pos in combinations(range(k),j):
            complement=tuple(i for i in range(k) if i not in pos)
            expected+=len(cap)*len(I)**len(complement)
            for a in cap:
                for b in product(I,repeat=len(complement)):
                    v=scatter(k,(pos,complement),(a,b)); need(v not in out,'overlapping isolated records');out.add(v)
    need(len(out)==expected,'isolation count mismatch')
    counts[f'{name}/isolated/{k}']=expected
    return frozenset(out)

def cartesian(A):
    return lambda k:frozenset(product(A,repeat=k))

def scalar_cap(k, C):
    for a,b in combinations(C,2):
        c=tuple((-x-y)%3 for x,y in zip(a,b))
        if c in C:return False
    return True

@lru_cache(None)
def weighted(k,x):
    # Deliberately small independent exhaustive oracle, not the huge finite-rate construction.
    need(k<=2,'control oracle limited to k<=2')
    V=tuple(product(range(3),repeat=k)); W=tuple(F(1,2)**sum(a!=0 for a in t)*x**t.count(0) for t in V)
    best=F(-1); ans=None
    for mask in range(1<<len(V)):
        C=frozenset(V[i] for i in range(len(V)) if mask>>i&1)
        v=sum((W[i] for i in range(len(V)) if mask>>i&1),F(0))
        if v>best and scalar_cap(k,C):best=v;ans=C
    need(ans is not None,'empty oracle');return ans

@lru_cache(None)
def mixed(k,x):
    # An adversarial choice of *valid* scalar cap with zero symbols in use.
    if k==0:return frozenset({()})
    if k==1:return frozenset({(0,),(1,)})
    need(k==2,'mixed control oracle limited to k<=2')
    V=tuple(product(range(3),repeat=2))
    C=[frozenset(w) for w in combinations(V,4) if all({t[j] for t in w}=={0,1,2} for j in range(2)) and scalar_cap(2,frozenset(w))]
    need(bool(C),'no correlated scalar cap')
    return max(C,key=lambda w:sum((F(1,2)**sum(a!=0 for a in t)*x**t.count(0) for t in w),F(0)))

def geom(path):
    T0=Path(path).read_text().split(); canon=' '.join(x.lower().lstrip('0') or '0' for x in T0)
    need(hashlib.sha256(canon.encode()).hexdigest()=='01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44','source digest')
    T={81*i+j for i,a in enumerate(T0) for j in range(81) if int(a,16)>>j&1}
    E={9,18,81,162}; C={247,494,733,973,975,980,1222,1466,1706,1946,1948,1950}; P={4,972,1952}; N={8,976,1944}
    M=T|E|C|P|N;U=set(range(Q))-{third(a,b) for a in T for b in T}
    need(len(M)==182 and len(U)==200 and all(third(a,b) not in U for a in M for b in M),'alphabet exclusion')
    return M,U,E,C,P,N

def builders(path, oracle, seed):
    M,U,E,C,P,N=geom(path)
    # Parameters from frozen first (binary seed) row. Rates not retested.
    z=F(2); s=F('1.0035460262314');v=F('1.0013881008206'); D0=12+44*s; H=48+2*D0*v
    def capped(A):need(not lines(A),'not a cap fiber');return cartesian(A)
    UI,UA,UL=isolate(U);d=Counter(a for t in UL for a in t);uc=colors(UA,UL,{a for a in UA if d[a]==10},{})
    UFs=groups(uc);need(tuple(map(len,UFs))==(8,64,64) and len(UI)==64,'ordinary sizes')
    UB=tuple(capped(a) for a in UFs)
    @lru_cache(None)
    def u(k):return add_isolated('U',k,UI,lambda j:lift('Uactive',j,uc,oracle(j,F(1,16)),UB))
    mc=colors(M,lines(M),E|C,{**dict.fromkeys(P,1),**dict.fromkeys(N,2)})
    MF=groups(mc);need(tuple(map(len,MF))==(16,83,83),'marked sizes')
    ZI,ZA,ZL=isolate(MF[0]);zc={a:(D[a][1]+D[a][6])%3 for a in ZA}
    need(len(ZI)==4 and tuple(map(len,groups(zc)))==(4,4,4) and all(sum(zc[a] for a in t)%3==0 for t in ZL),'zero projection')
    ZB=tuple(capped(a) for a in groups(zc))
    @lru_cache(None)
    def zero(k):return add_isolated('Mzero',k,ZI,lambda j:lift('Mzeroactive',j,zc,seed(j),ZB))
    def star(name,A):
        I,B,L=isolate(A);ds=Counter(a for t in L for a in t); center=[a for a in B if ds[a]==11]
        need(len(I)==6 and len(center)==1 and len(L)==11,'star shape');sc={center[0]:0}
        for t in L:
            ends=sorted(set(t)-set(center));need(len(ends)==2 and all(a not in sc for a in ends),'star disjoint endpoints');sc[ends[0]]=1;sc[ends[1]]=2
        need(set(sc)==set(B) and tuple(map(len,groups(sc)))==(1,11,11),'star fibers');SB=tuple(capped(a) for a in groups(sc))
        @lru_cache(None)
        def fill(k):return add_isolated(name,k,I,lambda j:lift(name+'active',j,sc,oracle(j,F(1,22)),SB))
        return fill
    def sign(name,A,anchors):
        I,B,L=isolate(A); c=colors(B,L,{a for a,x in anchors.items() if x==0},{a:x for a,x in anchors.items() if x})
        f=groups(c);need(len(I)==24 and tuple(map(len,f))==(1,29,29),'sign decomposition')
        FB=(capped(f[0]),star(name+'star1',f[1]),star(name+'star2',f[2]))
        @lru_cache(None)
        def fill(k):return add_isolated(name,k,I,lambda j:lift(name+'active',j,c,oracle(j,1/D0),FB))
        return fill
    MB=(zero,sign('Mplus',MF[1],{4:2,1952:0,972:1}),sign('Mminus',MF[2],{8:2,976:0,1944:1}))
    @lru_cache(None)
    def m(k):return lift('M',k,mc,oracle(k,(4+4*z)/H),MB)
    return m,u,MB

def main():
    path=Path(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
    mode=sys.argv[3] if len(sys.argv)>3 else "optimal"
    need(mode in ("optimal","mixed"),"mode")
    m,u,MB=builders(path,weighted if mode=="optimal" else mixed,cartesian((1,2)))
    checks=[]
    for name, fn in [('M',m),('U',u),('Mzero',MB[0]),('Mplus',MB[1]),('Mminus',MB[2])]:
        for k in range(3):
            cap=fn(k);need(len(cap)>0,'empty witness')
            need(k or cap==frozenset({()}),'empty-coordinate case')
            # Local ephemeral witness files: do not redistribute source-derived point sets.
            witness=out/f'{name}-{k}.txt'
            with witness.open('w') as f:
                for t in sorted(cap):f.write(' '.join(map(str,t))+'\n')
            checks.append({'alphabet':name,'slots':k,'points':len(cap),'sha256':hashlib.sha256(witness.read_bytes()).hexdigest()})
    # Adversarial controls on the actual constructor's data checks.
    controls=0
    for trial in [lambda:scatter(2,((0,),(0,)),((1,),(2,))),lambda:lift('bad',1,{3:1},[(1,)],(cartesian(()),cartesian((4,)),cartesian(()))),lambda:colors({0,1,2},[(0,1,2)],{0,1},{})]:
        try:trial()
        except ValueError:controls+=1
        else:raise RuntimeError('control accepted')
    print(json.dumps({'scope':'Actual source-specific small constructive controls; no large cap enumeration or native receipt','mode':mode,'witnesses':checks,'record_counts':counts,'negative_controls':controls},indent=2,sort_keys=True))
if __name__=='__main__':main()
