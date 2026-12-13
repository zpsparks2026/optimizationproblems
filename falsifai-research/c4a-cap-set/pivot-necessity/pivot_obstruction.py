"""Exact synthetic obstruction witnesses. No third-party source data."""
from itertools import combinations
import json

def pivot_rows(cols,b):
    basis={}; out=[]
    for r in range(b):
        v=sum(((x>>r)&1)<<j for j,x in enumerate(cols))
        while v:
            p=v.bit_length()-1
            if p not in basis:
                basis[p]=v;out.append(r);break
            v^=basis[p]
    return tuple(out)

def witness(R,vectors,b,selected):
    R=tuple(sorted(R));s=len(R)+1
    cols=[1<<p for p in R]+vectors
    assert len(pivot_rows(cols,b))==len(cols)
    for r in range(b):
        if len(cols)==b:break
        c=cols+[1<<r]
        if len(pivot_rows(c,b))==len(c):cols=c
    assert len(cols)==b and len(pivot_rows(cols,b))==b
    a=tuple(range(len(R)));ids=[len(R),len(R)+1,len(R)+2];words=[]
    for i,j in zip(ids,ids[1:]+ids[:1]):
        P=pivot_rows([cols[t] for t in a+(i,)],b)
        Q=pivot_rows([cols[t] for t in a+(i,j)],b)
        assert (P,Q) in selected
        w=[2]*b
        for k in a+(i,):w[k]=1
        w[j]=0;words.append(tuple(w))
    assert len(set(words))==3
    assert len({sum(w)%3 for w in words})==1
    assert all(sum(w[k] for w in words)%3==0 for k in range(b))
    assert all(w.count(0)==1 and w.count(1)==s for w in words)

def add(P,*xs):return tuple(sorted(set(P).union(xs)))

def run():
    counts=dict(lower_collision=0,upper_collision=0,directed_triangle=0)
    for b in range(3,9):
        for s in range(1,b-1):
            for P in combinations(range(b),s):
                p=min(P)
                for d,e in combinations([x for x in range(p+1,b) if x not in P],2):
                    witness(set(P)-{p},[1<<p,(1<<p)|(1<<d),(1<<p)|(1<<e)],b,{(P,add(P,d)),(P,add(P,e))})
                    counts['lower_collision']+=1
        t=b-1
        for size in range(2,b):
            for U in combinations(range(t),size):
                for p,q in combinations(U,2):
                    R=set(U)-{p,q}
                    witness(R,[1<<p,(1<<p)|(1<<q)|(1<<t),1<<q],b,{(add(R,p),U),(add(R,q),U)})
                    counts['upper_collision']+=1
        for size in range(b-2):
            for R in combinations(range(b),size):
                for p,q,t in combinations([x for x in range(b) if x not in R],3):
                    for x,y,z in [(p,q,t),(p,t,q)]:
                        witness(R,[1<<x,1<<y,1<<z],b,{(add(R,x),add(R,x,y)),(add(R,y),add(R,y,z)),(add(R,z),add(R,z,x))})
                        counts['directed_triangle']+=1
    controls=0
    for R,vs,b,sel in [(set(),[1,3,5],3,{((0,),(0,1)),((0,),(0,2))}),(set(),[1,7,2],3,{((0,),(0,1)),((1,),(0,1))}),(set(),[1,2,4],3,{((0,),(0,1)),((1,),(1,2)),((2,),(0,2))})]:
        witness(R,vs,b,sel)
        for edge in sel:
            try:witness(R,vs,b,sel-{edge})
            except AssertionError:controls+=1
            else:raise AssertionError('removed-edge control accepted')
    return dict(counts=counts,negative_controls=controls,total=sum(counts.values()))

if __name__=='__main__':print(json.dumps(run(),indent=2))
