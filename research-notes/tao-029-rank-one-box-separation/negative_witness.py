"""Exact support pruning for rational 4-point Gram boxes, not an optimizer."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, gcd, lcm
from random import Random
import json
E=list(combinations(range(4),2))

def witness(A):
    n=len(A)
    for i in range(n):
        if A[i][i]<0:return [F(j==i) for j in range(n)]
    p=next((i for i in range(n) if A[i][i]>0),None)
    if p is None:
        for i,j in combinations(range(n),2):
            if A[i][j]:
                v=[F(0)]*n;v[i]=1;v[j]=-1 if A[i][j]>0 else 1
                return v
        return None
    I=[i for i in range(n) if i!=p];a=A[p][p]
    S=[[A[i][j]-A[i][p]*A[p][j]/a for j in I] for i in I]
    y=witness(S)
    if y is None:return None
    v=[F(0)]*n
    for i,z in zip(I,y):v[i]=z
    v[p]=-sum(A[p][i]*z for i,z in zip(I,y))/a
    return v

def integral(v):
    d=lcm(*(F(x).denominator for x in v));v=[int(x*d) for x in v];g=gcd(*v);return [x//g for x in v]

def gram(x):
    A=[[F(i==j) for j in range(4)] for i in range(4)]
    for (i,j),t in zip(E,x):A[i][j]=A[j][i]=F(t)
    return A

def quadratic(A,v):return sum(v[i]*A[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))

def certificate(box,v):
    assert len(box)==6 and len(v)==4 and any(v)
    assert all(F(-1)<=l<=h<=F(1,2) for l,h in box)
    return sum(x*x for x in v)+sum(2*v[i]*v[j]*(h if v[i]*v[j]>=0 else l) for (i,j),(l,h) in zip(E,box))

def midpoint_prune(box):
    mid=[(a+b)/2 for a,b in box];A=gram(mid);v=witness(A)
    if v is None:return None
    v=integral(v);assert quadratic(A,v)<0
    u=certificate(box,v)
    if u<0:return v,u
    return None

def solve(A,b):
    # Exact Gauss-Jordan; singular systems intentionally skipped.
    n=len(b);M=[list(map(F,row))+[F(t)] for row,t in zip(A,b)]
    for j in range(n):
        k=next((i for i in range(j,n) if M[i][j]),None)
        if k is None:return None
        M[k],M[j]=M[j],M[k];t=M[j][j];M[j]=[x/t for x in M[j]]
        for i in range(n):
            if i==j:continue
            t=M[i][j]
            if t:M[i]=[x-t*y for x,y in zip(M[i],M[j])]
    return [r[-1] for r in M]

def complete_prune(box):
    # All 40 nonempty signed supports modulo global sign. KKT on simplex.
    for s in product([-1,0,1],repeat=4):
        if not any(s) or next(x for x in s if x)!=1:continue
        I=[i for i in range(4) if s[i]];n=len(I)
        A=gram([h if s[i]*s[j]>0 else l for (i,j),(l,h) in zip(E,box)])
        B=[[A[i][j]*s[i]*s[j] for j in I] for i in I]
        z=solve([row+[-1] for row in B]+[[1]*n+[0]],[0]*n+[1])
        if z is None or z[-1]>=0 or not all(x>0 for x in z[:-1]):continue
        v=[F(0)]*4
        for i,x in zip(I,z[:-1]):v[i]=s[i]*x
        assert certificate(box,v)==z[-1]
        v=integral(v);u=certificate(box,v);assert u<0
        return v,u
    return None

def prune(box):
    return midpoint_prune(box) or complete_prune(box)

# Independent replay of the inherited determinant interval algorithm:
# sparse exact polynomial, then naive and centered monomial intervals.
def det_poly(ids):
    out={}
    for P in permutations(ids):
        inv=sum(P[i]>P[j] for i in range(len(P)) for j in range(i+1,len(P)))
        e=[0]*6
        for a,b in zip(ids,P):
            if a!=b:e[E.index(tuple(sorted((a,b))))]+=1
        e=tuple(e);out[e]=out.get(e,0)+(-1)**inv
    return {e:F(c) for e,c in out.items() if c}
P=[det_poly(ids) for ids in [*combinations(range(4),3),tuple(range(4))]]

def pow_range(l,h,k):
    if not k:return F(1),F(1)
    a,b=l**k,h**k
    if k%2:return a,b
    return (F(0) if l<=0<=h else min(a,b)),max(a,b)

def upper(poly,box):
    out=F(0)
    for e,c in poly.items():
        l=h=c
        for (a,b),k in zip(box,e):
            x,y=pow_range(a,b,k);z=[l*x,l*y,h*x,h*y];l,h=min(z),max(z)
        out+=h
    return out

def translate(poly,mid):
    out={}
    for e,c in poly.items():
        for k in product(*(range(x+1) for x in e)):
            v=c
            for n,m,t in zip(e,k,mid):v*=comb(n,m)*t**(n-m)
            if v:out[k]=out.get(k,0)+v
    return {e:c for e,c in out.items() if c}

def baseline(box):
    mid=[(l+h)/2 for l,h in box];rad=[(l-m,h-m) for (l,h),m in zip(box,mid)]
    return any(upper(p,box)<0 or upper(translate(p,mid),rad)<0 for p in P)

def tests():
    r=Random(29);cnt=[0]*4;examples=[];direct=0;vertex=0;complete_only=0;midpoint_only=0
    for _ in range(400):
        m=[F(r.randint(-100,50),100) for i in E]
        w=[F(r.randint(1,30),100) for i in E]
        box=[(max(F(-1),x-y),min(F(1,2),x+y)) for x,y in zip(m,w)]
        a=baseline(box);mid=midpoint_prune(box);full=complete_prune(box);b=mid or full;assert mid is None or full is not None;complete_only+=int(mid is None and full is not None);cnt[2*int(a)+int(b is not None)]+=1
        if b:
            v,u=b
            for x in product(*box):
                z=quadratic(gram(x),v);assert z<=u<0;vertex+=1
            assert max(quadratic(gram(x),v) for x in product(*box))==u
            direct+=1
            if not a and len(examples)<3:examples.append({'box':[[str(x) for x in z] for z in box],'witness':v,'upper':str(u)})
    # exact negative controls: physical D5 quartets and containing boxes.
    R=[]
    for i,j in E+[(i,4) for i in range(4)]:
        for a,b in product([-1,1],repeat=2):
            v=[0]*5;v[i]=a;v[j]=b;R.append(v)
    assert len(R)==40
    phys=0
    for _ in range(500):
        vs=r.sample(R,4);x=[F(sum(a*b for a,b in zip(vs[i],vs[j])),2) for i,j in E]
        assert witness(gram(x)) is None
        box=[(max(F(-1),t-F(1,100)),min(F(1,2),t+F(1,100))) for t in x]
        assert prune(box) is None;phys+=1
    # Singular Schur complement with zero diagonal and nonzero off-diagonal.
    A=[[F(1),F(1),F(0)],[F(1),F(1),F(1)],[F(0),F(1),F(1)]];v=witness(A);assert quadratic(A,v)<0
    A=[[F(0),F(1)],[F(1),F(0)]];v=witness(A);assert quadratic(A,v)<0
    return {'seed':29,'random_boxes':400,'neither':cnt[0],'new_only':cnt[1],'baseline_only':cnt[2],'both':cnt[3],'exact_vertex_checks':vertex,'direct_certificates':direct,'complete_only_vs_midpoint':complete_only,'D5_containing_boxes':phys,'singular_controls':2,'examples':examples}
if __name__=='__main__':print(json.dumps(tests(),indent=2))
