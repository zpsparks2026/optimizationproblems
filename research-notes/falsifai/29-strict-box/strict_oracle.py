"""Exact eventual feasibility of rational half-open 4x4 unit Gram boxes.
Uses polynomial signs at positive infinitesimal epsilon, no floating point.
Inputs: integer endpoints scaled by D; each edge (l,u,open_l,open_u).
"""
from itertools import combinations, product
from functools import lru_cache
from closed_oracle import feasible as closed_feasible, EDGES, CYCLES

Z=(); O=(1,)
def trim(p):
    p=list(p)
    while p and not p[-1]: p.pop()
    return tuple(p)
def C(x): return (x,) if x else Z
def add(a,b): return trim((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b))))
def neg(a): return tuple(-x for x in a)
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    if not a or not b:return Z
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return trim(c)
def sq(a):return mul(a,a)
def intsign(x):return (x>0)-(x<0)

class Exact:
    def __init__(self):self.max_tail=0;self.signs=0
    def sign(self,p):
        self.signs+=1
        for i,x in enumerate(p):
            if x:
                self.max_tail=max(self.max_tail,sum(abs(y) for y in p[i+1:]))
                return intsign(x)
        return 0
    def cmp(self,a,b):return self.sign(sub(a,b))
    def sign1(self,p,q,r):
        assert self.sign(r)>=0
        a,b=self.sign(p),self.sign(q) if self.sign(r) else 0
        if not a:return b
        if not b or a==b:return a
        return a*self.sign(sub(sq(p),mul(sq(q),r)))
    def sign2(self,p,s,r,t,u):
        assert self.sign(u)>=0
        a,b=self.sign1(p,s,r),self.sign(t) if self.sign(u) else 0
        if not a:return b
        if not b or a==b:return a
        return a*self.sign1(sub(add(sq(p),mul(sq(s),r)),mul(sq(t),u)),mul(C(2),mul(p,s)),r)
    def compare_ep(self,a,b):return self.sign2(sub(a[0],b[0]),a[1],a[2],neg(b[1]),b[2])
    def path(self,I,J,D):
        l,u=I;v,w=J;Q=C(D*D)
        def ep(a,b,s):return (mul(a,b),C(s),mul(sub(Q,sq(a)),sub(Q,sq(b))))
        hi=(Q,Z,Z) if self.cmp(l,w)<=0 and self.cmp(v,u)<=0 else ep(u,v,1) if self.cmp(u,v)<0 else ep(l,w,1)
        lo=(neg(Q),Z,Z) if self.sign(add(l,v))<=0 and self.sign(add(u,w))>=0 else ep(l,v,-1) if self.sign(add(l,v))>0 else ep(u,w,-1)
        return lo,hi
    def cycles(self,box,D):
        def e(i,j):return box[tuple(sorted((i,j)))]
        for a,c,b,d in CYCLES:
            lo,hi=self.path(e(a,b),e(b,c),D);lo2,hi2=self.path(e(a,d),e(d,c),D)
            if self.compare_ep(lo,hi2)>0 or self.compare_ep(lo2,hi)>0:return False
        return True
    def rankone(self,box,D):
        for s in ((1,)+t for t in product((1,-1),repeat=3)):
            M=[[C(D)]*4 for _ in range(4)]
            for i,j in EDGES:
                l,u=box[i,j];M[i][j]=M[j][i]=u if s[i]==s[j] else neg(l)
            for k in range(2,5):
                for ix in combinations(range(4),k):
                    A=tuple(tuple(M[i][j] for j in ix)+(C(-1),) for i in ix)+(tuple([O]*k+[Z]),)
                    ds=self.sign(det(A))
                    if not ds:continue
                    # Cramer's rule; rhs only last entry equals 1.
                    nums=[neg(det(tuple(tuple(row[j] for j in range(k+1) if j!=i) for row in A[:-1]))) if (k+i)%2 else det(tuple(tuple(row[j] for j in range(k+1) if j!=i) for row in A[:-1])) for i in range(k+1)]
                    if self.sign(nums[-1])*ds<0 and all(self.sign(v)*ds>=0 for v in nums[:-1]):return False
        return True

@lru_cache(maxsize=4096)
def det(A):
    if not A:return O
    if len(A)==1:return A[0][0]
    v=Z
    for j,a in enumerate(A[0]):
        if a:
            term=mul(a,det(tuple(row[:j]+row[j+1:] for row in A[1:])))
            v=add(v,neg(term) if j%2 else term)
    return v

def strict_feasible(box,D):
    assert isinstance(D,int) and D>0 and set(box)==set(EDGES)
    e=Exact(); b={}
    for edge,(l,u,ol,ou) in box.items():
        assert all(isinstance(x,int) for x in (l,u)) and -D<=l<=u<=D and ol in (0,1) and ou in (0,1)
        L=trim((l,ol));U=trim((u,-ou))
        if e.cmp(L,U)>0:return False, 2*(e.max_tail+1),e.signs
        b[edge]=(L,U)
    yes=e.cycles(b,D) and e.rankone(b,D)
    return yes,2*(e.max_tail+1),e.signs

def rational_replay(box,D,den):
    b={edge:(l*den+ol,u*den-ou) for edge,(l,u,ol,ou) in box.items()}
    if any(l>u for l,u in b.values()):return False
    return closed_feasible(b,D*den)
