#!/usr/bin/env python3
"""Portable rational box certificate for polynomial upper bounds with polynomial constraints.
Each leaf either proves infeasibility or bounds the objective, no numerical solver.
"""
from fractions import Fraction as F
from dataclasses import dataclass
import sympy as S


def rational(x):
    if isinstance(x,(float,S.Float)):raise TypeError('exact rational required')
    return F(str(x))


def sparse(expr,variables):
    p=S.Poly(expr,*variables,domain=S.QQ)
    return tuple((tuple(m),rational(c)) for m,c in p.terms() if c)


def power(interval,k):
    a,b=interval
    if k==0:return F(1),F(1)
    if k%2:return a**k,b**k
    return (F(0) if a<=0<=b else min(a**k,b**k),max(a**k,b**k))


def times(x,y):
    v=[a*b for a in x for b in y];return min(v),max(v)


def range_poly(p,box):
    lo=hi=F(0)
    cache={}
    for m,c in p:
        val=(c,c)
        for i,k in enumerate(m):
            if k:
                if (i,k) not in cache:cache[i,k]=power(box[i],k)
                val=times(val,cache[i,k])
        lo+=val[0];hi+=val[1]
    return lo,hi


def point_poly(p,point):
    val=F(0)
    for m,c in p:
        for x,k in zip(point,m):c*=x**k
        val+=c
    return val


def split_box(box,j):
    a,b=box[j];assert a<b;m=(a+b)/2
    return box[:j]+((a,m),)+box[j+1:],box[:j]+((m,b),)+box[j+1:]


@dataclass
class SearchResult:
    status:str
    tree:object
    visits:int
    witness:object=None


def certify(obj,ineq,box,limit,max_nodes=100000):
    """ineq polynomials >=0; objective <= limit. All split boxes closed.
    Unresolved is never a certificate. Witness is exact rational point.
    """
    box=tuple(tuple(map(rational,p)) for p in box);limit=rational(limit)
    if any(a>b for a,b in box):raise ValueError('reversed interval')
    n=0;initial=tuple(b-a for a,b in box)
    def rec(box):
        nonlocal n
        n+=1
        if n>max_nodes:return 'unresolved',None,None
        for i,p in enumerate(ineq):
            if range_poly(p,box)[1]<0:return 'proved',['infeasible',i],None
        if range_poly(obj,box)[1]<=limit:return 'proved',['upper'],None
        mid=tuple((a+b)/2 for a,b in box)
        if all(point_poly(p,mid)>=0 for p in ineq) and point_poly(obj,mid)>limit:
            return 'refuted',None,mid
        active=[i for i,(a,b) in enumerate(box) if a<b]
        if not active:return 'unresolved',None,None
        j=max(active,key=lambda i:(box[i][1]-box[i][0])/initial[i]);L,R=split_box(box,j)
        ls,lt,lw=rec(L)
        if ls!='proved':return ls,None,lw
        rs,rt,rw=rec(R)
        if rs!='proved':return rs,None,rw
        return 'proved',['split',j,lt,rt],None
    s,t,w=rec(box);return SearchResult(s,t,n,w)


def verify(obj,ineq,box,limit,tree):
    """Independent of search state, all branches required; recompute rational bounds."""
    box=tuple(tuple(map(rational,p)) for p in box);limit=rational(limit)
    if any(a>b for a,b in box):return False
    def rec(box,t):
        if not isinstance(t,list) or not t:return False
        if t==['upper']:return range_poly(obj,box)[1]<=limit
        if len(t)==2 and t[0]=='infeasible':
            i=t[1];return type(i) is int and 0<=i<len(ineq) and range_poly(ineq[i],box)[1]<0
        if len(t)==4 and t[0]=='split':
            j=t[1]
            if type(j) is not int or not 0<=j<len(box) or box[j][0]>=box[j][1]:return False
            L,R=split_box(box,j)
            return rec(L,t[2]) and rec(R,t[3])
        return False
    return rec(box,tree)


def gram_constraints(G,variables):
    from itertools import combinations
    return [sparse(G.extract(I,I).det(),variables) for k in range(1,G.rows+1) for I in combinations(range(G.rows),k)]


def fiber(d,h,A,D,qB,qC):
    """Fixed d,h,A,D example adapter; polynomial inequalities include every Gram minor."""
    d,h,A,D,qB,qC=map(S.Rational,(d,h,A,D,qB,qC));a=d/2;c=h/2;b=1-a;e=1-c
    B,C=S.symbols('B C');vs=(B,C)
    G=S.Matrix([[a,0,A,B],[0,b,C,D],[A,C,c,0],[B,D,0,e]])
    ineq=gram_constraints(G,vs)+[sparse(S.Rational(1,2)-A-t*B-s*C-s*t*D,vs) for t in [-1,1] for s in [-1,1]]
    return sparse(qB*B*B+qC*C*C,vs),ineq,((F(-26,100),F(26,100)),)*2
