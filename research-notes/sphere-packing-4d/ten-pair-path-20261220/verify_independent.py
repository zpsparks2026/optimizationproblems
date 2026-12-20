from fractions import Fraction as Q
from itertools import product
from math import isqrt
from functools import lru_cache
import json

def check(h, node_limit=600000):
    a0=Q(317,625); b=Q(31,50); r=Q(157,200)
    a=(a0+h*h)/(1-h*h); c=(a0+h)/(1-h*h)
    cst=lambda x: Q(1,8)-x*x/4
    c2=lambda x: Q(9,16)-3*x*x/4
    c4=Q(5,16)
    k=c2(b)**2/c2(a)+c4
    energy=lambda x,d: x**4-d*d*x*x
    @lru_cache(None)
    def f(x):return energy(x,a)
    @lru_cache(None)
    def g(x):return energy(x,b)
    pair_allowance=40*f(c)
    base=11*f(Q(1))-144*cst(a)+pair_allowance
    select=12*f(Q(1))-144*cst(a)+pair_allowance
    C=12*cst(b); p0=10*g(b+r*h)
    assert a>Q(1,2) and a*a<Q(1,2) and c2(a)>0 and c<=1 and r*r>1-b*b and b+r*h<1
    # Independently check the completed-square maximum and star cap.
    M=(1-a*a)*(1-2*a*a)+(4*a-6*a**3)**2/(8-16*a*a)
    assert M>=f(Q(1)) and 9*Q(41,50)**2>3+6*a0 and f(Q(41,50))>=0
    assert base+(M+f(Q(41,50)))/2<0
    assert C>p0 and (C-p0)**2>select*k
    @lru_cache(None)
    def up(x):
        assert x>=0
        return Q(isqrt((x.numerator<<96)//x.denominator)+1,1<<48)
    @lru_cache(None)
    def xp(t,y):
        if t<=y:return Q(1)
        return min(Q(1),t*y+up((1-t*t)*(1-y*y)))
    def triangle(t,s):return t*s-up((1-t*t)*(1-s*s))>a0
    counts=dict(outside=0,energy=0,triangle=0,selection=0,pole=0,strict=0)
    pending=[(1,(1,1,1))]; nodes=0; min_margin=None; depth=0
    while pending:
        n,i=pending.pop(); nodes+=1;depth=max(depth,n)
        if nodes>node_limit or n>25:return {'passed':False,'nodes':nodes,'pending':len(pending)+1,'counts':counts,'depth':depth}
        hi=[Q(j+1,2**n) for j in i];lo=[max(a,Q(j,2**n)) for j in i]
        if any(l>=u for l,u in zip(lo,hi)):
            # l==u when the domain hits its open a boundary; internal dyadic boxes have positive width.
            counts['outside']+=1;continue
        t,u,s=lo; T,U,S=hi
        upper=base+(f(T)+f(U)+f(S))/2
        if upper<0:counts['energy']+=1;continue
        if triangle(t,s) or triangle(u,s):counts['triangle']+=1;continue
        if C-p0>up(max(Q(0),(select+2*f(S))*k)):
            counts['selection']+=1;continue
        ymax=up((1-s)/2);ymin=max(Q(0),b*u-r*up(1-u*u)); xx=xp(u,ymax)
        if xx<=b or ymin>ymax:counts['pole']+=1;continue
        Y=max(g(ymax),g(ymin)); high=max(Q(0),g(xp(t,b))); low=max(Q(0),g(xx))
        margin=C-p0-(Y+high+low)/2-up(upper*k)
        if margin>0:
            counts['strict']+=1;min_margin=margin if min_margin is None else min(min_margin,margin);continue
        pending.extend((n+1,tuple(2*j+bit for j,bit in zip(i,v))) for v in product((0,1),repeat=3))
    return {'passed':True,'nodes':nodes,'leaves':sum(counts.values()),'counts':counts,'depth':depth,'min_margin':str(min_margin),'min_margin_decimal':float(min_margin)}
if __name__=='__main__':
    print(json.dumps(check(Q(1,700)),sort_keys=True))
