from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import json

def run(h=F(1,5000), cap=F(317,625), limit=1000000):
    b=F(31,50); r=F(157,200); a=(cap+h*h)/(1-h*h); c=(cap+h)/(1-h*h)
    A=F(9,16)-3*a*a/4; K=(F(9,16)-3*b*b/4)**2/A+F(5,16)
    C=F(3,2)-3*b*b
    assert A>0 and r*r>=1-b*b and a>=F(1,2) and a*a<F(1,2) and c<=1
    def p(z): return max(F(0),z*z*(z*z-b*b))
    P=10*p(b+r*h)
    cross=40*c*c*(c*c-a*a)
    B0=11*(1-a*a)+36*a*a-18+cross
    Bg=12*(1-a*a)+36*a*a-18+cross
    @lru_cache(None)
    def f(t): return t*t*(t*t-a*a)
    # All no-matching triangle-free graphs are stars. The adjacent pair bound is M.
    aa=a*a; M=(1-aa)**2-aa*(1-aa)+(4*a-6*a**3)**2/(4*(2-4*aa))
    assert M>=f(F(1)) and F(82,100)**2*9>3+6*cap
    star=B0+(M+f(F(82,100)))/2
    if star>=0 or C<=P or (C-P)**2<=Bg*K:
        return dict(pass_=False,reason='precondition',star=float(star),selection=float((C-P)**2-Bg*K))
    scale=10**12
    @lru_cache(None)
    def sqrt_up(x):
        assert x>=0
        n,d=x.numerator*scale**2,x.denominator
        k=isqrt(n//d)
        return F(k if k*k*d==n else k+1,scale)
    @lru_cache(None)
    def pole(t,y):
        if t<=y:return F(1)
        return min(F(1),t*y+sqrt_up((1-t*t)*(1-y*y)))
    def adj_bad(t,s):return t*s>cap and (t*s-cap)**2>(1-t*t)*(1-s*s)
    stack=[((a,F(1)),)*3]; counts=dict(negative_B=0,adjacent=0,good_selection=0,bad_pole=0,harmonic=0); nodes=0; depthmax=0; margin=None
    while stack:
        box=stack.pop(); nodes+=1
        if nodes>limit:return dict(pass_=False,reason='limit',nodes=nodes,unresolved=len(stack)+1,counts=counts)
        (tl,tu),(ul,uu),(sl,su)=box
        B=B0+(f(tu)+f(uu)+f(su))/2
        if B<0:counts['negative_B']+=1;continue
        if adj_bad(tl,sl) or adj_bad(ul,sl):counts['adjacent']+=1;continue
        if (C-P)**2>(Bg+2*f(su))*K:counts['good_selection']+=1;continue
        y=sqrt_up((1-sl)/2)
        yl=max(F(0),b*ul-r*sqrt_up(1-ul*ul))
        z=pole(ul,y)
        if z<=b or yl>y:counts['bad_pole']+=1;continue
        def g(x):return x*x*(x*x-b*b)
        L=C-P-(p(pole(tl,b))+p(z)+max(g(y),g(yl)))/2
        gap=L*L-B*K
        if L>0 and gap>0:
            counts['harmonic']+=1; margin=gap if margin is None else min(margin,gap);continue
        j=max(range(3),key=lambda j:box[j][1]-box[j][0]); l,u=box[j]; m=(l+u)/2
        if u-l<F(1,2**22):return dict(pass_=False,reason='depth',nodes=nodes,box=[[str(l),str(u)] for l,u in box],gap=float(gap),counts=counts)
        left=list(box);right=list(box);left[j]=(l,m);right[j]=(m,u);stack.extend([tuple(right),tuple(left)])
    return dict(pass_=True,nodes=nodes,counts=counts,leaves=sum(counts.values()),star=str(star),selection_gap=str((C-P)**2-Bg*K),minimum_gap=str(margin),minimum_gap_decimal=float(margin))
if __name__=='__main__':
    for h in [F(1,1000),F(1,800),F(1,750),F(1,700)]:
        print(h,json.dumps(run(h)),flush=True)
