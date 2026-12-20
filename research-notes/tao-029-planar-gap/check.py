#!/usr/bin/env python3
"""Exact interval proof for five planar unoriented lines with all gaps <=48 degrees.
Standard library only. No external data or optimizer. All interval endpoints integers.
"""
from fractions import Fraction as F
from math import factorial
import json,sys
SCALE=10**9
# Angle grid in degrees, divided by M. Every split is a covering of closed intervals.
M=16
D=48*M
TOTAL=180*M
# Machin identity pi=16 atan(1/5)-4 atan(1/239); alternating series gives enclosure.
def atan_bounds(q,n=14):
    v=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0)); w=v+F((-1)**n,(2*n+1)*q**(2*n+1)); return min(v,w),max(v,w)
a,b=atan_bounds(5); c,d=atan_bounds(239);pilo=16*a-4*d;pihi=16*b-4*c
assert F(3141592653589793,10**15)<pilo<pihi<F(3141592653589794,10**15)
# Use simpler rational endpoints for Taylor argument.
pl=F(3141592653589793,10**15);ph=F(3141592653589794,10**15)
def tcos(x,n): return sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(n+1)),F(0))
def floor(x): return x.numerator//x.denominator
def ceil(x): return -floor(-x)
def cos_bounds(j):
    # cos(2*theta). Reduce theta to [0,90 degrees]; cos decreases on [0,pi].
    j%=TOTAL;j=min(j,TOTAL-j)
    if j==0:return SCALE,SCALE
    if j==90*M:return -SCALE,-SCALE
    xl=pl*F(j,90*M);xh=ph*F(j,90*M)
    # x<pi<4, terms from k=1 on decrease from k=2 onward; alternating tail.
    low=tcos(xh,13);high=tcos(xl,12)
    return max(-SCALE,floor(low*SCALE)),min(SCALE,ceil(high*SCALE))
C=[cos_bounds(j) for j in range(2*D+1)]
def hnum(c): return 2*c*c+3*c*SCALE-SCALE*SCALE
# deficit = 2/5 + sum_{10 pairs}(3 cos 2theta + cos 4theta)/25.
# (3/50)*5+(1/50)*5 = 2/5.
DEN=25*SCALE*SCALE
TARGET=F(149,1000)
# compare numerator to TARGET exactly, no rounding.
def hmax(l,u):
    assert 0<=l<=u<=2*D
    cl=min(C[l][0],C[u][0],-SCALE if l<=90*M<=u else SCALE)
    cu=max(C[l][1],C[u][1])
    return max(hnum(cl),hnum(cu))
def tighten(lo,hi):
    lo=list(lo);hi=list(hi)
    while True:
        sl=sum(lo);sh=sum(hi)
        if sl>TOTAL or sh<TOTAL or any(a>b for a,b in zip(lo,hi)):return None
        nl=[max(a,TOTAL-(sh-b)) for a,b in zip(lo,hi)]
        nh=[min(b,TOTAL-(sl-a)) for a,b in zip(lo,hi)]
        if nl==lo and nh==hi:return lo,hi
        lo,hi=nl,nh

def upper(lo,hi):
    s=2*DEN//5
    for i in range(5):
        s+=hmax(lo[i],hi[i]);j=(i+1)%5
        l=max(lo[i]+lo[j],TOTAL-sum(hi[k] for k in range(5) if k not in (i,j)))
        u=min(hi[i]+hi[j],TOTAL-sum(lo[k] for k in range(5) if k not in (i,j)))
        s+=hmax(l,u)
    return s

def verify():
    # Do not assume any ordering by magnitude, distinctness, or residual signs.
    stack=[([0]*5,[D]*5)];nodes=leaves=empty=0;max_upper=-10**40;max_depth=0
    while stack:
        lo,hi=stack.pop();nodes+=1
        z=tighten(lo,hi)
        if z is None:empty+=1;continue
        lo,hi=z;s=upper(lo,hi)
        if s*TARGET.denominator<=TARGET.numerator*DEN:
            leaves+=1;max_upper=max(s,max_upper);continue
        i=max(range(5),key=lambda i:hi[i]-lo[i]);w=hi[i]-lo[i]
        if w<=1:raise AssertionError(('unresolved',lo,hi,str(F(s,DEN))))
        mid=(lo[i]+hi[i])//2; h=hi.copy();h[i]=mid;l=lo.copy();l[i]=mid
        stack.append((l,hi));stack.append((lo,h))
    assert nodes==2*(leaves+empty)-1
    # geometric projection cap cos^2(24 deg) >= 5/6 (cos 48 >=2/3).
    assert F(C[24*M][0],SCALE)>F(2,3)
    T=F(3,10);a,b,u=F(25,72),F(56,5),F(29,28);c=3*T/8-F(1,3)
    z=(6*a-b*c*u)/(a+b*c*c);assert 0<-u/c<z<18*T<6
    L=a*(6-z)**2+b*(u+c*z)**2; gap=L-F(3,14)-TARGET;assert gap>0
    return {'gap_max_degrees':48,'grid_subdivisions_per_degree':M,'nodes':nodes,'leaves':leaves,'empty':empty,'maximum_certified_leaf_upper':str(F(max_upper,DEN)),'deficit_upper':str(TARGET),'projection_cap':str(T),'minimum_scalar_penalty':str(L),'contradiction_margin':str(gap),'cos_48_lower':str(F(C[24*M][0],SCALE))}
if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
