#!/usr/bin/env python3
"""Independent exact replay: direct f(cos(theta)) rather than Fourier pair polynomial.
Four free gap coordinates, fifth inferred from the sum; distinct interval splitting.
"""
from fractions import Fraction as Q
import json
M=20; D=48*M; TOT=180*M; S=10**8

def ar(q):
    # Sum 18 terms; remainder bounded by first omitted term, alternating.
    v=Q(0)
    for k in range(18):v+=Q((-1)**k,(2*k+1)*q**(2*k+1))
    return v,v+Q(1,37*q**37)
p0,p1=ar(5);q0,q1=ar(239);pl=16*p0-4*q1;pu=16*p1-4*q0
assert Q(3141592653589793238,10**18)<pl<pu<Q(3141592653589793239,10**18)
pl=Q(3141592653589793238,10**18);pu=Q(3141592653589793239,10**18)
def poly(t,n):
    term=Q(1);ans=term
    for k in range(1,n+1):term*=-t*t/Q(2*k*(2*k-1));ans+=term
    return ans

def down(x):return x.numerator//x.denominator
def up(x):return -down(-x)
def squares(j):
    # Cos squared: fold across 90 degrees, compute at theta rather than 2theta.
    j=min(j,TOT-j);assert 0<=j<=90*M
    if j==90*M:return 0,0
    a=max(Q(0),poly(pu*j/TOT,11));b=min(Q(1),poly(pl*j/TOT,10));assert a<=b
    return down(S*a*a),up(S*b*b)
C=[squares(j) for j in range(2*D+1)]
def sqrange(l,u):
    a=min(C[l][0],C[u][0]);b=max(C[l][1],C[u][1]);
    if l<=90*M<=u:a=0
    return a,b
# For y=cos(theta)^2, 4*S^2 f = 4*y_int^2-S*y_int.
def f_range(l,u):
    a,b=sqrange(l,u);f=lambda t:4*t*t-S*t
    # Quadratic convex, upper endpoint exact. For lower include stationary y=1/8.
    high=max(f(a),f(b));low=min(f(a),f(b));
    if 8*a<=S<=8*b:low=min(low,-S*S//16)
    return low,high

def box(bounds):
    lo=[a for a,b in bounds];hi=[b for a,b in bounds]
    l=max(0,TOT-sum(hi));u=min(D,TOT-sum(lo));
    if l>u:return None
    lo.append(l);hi.append(u)
    # Trim using the exact sum relation. Different implementation, single pass is safe.
    L=sum(lo);U=sum(hi)
    lo=[max(lo[k],TOT-U+hi[k]) for k in range(5)]
    hi=[min(hi[k],TOT-L+([a for a,b in bounds]+[l])[k]) for k in range(5)]
    if any(a>b for a,b in zip(lo,hi)):return None
    return lo,hi

def sum_bound(lo,hi):
    s=0
    for k in range(5):
        s+=f_range(lo[k],hi[k])[1]
        j=(k+1)%5
        a=max(lo[k]+lo[j],TOT-sum(hi[i] for i in range(5) if i not in (k,j)))
        b=min(hi[k]+hi[j],TOT-sum(lo[i] for i in range(5) if i not in (k,j)))
        s+=f_range(a,b)[1]
    # 8/25 * sum f - 2/5 = (2*s-10*S^2)/(25*S^2).
    return 2*s-10*S*S

TARGET=Q(149,1000);DEN=25*S*S
# Cyclic invariance allows selecting a largest gap as the omitted fifth gap.
# For independent replay avoid this symmetry reduction: all four coordinates free.
def run():
    todo=[[(0,D)]*4];visited=closed=empty=0;maxval=-10**50
    while todo:
        b=todo.pop();visited+=1;r=box(b)
        if r is None:empty+=1;continue
        lo,hi=r;u=sum_bound(lo,hi)
        if u*TARGET.denominator<=TARGET.numerator*DEN:
            closed+=1;maxval=max(maxval,u);continue
        # Pick a widest trimmed free coordinate; split into two closed intervals.
        i=max(range(4),key=lambda j:(hi[j]-lo[j],j));a,c=lo[i],hi[i]
        if c-a<=1:raise AssertionError(('uncertified',lo,hi,Q(u,DEN)))
        m=(a+c)//2; bb=list(zip(lo[:4],hi[:4]));p=bb.copy();q=bb.copy();p[i]=(a,m);q[i]=(m,c);todo.extend([p,q])
    assert visited==2*(closed+empty)-1
    assert Q(C[24*M][0],S)>Q(5,6)
    # Independently evaluate the exact 50,50,15,15,50 negative-control tuple.
    # C table covers 96 deg; reflect any larger sum using cos^2 periodicity.
    def lowf(deg):
        j=deg*M; j=min(j,TOT-j);return f_range(j,j)[0]
    gaps=[50,50,15,15,50];assert sum(gaps)==180
    s=sum(lowf(gaps[i])+lowf(gaps[i]+gaps[(i+1)%5]) for i in range(5))
    neg=Q(2*s-10*S*S,DEN);assert neg>TARGET
    # Example not in L27's vector-ball scope: 0,60,132,204,276 degrees.
    # dot cos(84deg) < 0.11, whereas ideal positive dot > .309 and negative <-.809.
    assert Q(C[84*M][1],S)<Q(11,100)**2
    assert Q(309,1000)-Q(11,100)>Q(86,1000)
    return {'nodes':visited,'closed':closed,'empty':empty,'max_leaf_upper':str(Q(maxval,DEN)),'cap_cos_squared_lower':str(Q(C[24*M][0],S)),'negative_control_50deg_deficit_lower':str(neg),'example_outside_frozen_vector_ball':True}
if __name__=='__main__':print(json.dumps(run(),indent=2))
