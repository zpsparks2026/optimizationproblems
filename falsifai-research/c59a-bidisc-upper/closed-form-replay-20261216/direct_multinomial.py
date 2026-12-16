#!/usr/bin/env python3
"""Author-side independent closed-form coefficient replay (not native falsIF.ai)."""
from fractions import Fraction as F
from math import comb, isqrt
import json
T=F('0.355895445446440269777926088844386874')
R=F('0.302825279490987594821834194063173855725667276928270628')
E=10**70
FENG=F('0.302825279490987594821834194063173855726')-F(1,10**42)

def check(r=R,t=T,degree=128,digits=130):
    assert 0<r<1 and degree>=1 and E>1
    c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
    assert c*c+s*s==1
    S=10**digits
    def interval(a):
        n=a.numerator*S; d=a.denominator
        return n//d,-((-n)//d)
    Z=(0,0); O=(S,S); CZ=(Z,Z); CO=(O,Z)
    def add(a,b): return a[0]+b[0],a[1]+b[1]
    def neg(a): return -a[1],-a[0]
    def mul(a,b):
        p=[x*y for x in a for y in b]
        return min(p)//S,-((-max(p))//S)
    def cmul(a,b): return add(mul(a[0],b[0]),neg(mul(a[1],b[1]))),add(mul(a[0],b[1]),mul(a[1],b[0]))
    def cadd(a,b): return add(a[0],b[0]),add(a[1],b[1])
    def scale(a,k):
        assert k>=0
        return ((a[0][0]*k,a[0][1]*k),(a[1][0]*k,a[1][1]*k))
    L=(interval(r*E*c/(E+1)),interval(-r*s/(E+1)))
    J=interval(-r*r*(E-1)/(E+1))
    P=(Z,interval(r*s)); Q=(interval(-r*r),Z)
    LP=[CO]; JP=[O]
    for _ in range(degree): LP.append(cmul(LP[-1],L))
    for _ in range(degree//2): JP.append(mul(JP[-1],J))
    terms={(p,k):(mul(LP[p][0],JP[k]),mul(LP[p][1],JP[k])) for k in range(degree//2+1) for p in range(degree-2*k+1)}
    H={}
    monomials=0
    for d in range(degree+1):
        for u in range(d//2+1):
            v=d-u; a=CZ
            for k in range(u+1):
                # Geometric expansion in Lz,Lw,Jzw. No coefficient recurrence.
                coef=comb(d-k,k)*comb(d-2*k,u-k)
                a=cadd(a,scale(terms[d-2*k,k],coef)); monomials+=1
            H[u,v]=a
    def h(u,v): return CZ if min(u,v)<0 else H[min(u,v),max(u,v)]
    def absmin(a): return 0 if a[0]<=0<=a[1] else min(abs(a[0]),abs(a[1]))
    def absmax(a): return max(abs(a[0]),abs(a[1]))
    lower=upper=terms_count=unique=0
    for d in range(1,degree+1):
        for u in range(d//2+1):
            v=d-u
            a=cadd(cadd(h(u,v),cmul(P,cadd(h(u-1,v),h(u,v-1)))),cmul(Q,h(u-1,v-1)))
            mult=1 if u==v else 2
            lo=isqrt(absmin(a[0])**2+absmin(a[1])**2)
            x=absmax(a[0])**2+absmax(a[1])**2
            hi=isqrt(x); hi+=hi*hi<x
            lower+=mult*lo;upper+=mult*hi;terms_count+=mult;unique+=1
    assert terms_count==(degree+1)*(degree+2)//2-1 and lower<=upper
    return dict(radius=str(r),rotation=str(t),degree=degree,digits=digits,unique_nonconstant=unique,nonconstant_terms=terms_count,closed_form_summands=monomials,lower_margin=str(lower-S),upper_margin=str(upper-S),scale=str(S),strict_violation=lower>S,strict_negative=upper<S)

def main():
    assert __debug__ and R<FENG
    cases={'frozen_130':check(),'frozen_145':check(digits=145),'degree94_control':check(degree=94),'smaller_radius_control':check(r=R-F(1,10**54)),'zero_rotation_control':check(t=F(0))}
    assert cases['frozen_130']['strict_violation'] and cases['frozen_145']['strict_violation']
    assert all(cases[k]['strict_negative'] for k in ('degree94_control','smaller_radius_control','zero_rotation_control'))
    a,b=cases['frozen_130'],cases['frozen_145']; factor=10**15
    assert int(a['lower_margin'])*factor<=int(b['lower_margin'])<=int(b['upper_margin'])<=int(a['upper_margin'])*factor
    print(json.dumps(cases,indent=2))
if __name__=='__main__':main()
