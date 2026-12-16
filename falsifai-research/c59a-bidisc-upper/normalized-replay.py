#!/usr/bin/env python3
"""Author-side normalized finite Schur witness. Stdlib, no floating point."""
from fractions import Fraction as F
from math import isqrt, lcm
from decimal import Decimal, localcontext
import json
T=F('0.355895445446440269777926088844386874')
R=F('0.302825279490987594821834194063173855725667276928270628')
FENG=F('0.302825279490987594821834194063173855726')-F(1,10**42)
E=10**70

def replay(r, degree=128, digits=80, t=T, e=E):
    assert 0<r<1 and e>1 and degree>=1
    c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
    assert c*c+s*s==1
    # G=(E+1)H/(E+H) = N/(Q/(E+1)); f=1-2G/(E+1).
    lr=r*e*c/(e+1); li=-r*s/(e+1); j=-r*r*(e-1)/(e+1)
    pr=r*s; pj=-r*r
    beta=2*(abs(lr)+abs(li))+abs(j)
    assert beta<F(3,4)
    den=lcm(lr.denominator,li.denominator,j.denominator,pr.denominator,pj.denominator)
    lri,lii,ji,pri,pji=[int(v*den) for v in (lr,li,j,pr,pj)]
    S=10**digits; A={(0,0):(S,0)}; lo=hi=0; n=0
    for d in range(1,degree+1):
        for u in range(d+1):
            v=d-u
            x1,y1=A.get((u-1,v),(0,0)); x2,y2=A.get((u,v-1),(0,0)); x3,y3=A.get((u-1,v-1),(0,0)); x=x1+x2;y=y1+y2
            px=pji*S if (u,v)==(1,1) else 0
            py=pri*S if (u,v) in ((1,0),(0,1)) else 0
            X=(px+lri*x-lii*y+ji*x3)//den
            Y=(py+lii*x+lri*y+ji*y3)//den
            A[u,v]=(X,Y)
            # Each component's floor error is <1/S. L1 error <8/S by contraction.
            m=isqrt(X*X+Y*Y)
            lo+=max(0,m-8);hi+=m+9;n+=1
    return {'degree':degree,'digits':digits,'nonconstant_terms':n,'radius':str(r),'margin_lo_numerator':str(lo-S),'margin_hi_numerator':str(hi-S),'denominator':str(S),'contraction_lt_three_fourths':beta<F(3,4),'strict_violation':lo>S,'strict_negative_for_truncation':hi<S}

def main():
    assert R<FENG
    out={'improvement_over_feng':str(FENG-R),'candidate_80':replay(R),'candidate_90':replay(R,digits=90),'degree_94_control':replay(R,degree=94),'smaller_radius_control':replay(R-F(1,10**54)),'zero_rotation_control':replay(R,t=F(0))}
    assert out['candidate_80']['strict_violation'] and out['candidate_90']['strict_violation']
    assert all(out[k]['strict_negative_for_truncation'] for k in ('degree_94_control','smaller_radius_control','zero_rotation_control'))
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
