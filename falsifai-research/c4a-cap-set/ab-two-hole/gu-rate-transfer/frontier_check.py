#!/usr/bin/env python3
"""Exact two-hole candidate with newly cited Gu simultaneous node rates.
Uses the author's prior standalone trace implementation; no Gu/Wu code or tables.
Requires Gu's universal node law and Lu's physical geometry / seed.
"""
from fractions import Fraction as F
import json, sys, time
from pathlib import Path
from hashlib import sha256
import alternate_standalone as trace
assert __debug__
ETA=F(10661655,33554432); B=F(320731,10**6)
S=trace.S; Q=trace.Q; f=trace.f; tilt=trace.tilt; DIM=994
SLACK=F(999999997,10**9); EPS=F(1,10**7); ALPHA=F(99,100); D=131072
ROUNDS=(
 ('2.229206468135',('1.00398638907519','1.00155933150965','1.00706779766224','1.00548543758183'),'2.2297185'),
 ('2.2297185',('1.00398730772740','1.00155968981358','1.00707053511544','1.00548670363950'),'2.2297192'))
COMPARATOR=F('2.229710563')

def prices(seed,pars):
    z=F(seed); s,v,p,q=(F(k)*SLACK for k in pars); beta=z/3
    a0=beta*ETA; b0=a0; c0=beta*B
    N=48+2*(12+44*s)*v; x=(4+4*z)/N; y=F(1,16)
    U=a0*(3*x+180*y); V=c0
    terms=((a0*F(251,22),b0,c0,s**251),(a0*640/(12+44*s),b0,c0,v**640),
           (a0*(137*x+6*y),b0,c0,p**137*q**6),
           (a0*(3*V*U**2+178*y*U**3),b0*U**3,c0*U**3,p**9*q**718))
    assert ALPHA*(1+D*EPS)>1 and all(1<k<2 for k in (s,v,p,q))
    margins=[]
    for a,b,c,h in terms:
        r=h*(1+EPS); assert a>=ALPHA*r and a*r+b*c>=r*r
        bad=h*F(10001,10000);assert a*bad+b*c<bad*bad
        margins.append([str(float(a/r-ALPHA)),str(float((a*r+b*c)/r**2-1))])
    return N*p,128*q,margins

def vector(M,h,lower):
    a,b,c,d=[F(k,Q) for k in M]; assert min(a,b,c,d)>0 and h>max(a,d)
    lo,hi=(h-a)/b,c/(h-d)
    if not lower:lo,hi=hi,lo
    assert 0<lo<hi
    t=(lo+hi)/2; t=F(t.numerator*10**9//t.denominator,10**9)
    assert lo<t<hi
    m1=a+b*t-h;m2=c+d*t-h*t
    assert (min(m1,m2)>0 if lower else max(m1,m2)<0)
    if lower: assert a>h/2 and c>h*t/2
    return str(t),[str(float(m1)),str(float(m2))]

def main():
    assert F(ROUNDS[0][0])<F('2.229206468135675727981404')
    assert F(ROUNDS[1][0])==F(ROUNDS[0][2])
    out=[]
    for i,(seed,pars,target) in enumerate(ROUNDS):
        t0=time.monotonic(); X,Y,pm=prices(seed,pars)
        L,peak=trace.mat(X,Y,True)
        U,_=trace.mat(X*tilt**-718,Y*tilt**9,False)
        V,_=trace.mat(X*tilt**6,Y*tilt**-137,False)
        H=(F(target)/f)**DIM; h=H*F(100001,100000)
        vs=[vector(M,r,low) for M,r,low in ((L,h,True),(U,H,False),(V,H,False))]
        assert F(target)>COMPARATOR
        # Overstatement falsification: matrix has Perron root below this target.
        hbad=(F('2.2297200')/f)**DIM;a,b,c,d=[F(k,Q) for k in L]
        assert hbad>max(a,d) and (hbad-a)*(hbad-d)>b*c
        result=dict(seed=seed,target=target,prices=list(pars),price_shrink=str(SLACK),price_margin_display=pm,
                    matrices=[[str(k) for k in M] for M in (L,U,V)],vectors=[t for t,_ in vs],
                    vector_margin_display=[m for _,m in vs],scale=str(Q),max_live_states=peak,
                    checks={'inner_recurrences':4,'outer_vector_coordinates':8,'overstated_price_controls':4,'overstated_target_control':1})
        out.append(result); print(f'round {i}: {seed} -> {target}: passed {time.monotonic()-t0:.2f}s',file=sys.stderr,flush=True)
        Path('partial.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(scope='conditional on Gu fixed-sum simultaneous node law; Lu geometry and seed; no human or native certification',comparator=str(COMPARATOR),eta=str(ETA),B=str(B),rounds=out),indent=2))
if __name__=='__main__':main()
