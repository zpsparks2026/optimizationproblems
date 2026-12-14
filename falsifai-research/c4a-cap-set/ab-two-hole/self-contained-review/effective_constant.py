#!/usr/bin/env python3
"""Exact certificate for the original prices and explicit uniform loss.
Scope: conditional on Lu's cited node law, alphabet geometry, and a valid seed cap.
No point enumeration or independent/native kernel verification is claimed.
"""
from fractions import Fraction as F
from itertools import product
from hashlib import sha256
import json
from pathlib import Path

D = 2 * 10**16
EPS = F(5, 10**19)
ALPHA = F(124, 125)
ETA = F(313436531305, 10**12)
B = {144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS = (
 ('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877'),
 ('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884'),
)

def cases(seed, pars):
    z=F(seed); s,v,p,q=map(F,pars); beta=z/3
    b=lambda n:F(B[n],10**12)
    d=12+44*s; N=48+2*d*v; x=(4+4*z)/N; y=F(1,16)
    U=beta*ETA*(3*x+180*y); V=beta*b(183)
    return ((252,beta*ETA*F(251,22),beta*ETA,beta*b(252),s**251),
            (641,beta*ETA*640/d,beta*ETA,beta*b(641),v**640),
            (144,beta*ETA*(137*x+6*y),beta*ETA,beta*b(144),p**137*q**6),
            (182,beta*ETA*(3*V*U**2+178*y*U**3),beta*ETA*U**3,beta*b(182)*U**3,p**9*q**718))

def good(a,b,c,h,eps=EPS,alpha=ALPHA):
    r=h*(1+eps)
    return min(a,b,c,h)>0 and a>=alpha*r and a*r+b*c>=r*r

def floor(f): return f.numerator//f.denominator

def main():
    assert __debug__
    assert ALPHA*(1+D*EPS)>1
    assert 1<F(ROUNDS[0][0])<F('2.229206468135675727981404')
    assert 1<F(ROUNDS[1][0])<F(ROUNDS[0][2])
    result=[]; bad=0
    for seed,pars,target in ROUNDS:
        assert all(1<F(x)<2 for x in pars)
        for arity,a,b,c,h in cases(seed,pars):
            r=h*(1+EPS)
            assert good(a,b,c,h)
            assert not good(a,b,c,h,F(1,10**15)); bad+=1
            assert not good(a,b,c,h,EPS,F(1)); bad+=1
            result.append({'target':target,'arity':arity,'price_margin_floor_1e21':floor((a*r+b*c-r*r)/h**2*10**21),'initial_margin_floor_1e12':floor((a/r-ALPHA)*10**12)})
    # Exact cone inversion and remainder for small d: boundary, internal, noncone.
    # This illustrates, rather than substitutes for, the arbitrary-integer proof.
    det=137*718-6*9; assert det==98312
    cone=0; outside=0
    for d in (1,2,3,5,13,2048,D):
        for A,B0 in product(range(121),range(121)):
            u=F(718*A-9*B0,det); w=F(137*B0-6*A,det)
            if min(u,w)<0:
                outside+=1; continue
            k=floor(u/d); l=floor(w/d)
            ra=A-d*(137*k+9*l); rb=B0-d*(6*k+718*l)
            assert 0<=ra<146*d and 0<=rb<724*d
            cone+=1
    # Loss exponents: scalar chains (4 of type s, 2 of type v), outer layers,
    # zero-fiber factor, and two ray remainders.
    mcoef=4*D+2*D+2*D+1
    constant=4*251*D+2*640*D+146*D+724*D
    assert mcoef==8*D+1 and constant==3154*D
    print(json.dumps({'scope':'original-price finite-height and explicit loss coefficient; cited source law and seed cap','height':D,'relative_slack':str(EPS),'alpha':str(ALPHA),'bernoulli_multiplier':str(ALPHA*(1+D*EPS)),'round_cases':result,'negative_controls_rejected':bad,'cone_cases':cone,'noncone_rejected':outside,'seed_dimension_loss_coefficient':mcoef,'constant_loss_exponent':constant,'dimension_expression':'994*100000*(4+2^(E+1)), E=(8*d+1)*m+3154*d'},indent=2))

if __name__=='__main__':main()
