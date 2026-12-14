"""Exact finite-stage rate binding, conditional on Lu's cited node law.
No new target, native receipt, or independent human verification.
"""
from fractions import Fraction as F
from itertools import product
import json

ETA = F(313436531305, 10**12)
B = {144:328092514121,182:328035264355,183:328032524173,252:327984670844,641:327904358794}
ROUNDS = [
    ('2.229206468135', ('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'), '2.2296877'),
    ('2.229673076', ('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'), '2.2296884'),
]
T = 1-F(3,10**8)
DELTA = F(4,10**6)
ALPHA = F(124,125)
HEIGHT = 2048


def le(a,b):
    return all(x<=y for x,y in zip(a,b))


def step(a,b,c,x,y):
    return a*x+b*y,c*x


def chain(m,n):
    a,b,c=m
    x,y=F(1),F(0)
    for _ in range(n):
        x,y=step(a,b,c,x,y)
    return x,y


def mixed(beta,y,e,b,u,v):
    return beta*e*(3*v*u**2+178*y*u**3), beta*e*u**3, beta*b*u**3


def heterogeneous(beta,y,e,b,us,vs):
    u0,u1,u2=us; v0,v1,v2=vs
    P=u0*u1*u2
    Z=v0*u1*u2+u0*v1*u2+u0*u1*v2+178*y*P
    return beta*e*Z,beta*e*P,beta*b*P


def heterogeneous_scaled(beta,y,e,b,us,vs):
    P=us[0]*us[1]*us[2]
    return tuple(P*t for t in (beta*e*(sum(v/u for u,v in zip(us,vs))+178*y),beta*e,beta*b))


def sequence(ms):
    x,y=F(1),F(0)
    for m in ms:
        x,y=step(*m,x,y)
    return x,y


def scaled(beta,y,e,b,u,v):
    k=(beta*e*(3*v/u+178*y),beta*e,beta*b)
    return tuple(u**3*x for x in k)


def certificate(m,h):
    a,b,c=m
    r=h*(1+DELTA)
    return min(a,b,c,h)>0 and a>=ALPHA*r and a*r+b*c>=r*r


def floor(x):
    return x.numerator//x.denominator


def main():
    assert ALPHA*(1+HEIGHT*DELTA)>1
    rows=[]; corners=0; order_checks=0; power_checks=0; heterogeneous_checks=0; sequence_checks=0; negative=0
    for seed,vals,target in ROUNDS:
        z=F(seed);s,v,p,q=(F(x)*T for x in vals)
        beta=z/3;d=12+44*s;N=48+2*d*v;x=(4+4*z)/N;y=F(1,16)
        e=ETA; b=F(B[182],10**12); ee=ETA; bb=F(B[183],10**12)
        u=beta*ee*(3*x+180*y); vv=beta*bb
        M=mixed(beta,y,e,b,u,vv)
        assert M==scaled(beta,y,e,b,u,vv)
        h=p**9*q**718
        tests=[(252,(beta*e*F(251,22),beta*e,beta*F(B[252],10**12)),s**251),
               (641,(beta*e*640/d,beta*e,beta*F(B[641],10**12)),v**640),
               (144,(beta*e*(137*x+6*y),beta*e,beta*F(B[144],10**12)),p**137*q**6),
               (182,M,h)]
        for arity,m,k in tests:
            assert certificate(m,k)
            a,cross,c=m;r=k*(1+DELTA)
            rows.append({'target':target,'arity':arity,'positive_gap_ppb_floor':floor((a*r+cross*c-r*r)/(k*k)*10**9),'initial_gap_ppb_floor':floor((a/r-ALPHA)*10**9)})
        # The matrix is a positive polynomial in the four rate variables.
        # The following finite corners corroborate, but do not replace, that proof.
        for factors in product((F(1),F(101,100),F(11,10)),repeat=4):
            E,C,EE,CC=(v*t for v,t in zip((e,b,ee,bb),factors))
            U=beta*EE*(3*x+180*y);V=beta*CC
            actual=mixed(beta,y,E,C,U,V)
            assert actual==scaled(beta,y,E,C,U,V)
            assert le(M,actual)
            corners+=1;order_checks+=3
            for n in (0,1,2,3):
                assert le(chain(M,n),chain(actual,n))
                power_checks+=1
        # Independent child laws and varying stages must still dominate the
        # simultaneous lower law. No averaging of V/U is used.
        extremes=[M]
        for factors in product((F(1),F(11,10)),repeat=8):
            E,C=e*factors[0],b*factors[1]
            us=tuple(u*t for t in factors[2:5]); vs=tuple(vv*t for t in factors[5:8])
            actual=heterogeneous(beta,y,E,C,us,vs)
            assert actual==heterogeneous_scaled(beta,y,E,C,us,vs)
            assert le(M,actual)
            heterogeneous_checks+=1
            if len(extremes)<9:
                extremes.append(actual)
        for ms in product(extremes[::2],repeat=3):
            assert le(chain(M,3),sequence(ms))
            sequence_checks+=1
        # Mutation: a V contribution must use the other two children's U.
        us=(u,u*F(11,10),u*F(12,10)); vs=(vv,vv*F(13,10),vv)
        good=heterogeneous(beta,y,e,b,us,vs)
        bad=beta*e*(sum(vs)*us[0]**2+178*y*us[0]*us[1]*us[2])
        assert bad!=good[0];negative+=1
        # An increased eta183 decreases V/U, but cannot decrease the full stage.
        up=u*F(11,10)
        assert vv/up < vv/u and le(M,mixed(beta,y,e,b,up,vv));negative+=1
        # Mutation: wrongly replace the first term 3 V U^2 by 3 V U.
        bad=(beta*e*(3*vv*u+178*y*u**3),M[1],M[2])
        assert bad!=scaled(beta,y,e,b,u,vv);negative+=1
        # Mutation: normalize the stage without restoring its full U^3 mass.
        bad=(beta*e*(3*vv/u+178*y),beta*e,beta*b)
        assert bad!=M;negative+=1
        # A single-rate change must not be confused with a different common law.
        # This control catches applying the actual ratio with the old child mass.
        bad=(beta*e*(3*vv/up+178*y)*u**3,M[1],M[2])
        assert bad[0]<M[0] and not le(M,bad);negative+=1
    out={'scope':'exact finite-height source-floor binding; cited common node law required','height':HEIGHT,'rounds':rows,'rate_corners':corners,'entry_order_checks':order_checks,'small_power_checks':power_checks,'heterogeneous_checks':heterogeneous_checks,'varying_stage_checks':sequence_checks,'negative_controls':negative,'uniform_height_bernoulli_factor':str(ALPHA*(1+HEIGHT*DELTA))}
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
