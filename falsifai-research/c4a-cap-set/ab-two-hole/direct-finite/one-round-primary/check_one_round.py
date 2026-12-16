#!/usr/bin/env python3
"""Exact fixed-target test; interpolate existing price rows, not target search."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json,sys

def check(ok, msg):
    if not ok: raise ValueError(msg)
def floor(a): return a.numerator//a.denominator
def ceil(a): return -floor(-a)
def down(a,grid): return F(floor(a*grid),grid)
def label(x): return str(x.numerator)+'/'+str(x.denominator)
ETA=F(10661655,33554432); B=F(320731,10**6); C=131; E=C*C-1; G=10**12; Q=10**22
Z=F('2.229671139'); TARGET=F('2.2297192')
Z0=F('2.229'); Z1=F('2.229709')
ROW0=tuple(map(F,['1.0039863924292','1.0015593062833','1.0070672748188','1.0054853775003','161.66047314','192.70212832']))
ROW1=tuple(map(F,['1.0039876846115','1.0015598085901','1.0070711124520','1.0054871577980','161.66126071','192.70235619']))

def price_test(z,R,x,b):
    a=z*ETA*b*x/3; w=z*C*B/(3*b*x)
    r=F(ceil(Q*R**b/a),Q); L=a*w**C
    # Exact ordinary inequality without floating logarithms.
    power_n=r.numerator**E; power_d=r.denominator**E
    pn=L.numerator*power_d; pd=L.denominator*power_n
    pass_=pn>pd
    H=1; S=1
    if pass_:
        while (pd+S*(pn-pd))*r.denominator<=pd*r.numerator:
            H+=1; S=1+C*C*S
        check((C**(2*H)-1)==E*S,'finite height geometric identity')
    return {'b':b,'r_grid':str(ceil(Q*R**b/a)),'pass':pass_,'finite_height':H if pass_ else None}

def price_row(z, row):
    s,v,p,q,X,O=row; D=12+44*s; N=48+2*D*v
    tests=[price_test(z,R,x,b) for R,x,b in [(s,F(1,22),249),(v,1/D,637),(p,(4+4*z)/N,141),(q,F(1,16),181)]]
    return tests, X<N*p, O<64+128*q

def matrix(row,coeff,t):
    X,O=row[-2:]; den=X.denominator*O.denominator; Xn=X.numerator*(den//X.denominator); On=O.numerator*(den//O.denominator)
    # Homogeneous integer Horner evaluation.
    def weight(A):
        total=0; op=1
        for v in reversed(A):
            total=total*Xn+int(v)*op; op*=On
        return total
    # Each cell is a polynomial of degree 138. t and prices rational.
    divisor=den**138*t.numerator**994
    W=[weight(c['admitted']) for c in coeff['cells']]
    check(W==[sum(int(v)*Xn**i*On**(138-i) for i,v in enumerate(c['admitted'])) for c in coeff['cells']],'homogeneous direct sum mismatch')
    J=[G*w*t.denominator**994//divisor for w in W]
    a,b,c,d=J; delta=b*c-(G-a)*(G-d)
    return J,delta

def main():
    raw=Path(sys.argv[1]).read_bytes(); digest=sha256(raw).hexdigest()
    check(digest=='37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840','source coefficient identity')
    coeff=json.loads(raw); check([(c['in'],c['out']) for c in coeff['cells']]==[(0,0),(0,1),(1,0),(1,1)],'cell order')
    check(all(len(c['admitted'])==139 for c in coeff['cells']),'degree')
    f=(Z-Z0)/(Z1-Z0)
    row=tuple(down(a+(b-a)*f,10**(13 if i<4 else 8)) for i,(a,b) in enumerate(zip(ROW0,ROW1)))
    tests,marked,ordinary=price_row(Z,row); J,delta=matrix(row,coeff,TARGET)
    check(all(t['pass'] for t in tests) and marked and ordinary and min(J)>0 and delta>0,'fixed target failed')
    a,b,c,d=J; r=G+10**7
    finite=b*c>(r-a)*(r-d) and r>max(a,d) and 2*a>=r and 2*b*c>=r*(r-a)
    check(finite,'finite vector bridge')
    controls=[]
    s,v,p,q,X,O=row; D=12+44*s; N=48+2*D*v
    for R,x,n in [(s,F(1,22),249),(v,1/D,637),(p,(4+4*Z)/N,141),(q,F(1,16),181)]:
        check(not price_test(Z,R+F(1,100000),x,n)['pass'],'inflated price accepted'); controls.append('price_'+str(n))
    _,bad=matrix(row,coeff,F('2.22973')); check(bad<0,'inflated target accepted'); controls.append('inflated_target')
    out=dict(finite_vector_bridge=finite,negative_controls=controls,scope='conditional fixed-target one-round certificate; source universal proof and human review still required',seed=label(Z),verified_seed_comparator='2.229671139787',target=label(TARGET),interpolation=label(f),row=list(map(label,row)),price_tests=tests,marked_price_pass=marked,ordinary_price_pass=ordinary,matrix_grid=J,det_margin=str(delta),pass_=all(t['pass'] for t in tests) and marked and ordinary and min(J)>0 and delta>0,coefficient_sha256=digest)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__': main()
