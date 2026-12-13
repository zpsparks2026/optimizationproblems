"""A/B two-hole lower-bound robustness route with a cited alternate node law.
Own checkers only; no third-party source code or matching tables. Assertions required.
This checks the consequences of the node law in deletfsi v2 (pinned below),
not the kernel of that source proof or native falsIF.ai evidence.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import verify as v
import alternating_exact as a
import packed_certificate as p

PINS={v:'fa79883f272e082168f78de7671bc8c3524bfb5368f7366c49b1b760a27b6c66',a:'42c25498f97f60b5d220e052b5b1a684af8b01a466b354b32755ab981b546b03',p:'0eaa2d561d2ef3a1680430ebfc4e6bf1cbbba88dceac5ecdbc42eddcb41c1cbe'}
for mod,digest in PINS.items(): assert sha256(Path(mod.__file__).read_bytes()).hexdigest()==digest
SOURCE='deletfsi/cap-set-growth-constant@31f13067357a8e237af064b931f5fd94bdba61dc'
ETA=F('0.313456390457'); BETA_ZERO=F('0.288788'); DIM=994; F0=F('2.2292'); TILT=F('1.00001')
v.ETA=ETA;v.B={b:288788000000 for b in v.B}
SLACK=F(999999997,10**9); ALPHA=F(99,100); DELTA=F(1,10**7); D=131072
NTAIL=256; GROWTH=F(5,10**6); BLOCK=200000
ROUNDS=[
 ('2',('1.003495554162525','1.001367859402579','1.005684020631529','1.004809248263807'),'2.2293447','1.066660','1.052'),
 ('2.2293447',('1.003929671878351','1.001537206794417','1.006967615977622','1.005407259214142'),'2.2296859','1.241910','1.225'),
 ('2.2296859',('1.003930283986650','1.001537445543624','1.006969440872986','1.005408102778954'),'2.2296864','1.242180','1.225'),
 ('2.22967738322',('1.003930268708794','1.001537439584588','1.006969395324184','1.005408081724069'),'2.2296864','1.242180','1.225'),
]

def cd(a,b): return (a+b-1)//b

def wit(M,S,r,lower):
    A,B,C,D=(F(x,S) for x in M)
    assert min(A,B,C,D)>0 and r>max(A,D)
    l,h=(r-A)/B,C/(r-D)
    if not lower:l,h=h,l
    assert 0<l<h
    q=10**8;t=(l+h)*q/2; j=t.numerator//t.denominator
    assert l<F(j,q)<h
    return j,q

def check(M,S,r,lower,w):
    A,B,C,D=(F(x,S) for x in M); t=F(*w)
    if min(A,B,C,D,t)<=0:return False
    gaps=A+B*t-r,C+D*t-r*t
    return min(gaps)>=0 and min(A,C/t)>=F(1,2) if lower else max(gaps)<=0 and max(A,C/t)<=1

def exact_matrices(X,Y):
    for reverse in (False,True):
        A=a.matrix(X,Y,False,reverse=reverse);B=a.matrix(X,Y,True,1,reverse);C=a.matrix(X,Y,True,2,reverse)
        L=[u-v-w for u,v,w in zip(A,B,C)]
        U=a.matrix(X*TILT**(-718),Y*TILT**9,True,reverse=reverse)
        V=a.matrix(X*TILT**6,Y*TILT**(-137),True,reverse=reverse)
        yield ('reverse' if reverse else 'forward'),a.Q,L,U,V
    W0,W1,W2,W3=[p.table(*args) for args in ((X,Y,False),(X,Y,True),(X*TILT**(-718),Y*TILT**9,True),(X*TILT**6,Y*TILT**(-137),True))]
    A,B,C,U,V=p.mat(W0,0),p.mat(W1,1),p.mat(W1,2),p.mat(W2,0),p.mat(W3,0)
    yield 'packed',p.C,[p.lo(u-v-w) for u,v,w in zip(A,B,C)],list(map(p.hi,U)),list(map(p.hi,V))

def main():
    assert ALPHA*(1+D*DELTA)>1
    assert F(101,100)**69<2 and F(28,25)**6<2
    assert BLOCK*GROWTH==1
    assert a.finite()['cyclic_edges']==684
    allrows=[];controls=0
    for seed,raw,target,rr,uu in ROUNDS:
        z,tau,R,U=map(F,(seed,target,rr,uu)); beta=z/3
        params=tuple(F(x)*SLACK for x in raw);s,w,px,qx=params
        assert z<tau and z/2<F(28,25) and all(0<x<F(101,100) for x in params)
        tests,X,Y=v.pricecheck(z,params); assert all(tests)
        D0=12+44*s;N=48+2*D0*w;x=(4+4*z)/N;y=F(1,16);U0=beta*ETA*(3*x+180*y);r0=BETA_ZERO/(ETA*(3*x+180*y))
        terms=[(252,F(251,22),s**251),(641,640/D0,w**640),(144,137*x+6*y,px**137*qx**6),(182,3*r0+178*y,px**9*qx**718/U0**3)]
        inner=[]
        for b,t,h in terms:
            A=beta*ETA*t;B=beta*ETA;C=beta*BETA_ZERO;r=h*(1+DELTA)
            assert A>=ALPHA*r and A*r+B*C>=r*r
            bad=h*F(10001,10000);assert A*bad+B*C<bad*bad;controls+=1
            inner.append({'arity':b,'initial_ratio_lower_ppm':int(A/r*10**6),'recurrence_margin_lower_ppb':int((A*r+B*C-r*r)/h**2*10**9)})
        assert R>U and R**NTAIL>=8*U**NTAIL
        H=(F0/tau)**DIM;assert H>F(1,2) and R*H>1+GROWTH
        assert R>(tau/F0)**DIM>U
        methods=[]
        for label,S,L,U1,U2 in exact_matrices(X,Y):
            certs=[]
            for M,r,lower in ((L,R,True),(U1,U,False),(U2,U,False)):
                w=wit(M,S,r,lower);assert check(M,S,r,lower,w)
                bad=([0]*4 if lower else [2*x for x in M]);assert not check(bad,S,r,lower,w);controls+=1
                certs.append(w)
            methods.append(dict(method=label,scale=S,matrices=[L,U1,U2],vectors=certs))
        print('PASS',seed,'->',target,'4 inner comparisons, 9 exact matrix witnesses')
        allrows.append(dict(seed=seed,target=target,raw_params=raw,adjusted_params=[str(x) for x in params],R=rr,U=uu,inner=inner,methods=methods))
    # Universal constructive cutoff follows by the dyadic loss proof, not these finite samples.
    e=3154*D;g=7*D+2
    def width(m):
        E=g*cd(m-1,6)+e+cd(e,69)
        n=max(NTAIL,BLOCK*(E+3))
        return DIM*(n+1)
    widths=[];m=1
    for row in allrows[:3]:
        m=width(m);widths.append(m)
    for m0 in (1,2,6,7,10**6,10**25):
        assert (width(m0)//DIM-1)//BLOCK>=g*cd(m0-1,6)+e+cd(e,69)+3
    assert F(ROUNDS[2][2])>F('2.22967738323') and F(ROUNDS[2][2])<F('2.2296884')
    print('PASS 16 inner, 36 outer witnesses,',controls,'negative controls; direct binary seed widths',widths)
    result=dict(scope='conditional on published node-law and geometry, exact own A/B transfer; not a new primary record, no native or kernel receipt',source=SOURCE,eta=str(ETA),B=str(BETA_ZERO),height=D+1,chain_length=D,alpha=str(ALPHA),delta=str(DELTA),rounds=allrows,controls=controls,tail_cutoff=NTAIL,outer_margin=str(GROWTH),binary_seed_widths=widths)
    with open('alternate_node.json','w') as f:json.dump(result,f,indent=2);f.write('\n')
if __name__=='__main__':main()
