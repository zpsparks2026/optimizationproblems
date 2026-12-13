"""Direct binary-seed bridge for frozen A/B capacity candidate.
Run with Python 3 and assertions enabled. Requires the pinned own checkers
verify.py, alternating_exact.py and packed_certificate.py on PYTHONPATH.
Uses Lu's cited Lemma 5.1 and geometry, not his capacity theorem as seed.
No native/kernel/independent verification claimed.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import verify as v
import alternating_exact as a
import packed_certificate as p

assert sha256(Path(v.__file__).read_bytes()).hexdigest()=='fa79883f272e082168f78de7671bc8c3524bfb5368f7366c49b1b760a27b6c66'
assert sha256(Path(a.__file__).read_bytes()).hexdigest()=='42c25498f97f60b5d220e052b5b1a684af8b01a466b354b32755ab981b546b03'
assert sha256(Path(p.__file__).read_bytes()).hexdigest()=='0eaa2d561d2ef3a1680430ebfc4e6bf1cbbba88dceac5ecdbc42eddcb41c1cbe'
Z=F(2); TAU=F('2.229206468135'); F0=F('2.2292'); DIM=994
PARAMS=('1.003499028516638','1.001369196630327','1.005691250482995','1.004814062424025')
D=4096; ALPHA=F(99,100); DELTA=F(4,10**6)
R=F(1067,1000); U=F(1053,1000); NTAIL=160; T=F('1.00001')
OUTER_DELTA=F(6,100); BLOCK=17

def cd(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b

def floor(x):return x.numerator//x.denominator

def matrix_witness(M,S,r,lower):
    A,B,C,D=map(lambda x:F(x,S),M)
    assert min(A,B,C,D)>0 and r>max(A,D)
    l=(r-A)/B; h=C/(r-D)
    if not lower:l,h=h,l
    assert 0<l<h
    q=10**6; p=floor((l+h)*q/2); t=F(p,q)
    assert l<t<h
    return (q,p)

def check(M,S,r,lower,w):
    A,B,C,D=map(lambda x:F(x,S),M);q,p=w;t=F(p,q)
    assert min(A,B,C,D,q,p)>0
    gaps=(A+B*t-r,C+D*t-r*t)
    coeff=(A,C/t)
    if lower:return min(gaps)>=0 and min(coeff)>=F(1,2)
    return max(gaps)<=0 and max(coeff)<=1

tests,X,Y=v.pricecheck(Z,PARAMS);assert all(tests)
s,w,px,qx=map(F,PARAMS);beta=Z/3;eta=v.ETA
assert all(0<x<F(101,100) for x in (s,w,px,qx))
assert F(101,100)**69<2
D0=12+44*s;V=48+2*D0*w;x=(4+4*Z)/V;y=F(1,16)
U0=beta*eta*(3*x+180*y);r0=F(v.B[183],10**12)/(eta*(3*x+180*y))
terms=[(252,F(251,22),s**251),(641,640/D0,w**640),(144,137*x+6*y,px**137*qx**6),(182,3*r0+178*y,px**9*qx**718/U0**3)]
assert ALPHA*(1+D*DELTA)>1
inner=[]
for b,t,h in terms:
    A=beta*eta*t;B=beta*eta;C=beta*F(v.B[b],10**12);r=h*(1+DELTA)
    assert A>=ALPHA*r and A*r+B*C>=r*r
    inner.append(dict(arity=b,margin_ppb=floor((A*r+B*C-r*r)/h**2*10**9)))
# Explicitly exercise the failed prior initial factor on b=144.
assert any(beta*eta*t<F(124,125)*h*(1+DELTA) for b,t,h in terms)
assert R**NTAIL>=8*U**NTAIL
assert R**(NTAIL-10)<8*U**(NTAIL-10)
H=(F0/TAU)**DIM
assert H>1/2 and R*H>1+OUTER_DELTA
assert BLOCK*OUTER_DELTA>=1 and (BLOCK-1)*OUTER_DELTA<1
# Both exact traversal directions, plus independently evaluated packed polynomial enclosure.
assert a.finite()['cyclic_edges']==684
runs=[]; controls=0
for reverse in (False,True):
    all0=a.matrix(X,Y,False,reverse=reverse)
    l1=a.matrix(X,Y,True,1,reverse=reverse);l2=a.matrix(X,Y,True,2,reverse=reverse)
    L=[aa-b-c for aa,b,c in zip(all0,l1,l2)]
    U1=a.matrix(X*T**(-718),Y*T**9,True,reverse=reverse)
    U2=a.matrix(X*T**6,Y*T**(-137),True,reverse=reverse)
    runs.append((('reverse' if reverse else 'forward'),a.Q,L,U1,U2))
W0,W1,W2,W3=[p.table(*args) for args in ((X,Y,False),(X,Y,True),(X*T**(-718),Y*T**9,True),(X*T**6,Y*T**(-137),True))]
A,B1,B2,PU1,PU2=p.mat(W0,0),p.mat(W1,1),p.mat(W1,2),p.mat(W2,0),p.mat(W3,0)
PL=[p.lo(aa-b-c) for aa,b,c in zip(A,B1,B2)]
runs.append(('packed',p.C,PL,list(map(p.hi,PU1)),list(map(p.hi,PU2))))
output=[]
for label,S,L,U1,U2 in runs:
    certs=[]
    for M,r,lower in ((L,R,True),(U1,U,False),(U2,U,False)):
        w=matrix_witness(M,S,r,lower);assert check(M,S,r,lower,w)
        assert not check(M,S,F(107,100) if lower else F(105,100) if M==U2 else F(6,10),lower,w)
        controls+=1;certs.append(w)
    output.append(dict(method=label,scale=S,matrices=[L,U1,U2],vectors=certs))
    print('PASS',label,'3 exact matrix witnesses')
# Since L_z=1 for the binary cap, only remainder factors enter E0.
e=3154*D;E=e+cd(e,69);n=max(NTAIL,BLOCK*(E+3));m0=DIM*(n+1)
assert n>=NTAIL and n//BLOCK>=E+3
# H>1/2 costs one extra dyadic factor: c/4 * H > c/8.
assert F(1,8)*2**2<F(1) and F(1,8)*2**3==F(1)
# Subsequent frozen rounds: exact constants certified by dyadic_witness.py.
def later(m,block):
    d=2048;g=7*d+2;e=3154*d
    E=g*cd(m-1,6)+e+cd(e,69)
    return DIM*(block*(E+2)+1)
assert TAU==F('2.229206468135')
assert F('2.229673076')<F('2.2296877')
m1=later(m0,40000);m2=later(m1,333334)
print('PASS four inner finite-chain witnesses, nine matrix witnesses,',controls,'matrix mutation controls')
print('Direct strict seed width:',m0,'first frozen width:',m1,'final frozen width:',m2)
with open('direct_seed.json','w') as f:json.dump(dict(scope='source-law-dependent direct seed, no full kernel proof or enumerated cap',params=PARAMS,d=D,alpha=str(ALPHA),delta=str(DELTA),inner=inner,main_rate=str(R),tail_rate=str(U),tail_cutoff=NTAIL,outer_delta=str(OUTER_DELTA),block=BLOCK,runs=output,matrix_controls=controls,loss_exponent=E,macro_count=n+1,seed_width=m0,first_width=m1,final_width=m2),f,indent=2);f.write('\n')
