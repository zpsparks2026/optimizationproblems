"""Separate fixed-point directed arithmetic evaluation of Lu-v2 modified rates.
Inputs: authenticated compact source extraction and exact packet G result.
No imports of the submitted checkers. All transcendental bounds use exact
integer/rational comparisons, Decimal merely proposes an integer root.
"""
import json,sys,hashlib
from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import prod
from collections import Counter
from pathlib import Path
Q=10**30
fl=lambda x:x.numerator//x.denominator
low=lambda x:fl(F(x)*Q)
real=lambda x:F(x,Q)

def mul(a,b):return a*b//Q

def root(a,n):
    assert a>0 and n>0
    if n==1:return a
    rad=a*Q**(n-1)
    with localcontext() as c:
        c.prec=65
        k=int((Decimal(a)/Q)**(Decimal(1)/n)*Q)
    while k**n>rad:k-=1
    while (k+1)**n<=rad:k+=1
    assert k**n<=rad<(k+1)**n
    return k

def log_unit(x):
    assert 1<=x<=2
    v=(x-1)/(x+1)
    s=2*sum(v**(2*i+1)/F(2*i+1) for i in range(40))
    tail=2*v**81/(81*(1-v*v))
    return s,s+tail

l2,u2=log_unit(F(2))
def loglo(x):
    x=F(x);assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    y=x*F(2)**(-k)
    if y<1:k-=1;y*=2
    assert 1<=y<2
    l,_=log_unit(y)
    return real(low(l+k*(l2 if k>=0 else u2)))

D=[682,312,267,294,248,187,213,218,183,681,159,189,277,205,659,647,111,123,613,618,617,300,125,227,626,604,692,628,95,214,291,583,677,654,230,175,236,278,269,601,595,282,668,665,241,590,119,203,690,305,126,190,896,832,448]
assert len(set(D))==55
for a in D:
 for b in D:
  for c in D:
   assert a==b==c or ((a&b)|(b&c)|(c&a))&~(a&b&c)

def edge(mask,i):
    # Formula from Lu 6.2, independent direct pivot-product implementation.
    piv=[j for j in range(9) if mask>>j&1]
    factors=[F(16-2**sum(k<j for k in piv),16) if j in piv else F(2**sum(k<j for k in piv),16) for j in range(9)]
    return F(31,32)*prod(factors)*F(2)**(-(i+1-sum(j<i for j in piv)))

raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha256(raw).hexdigest()=='c15f1a40ec55469bc6a6cd5b1d83f5ed02ba1a6cc88cc3c6d8fa115b13a29500'
src=json.loads(raw);out=json.loads(Path(sys.argv[2]).read_text());G=F(int(out['G6_num']),int(out['G_den']))
x,y,p,u,v,r=(F(n,10**8) for n in (5226272,4970677,51047286,16779382,33515325,116058277));zz=F(1,3327);d=(1-zz)/(1+r);e=d*r;H=d*u+zz*v;R=(e*(1-p)+H*(1-(1-2*y)*p))/((1-2*x)*p);piR,piH,piM=(i/(1+H+R) for i in (R,H,F(1)))
bR,bH=1-2*x,1-2*y;BM=piR*bR+piH*bH
assert piM*((1-p)*e+H)==BM*p
Lo=5*(1-piM-BM)+BM*(2+p)+piM*(e*(2+p)+d*(1-u)+zz*(1-v));Lt=3*piM*zz;Lm=5-Lo-Lt
assert min(Lo,Lm,Lt)>0 and Lo+Lm+Lt==5
C=F(28878807,10**8);assert prod(1-F(1,2**i) for i in range(1,35))*(1-F(1,2**34))>C

def ent(p,a,b):return p*loglo(F(a)/p)+(1-p)*loglo(F(b)/(1-p))
def K(q):return ent(2*q,1,1)+q*loglo(2)+(1-2*q)*ent(p,10,10)

def evaluate(z):
    beta=z/3; tau=[None,Q,low(z)]
    for k in range(3,7):
        a=2**(k-1);port1,port2=(6,7) if k==3 else (0,1);m=[[F(0),F(0)],[F(0),F(0)]]
        for row in D:
            h=(row&~((1<<port1)|(1<<port2))).bit_count()
            m[(row>>port1)&1][1-((row>>port2)&1)]+=(real(tau[-1])/a)**h
        assert m[0][0]==m[1][1] and min(m[0][0],m[0][1],m[1][0])>0
        tau.append(a*root(low(m[0][0])+root(low(m[0][1]*m[1][0]),2),8))
    stars=src['stars'];assert len(stars)==187 and sum(len(a[2]) for a in stars)==400
    price=[low(real(tau[len(a)])*min(edge(m-side*(1<<i),i) for i in a)) for side,m,a in stars]
    eta0=low(beta*real(sum(price)));extra=src['extras'];used=set();total=0
    for mask,i,j,k,width in extra:
        assert j!=k and j not in used and k not in used and width>=1;used|={j,k}
        h=price[j]+price[k];cost=real(eta0)*C*F(95437,4*65536)*edge(mask,i)
        total+=mul(h,root(low(width*cost/real(h)),width))
    total+=sum(a for i,a in enumerate(price) if i not in used)
    eta=low(beta*real(total));pf=C*z*F(513,6*4096)
    xi={}
    for s,B in src['layouts'].items():
        j=int(s);L=Counter((j*(B-1)+i)//B for i in range(B));assert sum(k*n for k,n in L.items())==j*(B-1)
        ratio=F(prod(k**n for k,n in L.items()),j**(B-1))*sum(F(n,k) for k,n in L.items())
        xi[j]=mul(eta,root(low(real(eta)*pf*ratio),B-1))
    def mix(A,B,j):
        A,B=F(A),F(B);xi_j=real(eta if j in (37,46) else xi[j]);return real(mul(low(A),root(low(j*xi_j*B/A),j)))
    o=64+mix(128,8,182);c=12+mix(44,2,250);n=48+2*mix(c,1,639);m=mix(n,8*beta+mix(4+4*beta,beta,107),141);t0=mix(22+mix(30,4,85),4+mix(12,3,46),37)
    km=d*loglo(1+r)+e*loglo(1+1/r)+zz*loglo(real(xi[3327])/zz)+e*ent(p,5,5)+d*ent(u,2,10)+zz*ent(v,1,2)
    L=piR*K(x)+piH*K(y)+piM*km+Lo*loglo(o)+Lm*loglo(m)+Lt*loglo(t0)
    gamma=F(200712994189,2**38);margin=L+G+36*loglo(1/z);gm=loglo(z)+gamma*loglo(F(1,3))
    return {'target':str(z),'tau':[str(real(t)) for t in tau[1:]],'eta':str(real(eta)),'o':str(o),'m':str(m),'t0':str(t0),'L':str(L),'G':str(G),'margin':str(margin),'margin_float':float(margin),'gamma_margin':str(gm),'pass':margin>0 and gm>0}
rows=[evaluate(F(t)) for t in ('2.230432325','2.2304324','2.2304326')]
assert [r['pass'] for r in rows]==[True,True,False]
print(json.dumps(rows,indent=2))
