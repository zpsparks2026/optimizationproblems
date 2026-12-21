from packet2tag import *
from decimal import Decimal,localcontext
from math import prod
from pathlib import Path
import hashlib
D=tuple(map(int,'682 312 267 294 248 187 213 218 183 681 159 189 277 205 659 647 111 123 613 618 617 300 125 227 626 604 692 628 95 214 291 583 677 654 230 175 236 278 269 601 595 282 668 665 241 590 119 203 690 305 126 190 896 832 448'.split()))
def rootlo(x,n):
    B=10**22
    with localcontext() as ctx:
        ctx.prec=60
        a=int((Decimal(x.numerator)/Decimal(x.denominator))**(Decimal(1)/Decimal(n))*B)
    while F(a,B)**n>x:a-=1
    while F(a+1,B)**n<=x:a+=1
    assert 0<F(a,B)**n<=x<F(a+1,B)**n
    return F(a,B)
def ln(x):return F(log_lower(x.numerator,x.denominator),S)
def edgeweight(mask,i):
    k=0;N=1
    for j in range(9):
        on=bool(mask&(1<<j));N*=16-2**k if on else 2**k;k+=on
    return F(31*N,32*16**9*2**(i+1-(mask&((1<<i)-1)).bit_count()))
def rate(s,stars,extras,layouts,new=True):
    assert len(stars)==187 and sum(len(a[2])for a in stars)==400
    C=F(28878807,10**8);assert prod(1-F(1,2**i)for i in range(1,35))*(1-F(1,2**34))>C
    tau=[F(0),F(1),s]
    for j in range(3,7):
        h=2**(j-1);a=tau[-1]/h
        if new:
            i,k=(6,7)if j==3 else(0,1);M=[[F(0),F(0)],[F(0),F(0)]]
            for mask in D:M[(mask>>i)&1][1-((mask>>k)&1)]+=a**(mask&~((1<<i)|(1<<k))).bit_count()
            A,B=M[0];Cc,D1=M[1];assert A==D1;l=8
        elif j==3:A,B,Cc,l=a**4+28*a**5+54*a**6+28*a**7+a**8,8*a**5+40*a**6+24*a**7+8*a**8,8*a**4+56*a**5+56*a**6+8*a**7,14
        elif j==4:A,B,Cc,l=10*a**3,6*a**5,F(1),6
        else:A,B,Cc,l=6*a**3+a**4,a**2+4*a**4,4*a**2+4*a**3,6
        assert min(A,B,Cc)>0
        tau.append(h*rootlo(A+rootlo(B*Cc,2),l))
    prices=[tau[len(arms)]*min(edgeweight(mask-side*(1<<i),i)for i in arms)for side,mask,arms in stars]
    eta0=s*sum(prices)/3;cost=C*F(95437,65536)/4;used=set();b0=F(0)
    for mask,i,j,k,width in extras:
        assert j!=k and j not in used and k not in used and width>0
        used.update([j,k]);here=prices[j]+prices[k]
        b0+=here*rootlo(width*eta0*cost*edgeweight(mask,i)/here,width)
    b0+=sum(price for j,price in enumerate(prices)if j not in used)
    eta=s*b0/3;pf=C*s*513/(6*4096);xi={}
    for j,B in layouts.items():
        lengths=[(j*(B-1)+i)//B for i in range(B)]
        assert sum(lengths)==j*(B-1) and 1<=min(lengths)<=max(lengths)<=j
        P=prod(lengths);ratio=F(sum(P//k for k in lengths),j**(B-1));xi[j]=eta*rootlo(eta*pf*ratio,B-1)
    def mix(A,B,j):return A*rootlo((eta if j==37 else xi[j])*B*j/A,j)
    o=64+mix(128,8,182);c=12+mix(44,2,250);n=48+2*mix(c,1,639)
    m=mix(n,8*s/3+mix(4+4*s/3,s/3,107),141);t0=mix(22+mix(30,4,85),6+mix(10,2,57),37)
    pi=[i/(1+H+R)for i in(R,H,F(1))];BM=pi[0]*(1-2*x)+pi[1]*(1-2*y)
    assert pi[2]*((1-p)*e+H)==BM*p and min(pi)>0
    Lo=5*(1-pi[2]-BM)+BM*(2+p)+pi[2]*(e*(2+p)+d*(1-u)+zeta*(1-v));Lt=3*pi[2]*zeta;Lm=5-Lo-Lt
    assert min(Lo,Lt,Lm)>0
    def ent(t,a,b):return t*ln(F(a)/t)+(1-t)*ln(F(b)/(1-t))
    def K(t):return ent(2*t,1,1)+t*ln(F(2))+(1-2*t)*ent(p,10,10)
    km=d*ln(1+r)+e*ln(1+1/r)+zeta*ln(xi[3327]/zeta)+e*ent(p,5,5)+d*ent(u,2,10)+zeta*ent(v,1,2)
    return pi[0]*K(x)+pi[1]*K(y)+pi[2]*km+Lo*ln(o)+Lm*ln(m)+Lt*ln(t0)
def digest(b):return hashlib.sha256(b).hexdigest()
if __name__=='__main__':
    if sys.argv[1]=='--compact':inp=json.loads(Path(sys.argv[2]).read_bytes())
    else:
        tr=Path(sys.argv[1]).read_bytes();cr=Path(sys.argv[2]).read_bytes()
        assert digest(tr)=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f'
        assert digest(cr)=='7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17'
        t=json.loads(tr);c=json.loads(cr);inp={'stars':t['stars'],'extras':c['extra_base'],'layouts':c['jB']}
    assert digest(json.dumps(inp,separators=(',',':')).encode())=='c15f1a40ec55469bc6a6cd5b1d83f5ed02ba1a6cc88cc3c6d8fa115b13a29500'
    res=json.loads(Path(sys.argv[3]).read_text());assert res['histograms']==155346
    G=F(int(res['G5_num']),int(res['G_den']));assert G==F(440884771309095709188234228355830105138228510654,262403674247243486109817563512832000000000000000000)
    s=F(2230431461,10**9);z=F(5576081,2500000);args=(inp['stars'],inp['extras'],{int(j):B for j,B in inp['layouts'].items()})
    L=rate(s,*args);old=rate(s,*args,False)
    def margin(L,z):return L+G+36*ln(1/z)+ln(s/z)/207
    m=margin(L,z); bad=margin(L,F('2.2304326')); baseline=margin(old,z)
    assert m>F(1,10**6) and bad<0 and baseline<0
    assert ln(z)+gamma*ln(F(1,3))>0
    assert z-F(89217293,40000000)==F(3,40000000)
    out={'L_seed':str(L),'G5':str(G),'margin':str(m),'margin_approx':float(m),'inflated_control':str(bad),'inflated_approx':float(bad),'old_projective_control':str(baseline),'old_projective_approx':float(baseline),'gamma_margin':str(ln(z)+gamma*ln(F(1,3)))}
    print(json.dumps(out,indent=2));Path('MINIMAL_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
