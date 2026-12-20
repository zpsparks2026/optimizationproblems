"""Exact final rate audit: retrieve pinned source files yourself (see PROOF.md).
Run packet6.py in a clean directory first; its exact output is the G input.
--compact is the internal authenticated extraction replay, not an upstream archive.
"""
from packet2tag import *
from decimal import Decimal,localcontext
from math import prod
from pathlib import Path
from verify_support import D,valid,matrix,pol
import hashlib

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
def rate(z,stars,extras,layouts):
    assert len(stars)==187 and sum(len(a[2])for a in stars)==400
    C=F(28878807,10**8);assert prod(1-F(1,2**i)for i in range(1,35))*(1-F(1,2**34))>C
    tau=[F(0),F(1),z]
    for j in range(3,7):
        h=2**(j-1);a=tau[-1]/h;M=pol(matrix(D,10,*((6,7)if j==3 else(0,1))),a)
        A,B=M[0];C1,D1=M[1];assert A==D1 and min(A,B,C1)>0
        tau.append(h*rootlo(A+rootlo(B*C1,2),8))
    prices=[tau[len(arms)]*min(edgeweight(mask-side*(1<<i),i)for i in arms)for side,mask,arms in stars]
    eta0=z*sum(prices)/3;cost=C*F(95437,65536)/4;used=set();b0=F(0)
    for mask,i,j,k,width in extras:
        assert j!=k and j not in used and k not in used and width>0
        used.update([j,k]);here=prices[j]+prices[k]
        b0+=here*rootlo(width*eta0*cost*edgeweight(mask,i)/here,width)
    b0+=sum(price for j,price in enumerate(prices)if j not in used)
    eta=z*b0/3;pf=C*z*513/(6*4096);xi={}
    for j,B in layouts.items():
        lengths=[(j*(B-1)+i)//B for i in range(B)]
        assert sum(lengths)==j*(B-1) and 1<=min(lengths)<=max(lengths)<=j
        P=prod(lengths);ratio=F(sum(P//k for k in lengths),j**(B-1));xi[j]=eta*rootlo(eta*pf*ratio,B-1)
    def mix(A,B,j):return A*rootlo((eta if j in(37,46)else xi[j])*B*j/A,j)
    o=64+mix(128,8,182);c=12+mix(44,2,250);n=48+2*mix(c,1,639)
    m=mix(n,8*z/3+mix(4+4*z/3,z/3,107),141);t0=mix(22+mix(30,4,85),4+mix(12,3,46),37)
    pi=[i/(1+H+R)for i in(R,H,F(1))];BM=pi[0]*(1-2*x)+pi[1]*(1-2*y)
    assert pi[2]*((1-p)*e+H)==BM*p and min(pi)>0 and 0<2*x<1 and 0<2*y<1 and all(0<k<1 for k in(p,u,v,zeta))
    Lo=5*(1-pi[2]-BM)+BM*(2+p)+pi[2]*(e*(2+p)+d*(1-u)+zeta*(1-v));Lt=3*pi[2]*zeta;Lm=5-Lo-Lt
    assert min(Lo,Lt,Lm)>0
    def ent(t,a,b):return t*ln(F(a)/t)+(1-t)*ln(F(b)/(1-t))
    def K(t):return ent(2*t,1,1)+t*ln(F(2))+(1-2*t)*ent(p,10,10)
    km=d*ln(1+r)+e*ln(1+1/r)+zeta*ln(xi[3327]/zeta)+e*ent(p,5,5)+d*ent(u,2,10)+zeta*ent(v,1,2)
    return pi[0]*K(x)+pi[1]*K(y)+pi[2]*km+Lo*ln(o)+Lm*ln(m)+Lt*ln(t0)
def digest(b):return hashlib.sha256(b).hexdigest()
if __name__=='__main__':
    valid(D,10)
    if sys.argv[1]=='--compact':
        inp=json.loads(Path(sys.argv[2]).read_bytes());mode='authenticated compact extraction'
    else:
        tables_raw=Path(sys.argv[1]).read_bytes();cert_raw=Path(sys.argv[2]).read_bytes()
        assert digest(tables_raw)=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f'
        assert digest(cert_raw)=='7c3db033aef5bfec777d50e45396cf9d45deb0a319d19aa9415174da94bb2b17'
        t=json.loads(tables_raw);c=json.loads(cert_raw);inp={'stars':t['stars'],'extras':c['extra_base'],'layouts':c['jB']};mode='raw source'
    assert digest(json.dumps(inp,separators=(',',':')).encode())=='c15f1a40ec55469bc6a6cd5b1d83f5ed02ba1a6cc88cc3c6d8fa115b13a29500'
    res=json.loads(Path(sys.argv[3]).read_text());assert res['histograms']==155346
    G=F(int(res['G6_num']),int(res['G_den']));assert G==F(6389890582256500735739023979702211386752761457,3802951800684688204490109616128000000000000000000)
    out=[]
    for target in ('2.230432325','2.2304324','2.2304326'):
        z=F(target);L=rate(z,inp['stars'],inp['extras'],{int(j):B for j,B in inp['layouts'].items()});g=ln(z)+gamma*ln(F(1,3));m=L+G+36*ln(1/z)
        assert g>0 and (m>0)==(target!='2.2304326')
        row={'target':str(z),'mode':mode,'L':str(L),'G':str(G),'margin':str(m),'gamma_margin':str(g)};print(row,flush=True);out.append(row)
    Path('FINAL_RATE.json').write_text(json.dumps(out,indent=2)+'\n')
