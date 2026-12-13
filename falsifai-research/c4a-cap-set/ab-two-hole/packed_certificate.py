"""4a A/B path: compact exact packed-polynomial certificate, frozen 2.2296884.
Run with Python 3, assertions enabled, beside the pinned predecessor verify.py.
No independent human review, Lean compilation or native validation asserted.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import verify as v
assert hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest() == 'fa79883f272e082168f78de7671bc8c3524bfb5368f7366c49b1b760a27b6c66'
S,C,E,B = 10**8,10**10,10**15,2**960
f,t = F('2.2292'),F('1.00001')
R = tuple(v.R)
assert len(R)==len(set(R))==27 and 2**(33*28)<B-1
bit=lambda r,k:(r>>k)&1
floor=lambda x:x.numerator//x.denominator
ceil=lambda x:-floor(-x)

def table(X,Y,up):
    A,D=X/f**7,(64+Y)/f**7
    a,b=floor(E*A),ceil(E*A); c,d=floor(E*D),ceil(E*D)
    assert a<=E*A<=b and c<=E*D<=d
    out=[]
    for n in (5,4):
        vals=[]
        for m,h in product(range(n+1),range(2)):
            w=A**m*D**(n-m)*F(2-h)/f*S
            l=F(a,E)**m*F(c,E)**(n-m)*F(2-h)/f*S
            u=F(b,E)**m*F(d,E)**(n-m)*F(2-h)/f*S
            q=ceil(w) if up else floor(w)
            assert (q-1<l<=u<=q) if up else (q<=l<=u<q+1)
            assert 0<=q<2**28
            vals.append(q)
        out.append(vals)
    return out

def mul(a,b):
    return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3])

def entry(W,s,z,k):
    M=(1,0,0,1)
    for p in range(28):
        A=[0]*4
        for r in R:
            if k and r==236 or p==14 and bit(r,2)!=s or p==27 and bit(r,5)!=1-z:continue
            i,j=bit(r,0),1-bit(r,1)
            a,b=(i,j) if p<14 else (1-j,1-i)
            m=sum(bit(r,h) for h in (2,3,5,6,7) if not (p==14 and h==2 or p==27 and h==5))
            w=W[int(p in (14,27))][2*m+bit(r,4)]
            P=3*(i+j)-2; Q=abs(i-j)-2*(1-bit(r,4))*(i+j-1); D=i-j
            g=0
            if k==1:g=(4*P-2*D if p<14 else 3*Q)-(1+i if p==0 else 0)+9
            if k==2:g=(3*Q-4*D if p<14 else 4*P)-(2-i if p==0 else 0)+9
            assert 0<=g<=25
            A[2*a+b]+=w*B**g
        M=mul(M,A)
    x=M[0]+M[3]
    return (x%B**252)%(B-1) if k else x

def mat(W,k):return [entry(W,s,z,k) for s,z in product(range(2),repeat=2)]
def lo(x):return x*C//S**28
def hi(x):return -(-x*C//S**28)
def witness(M,p,m,coef,lower):
    a,b,c,d=M; q=10**6
    u=(q*(a*q+b*p)-m*C*q,q*(c*q+d*p)-m*C*p)
    v=(F(a,C),F(c*q,C*p))
    return min(u)>=0 and min(v)>=coef if lower else max(u)<=0 and max(v)<=coef

rounds=[
('2.229206468135',('1.00393292983991549985','1.00153847849986080289','1.00697311688384330309','1.00541177178899027701'),'2.2296877',((1495412,1242940),(2147556,887200),(1497073,1225340)),([6446661827,4000736090,9638663239,5983964243],[3798838606,2362139491,5700241149,3544442427],[6340676723,3949479172,9478367582,5903883290])),
('2.229673076',('1.00393376695943995247','1.00153880501458002992','1.00697561071762903038','1.00541292546179172384'),'2.2296884',((1495413,1243300),(2147594,887500),(1497075,1225700)),([6448573807,4001924703,9641510921,5985735231],[3799956810,2362836023,5701912670,3545483628],[6342553920,3950650421,9481163099,5905627523]))]

def main():
    assert F(rounds[1][0])<F(rounds[0][2])
    for seed,params,target,certs,expected in rounds:
        tests,X,Y=v.pricecheck(seed,params);assert all(tests)
        W0,W1,W2,W3=[table(*a) for a in ((X,Y,False),(X,Y,True),(X*t**(-718),Y*t**9,True),(X*t**6,Y*t**(-137),True))]
        A,B1,B2,U,V=mat(W0,0),mat(W1,1),mat(W1,2),mat(W2,0),mat(W3,0)
        L=[lo(a-b-c) for a,b,c in zip(A,B1,B2)];U=list(map(hi,U));V=list(map(hi,V))
        assert (L,U,V)==expected and min(L+U+V)>0
        H=(F(target)/f)**994
        for M,(p,m),c,lower in zip((L,U,V),certs,(F('0.64'),F('0.38'),F('0.635')),(True,False,False)):
            assert witness(M,p,m,c,lower)
            assert not witness([0]*4 if lower else [2*x for x in M],p,m,c,lower)
            assert (F(m,10**6)>H) if lower else (F(m,10**6)<H)
        m=certs[0][1];u=max(certs[1][1],certs[2][1]);assert m>u and 320*m**81>=1015*u**81
        print('PASS',target,'20 packed entries, 88 row weights, 3 rational witnesses, cutoff N>=82')
if __name__=='__main__':main()
