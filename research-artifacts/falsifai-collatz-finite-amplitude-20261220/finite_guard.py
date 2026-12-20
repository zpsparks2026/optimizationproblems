from fractions import Fraction as F
from math import ceil, floor, prod
from functools import lru_cache
A=F(4057470207,10**9); beta=F(435618001,10**9); eta=1-F(1,2**30)
Q=10**18; S=415037499278843818
@lru_cache(None)
def ln(x):
    assert 1<=x<=2
    t=(x-1)/(x+1); z=2*sum(t**i/i for i in range(1,128,2))
    return z,z+2*t**129/(129*(1-t*t))
l2,u2=ln(F(2))
def log2(x):
    x=F(x); e=x.numerator.bit_length()-x.denominator.bit_length(); u=x/F(2)**e
    if u<1:e-=1;u*=2
    lo,hi=ln(u);return e+lo/u2,e+hi/l2
assert F(S,Q)<2-log2(3)[1]<=2-log2(3)[0]<F(S+1,Q)
assert log2(3)[0]>F(15849625,10**7)>1+beta
assert log2(3)[0]>F(1584,1000) and log2(3)[1]+1/(2**20*l2)<F(1585,1000)
assert A*(1+F(1,3*2**68))**68<F(407,100)
def count(n):
    rows=[[3**k*2**(n-j) for k in range(j+1)] for j in range(n+1)]
    anchors={v for row in rows for v in row if v<=2**n and 100*rows[1][1]<=407*v}
    def inside(l,strict):
        def ok(v):return (v>l if strict else v>=l) and 100*v<=407*l
        if not(ok(rows[0][0]) and ok(rows[1][1])):return 0
        d=[0,1]
        for j in range(2,n+1):
            d=[((d[k] if k<j else 0)+(d[k-1] if k else 0)) if ok(v) else 0 for k,v in enumerate(rows[j])]
        return sum(d)
    return sum(inside(l,False)-inside(l,True) for l in anchors)
for n,c in [(68,21102592),(71,38273024)]:
    assert count(n)==c
    margin=beta-(ln(A/3)[1]+2*A*c/F(9*2**n))/l2
    assert margin>0
    print('prefix',n,c,'margin floor x 1e15',floor(10**15*margin))
D=1024
for r,t,cap in [(2,F(87169,100000),F(1812,1000)),(3,F(93265,100000),F(2449,1000))]:
    a=1 if r==2 else 3
    Z=sum(t**((2*w-1)**2) for w in range(-a,a+2))
    K=1+F(2*D,D-1)+(F(4*D*D,(D-1)**2) if r==3 else 0)
    assert Z>1
    margin=cap-(log2(Z)[1]+K*log2(1/t)[1]);assert margin>0
    print('single charge',r,'margin ppm',floor(10**6*margin))
# conservative common geometry guards. j>=32768, use theta>=1/2; p<=6.
j=32768; D4=32768; G=131072
assert 3*(ceil(F(6*(j+1)+6,1)/F(15849625,10**7))+2)<128*j
assert 128*j*3*D4*(G+1)*2**30 < 2**(j//2)
assert 2**(j//2)>2*D4 and 2**(2*j//5)>256*D4
assert 2**(j//2)>2**5 and 2**(4*j//5)>2**7
assert 4194304//2>=767*766 and 2**(j//2)>Q
for L in (767,768):assert 4*sum(3*t+1 for t in range(L+1))<=12*L*(L+1)
# source-linked four-group rate bound; independently replayed in groups.py
rho=F(1254336,10**6)
for J,q in [(4194304,F(20267,5000)),(50000000,F(405433,100000))]:
    ms=[]
    for r,ps in [(1,[F(1),F(5,2)]),(2,[F(5,2),F(3),F(19,5)]),(3,[F(19,5),F(4),F(22,5)]),(4,[F(22,5),F(5),1+q])]:
        d=1024 if r<4 else D4
        f=prod(1+2**(s+6)*d**(s+1) for s in range(r-1))
        overhead=r*(1+(128*J-1).bit_length())+(f-1).bit_length()+(2*r+1 if r<4 else (512*d).bit_length())
        rate=beta/eta*{1:F(1),2:F(1812,1000),3:F(2449,1000)}[r] if r<4 else rho
        for p in ps:
            lo=(1 if r==1 else min(r,p-1) if r<4 else min(4,(3*p+1)/4))*J-overhead
            hi=rate*((p*(J+1)+6)/F(15849625,10**7)+1)
            ms.append(floor(lo-hi))
    assert len(ms)==11 and min(ms)>0
    print('entropy band',J,'floors',ms)
# 4th order filter
P={0:1,27:-2,54:1}; R={3:1,19:-1,35:-1,51:1}; c=F(729,512)
for i in range(4):assert sum(v*k**i for k,v in P.items())==c*sum(v*k**i for k,v in R.items())
m=2**20; H=54
assert beta+F(H,m)<F(504,1000) and F(510,1000)+beta+F(H,m)<1
assert 4*(1+c)*2<24 and F(6,1)*c/(1-F(6,m))<11
assert 88*H*H<m*m and H**4<2**24
assert (3-F(7451,2500))*16777216>24
bands=[(0,32768),(32768,1048576),(1048576,4194304),(4194304,16777216),(16777216,50000000),(50000000,3200089197)]
assert all(bands[i][1]==bands[i+1][0] for i in range(len(bands)-1))
assert A<F(97,20) and A<F(81,16)
print('PASS six exact joined finite bands; final right endpoint inclusive',bands[-1][1])
