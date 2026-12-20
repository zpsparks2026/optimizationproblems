from fractions import Fraction as F
from math import isqrt,factorial
from array import array
from hashlib import sha256
import sys,json
Q=2**112; K=24000; N=24822480

def atan(d,n):
    a=sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n));b=a+F((-1)**n,(2*n+1)*d**(2*n+1));return min(a,b),max(a,b)
a,b=atan(5,52);c,d=atan(239,24);S=2**144;r=isqrt(N*S*S)
cl=2*(16*a-4*d)*S/(r+1);ch=2*(16*b-4*c)*S/r
assert 0<cl<ch<1 and cl*(K+1)>1

def exp(x):
    s=sum((-x)**j/factorial(j) for j in range(21));return s-x**21/factorial(21),s
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
zl=fl(Q*exp(ch)[0]);zu=ce(Q*exp(cl)[1]);assert 0<zl<zu<Q
raw=open('coeff-independent.bin','rb').read();a=array('i');a.frombytes(raw)
if sys.byteorder!='little':a.byteswap()
assert len(a)==3000001
# Exact original G104 text hash checked separately if its serialization matches.
text=''.join(str(a[n])+'\n' for n in range(1,K+1)).encode()
assert sha256(text).hexdigest()=='6410281ca6dbbf09a336fb6b8b7534a115709783bf1bb1e25a5effdade8e087a'
lo=zl;hi=zu;Al=Ah=0;sl=sh=0

def add_product(l,h,u,v):
    p=[l*u,l*v,h*u,h*v];return min(p)//Q,-((-max(p))//Q)
for n in range(1,K+1):
    Al+=2*a[n]*Q//n;Ah+=-((-2*a[n]*Q)//n)
    nxtlo=lo*zl//Q;nxthi=(hi*zu+Q-1)//Q
    u=nxtlo//(n+1);v=(hi+n-1)//n
    l,h=add_product(Al,Ah,u,v);sl+=l;sh+=h
    lo,hi=nxtlo,nxthi
# constant cumulative sum beyond K+1, and separate omitted Fourier modes
rem=ce(F(hi,1)/(cl*(K+1)))
l,h=add_product(Al,Ah,0,rem);sl+=l;sh+=h
T=(2*hi*Q+Q-zu-1)//(Q-zu)
sl-=T;sh+=T
assert 1000*sl>10109*Q and 1000*sh<12725*Q
print(json.dumps(dict(K=K,Q=Q,Llo=sl,Lhi=sh,tail=T,coefficient_text_sha256=sha256(text).hexdigest(),old_range_replayed=True),sort_keys=True))
