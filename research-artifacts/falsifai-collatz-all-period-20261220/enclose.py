from fractions import Fraction as F
from math import isqrt, factorial
from array import array
from hashlib import sha256
import sys,json
N=905548892880; K=3000000; Q=2**112

def atan_bounds(d,n):
    x=F(1,d); a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n)); b=a+(-1)**n*x**(2*n+1)/(2*n+1)
    return min(a,b),max(a,b)
a,b=atan_bounds(5,52); c,d=atan_bounds(239,24)
pl,ph=16*a-4*d,16*b-4*c
S=2**144; R=isqrt(N*S*S)
cl,ch=2*pl*S/(R+1),2*ph*S/R
assert 0<cl<ch<1

def exp_bounds(x):
    s=sum((-x)**j/factorial(j) for j in range(21))
    return s-x**21/factorial(21),s
zl=exp_bounds(ch)[0]; zh=exp_bounds(cl)[1]
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
L,U=fl(Q*zl),ce(Q*zh)
assert 0<L<U<Q
raw=open('coeff-independent.bin','rb').read(); A=array('i');A.frombytes(raw)
if sys.byteorder!='little': A.byteswap()
assert len(A)==K+1 and A[1]==1 and A[0]==0
chi=[0]+[1 if pow(i,95,191)==1 else -1 for i in range(1,191)]
lo=hi=Q; s=t=0
for n in range(1,K+1):
    lo=lo*L//Q; hi=(hi*U+Q-1)//Q
    a=2*A[n]*chi[n%191]
    assert abs(A[n])<=n
    x,y=(a*lo,a*hi) if a>=0 else (a*hi,a*lo)
    s+=x//n;t+=-((-y)//n)
# next upper power and tail from |a_n|<=n
next_hi=(hi*U+Q-1)//Q
T=(2*next_hi*Q+(Q-U)-1)//(Q-U)
assert 1000*(s-T)>1202*Q and 1000*(t+T)<1205*Q
# compare new enclosure nested in frozen 100-bit one
old_l=1524873505970161163244661900990; old_u=1526791022456700422730498753191
assert (s-T)*2**100>=old_l*Q and (t+T)*2**100<=old_u*Q
print(json.dumps(dict(K=K,Q=Q,zlo=L,zhi=U,tail=T,Llo=s-T,Lhi=t+T,coeff_sha256=sha256(raw).hexdigest(),nested=True),sort_keys=True))
