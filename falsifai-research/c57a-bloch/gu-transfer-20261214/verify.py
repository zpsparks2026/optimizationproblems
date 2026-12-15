from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, localcontext

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

S=10**45
def sqrt_bounds(x):
    assert x >= 0
    k=isqrt((x.numerator*S*S)//x.denominator)
    lo,hi=F(k,S),F(k+1,S)
    assert lo*lo<=x<hi*hi
    return lo,hi

def dec_up(x, digits=30):
    n=-((-x.numerator*10**digits)//x.denominator)
    with localcontext() as ctx:
        ctx.prec=80
        return str(Decimal(n).scaleb(-digits))

t=F(3,400); W=F('0.500746'); X0=F('0.21767'); EL=F('0.086738'); EU=F('0.086739'); q=F('0.00045706')
A=F('0.471861653452681784874468793612')
rlo,rhi=sqrt_bounds(1-9*t*t/4)
dlo,dhi=(1+2*rlo)/3,(1+2*rhi)/3
assert 0<dlo<=dhi<1
ahi=(1-dlo)/(dlo*t*t)
blo=(1-dhi*dhi-t*t)/(dhi*t*t)
bhi=(1-dlo*dlo-t*t)/(dlo*t*t)
assert F('0.75')<ahi<F('0.7501') and F('0.5')<blo<=bhi<F('0.501')
tr=dhi+(1+t*t)/dlo
_,disc=sqrt_bounds(tr*tr-4)
N=(tr+disc)/2
assert 1<=N<=1+t/dlo+ahi*t*t and N<F('1.008')
_,Wroot=sqrt_bounds(W); _,Eroot=sqrt_bounds(EU); _,r21=sqrt_bounds(F(21))
eg=F('0.000001')*F('0.56375')*r21; es=F('0.000161')
ex=(2*Wroot+eg)*eg+es*(Wroot+eg)**2/2
eb=(1/dlo+t*bhi/2)*(es*(Wroot+eg)+eg)+t*(ahi-blo/2)*eg
assert 0<ex<F('0.00006') and 0<eb<F('0.00014')
Elo,_=sqrt_bounds(EL)
assert Elo>eb
X=X0-ex; correction=(Elo-eb)**2
assert X>0 and correction>0
L=-6*t*q/dhi+t*t*(ahi*W-blo*X-correction/N)
assert -1<L<0
# exp(x) <= 1+x+x^2/2 on x<=0 by the Taylor remainder.
B=A*(1+L+L*L/2)
T=F('0.471856745322')
assert B<T<F('0.4718567477186258')<F('0.47185675')
# Negative controls: a tighter ceiling and the original coarse estimates
# do not establish the new claim.
assert B>F('0.47185674531')
coarseL=-6*t*q/dhi+t*t*(F('0.7501')*W-(X0-F('0.00006'))/2-(EL-2*F('0.00014')*Eroot)/F('1.008'))
coarseB=A*(1+coarseL+coarseL*coarseL/2)
assert coarseB>T
for k,v in [('d upper',dhi),('a upper',ahi),('b lower (display rounded up only)',blo),('b upper',bhi),('norm upper',N),('X error upper',ex),('field error upper',eb),('log k upper',L),('B upper',B),('coarse B upper',coarseB),('Gu reported envelope lower minus new ceiling',F('0.4718567477186258')-T)]:
    print(k,dec_up(v))
print('PASS (conditional scalar transfer; no underlying geometry or native replay)')
