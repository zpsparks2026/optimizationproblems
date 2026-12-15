"""Author-side alternate interval evaluation of selected enclosures in Alex Gu,
PROOF.md and bounds.py, pinned 93d0b95156ebb653abf58e8f7fa80616efc75eb7.
Not a replay of original python-flint code; not native falsIF.ai or third-party.
"""
import json
from mpmath import iv
iv.dps=45
R=iv.mpf; Z=iv.mpc; I=Z(0,1); pi=iv.pi
sqrt=iv.sqrt; log=iv.log; exp=iv.exp; sin=iv.sin; cos=iv.cos; tan=iv.tan
conj=lambda z: Z(z.real,-z.imag)
acosh=lambda x: log(x+sqrt(x*x-1))
asinh=lambda x: log(x+sqrt(x*x+1))
atanh=lambda x: log((1+x)/(1-x))/2
sinh=lambda x:(exp(x)-exp(-x))/2
cosh=lambda x:(exp(x)+exp(-x))/2
tanh=lambda x:(exp(2*x)-1)/(exp(2*x)+1)
atan=lambda x:iv.atan2(x,R(1))
acos=lambda x:iv.atan2(sqrt(1-x*x),x)
asin=lambda x:iv.atan2(x,sqrt(1-x*x))
# Real and imaginary parts are directed intervals; explicit conjugation avoids
# mpmath 1.3 interval complex conjugation bug.
def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
s3=sqrt(R(3)); sigma=1/sqrt(1+s3); C=3+2*s3; b=(1+s3)/2
ell=2*acosh(b); kappa=2*pi/ell; alpha=acos(sqrt((1+b)/(1+C)))
de=asinh(2*sigma/(1-sigma**2)*sin(pi/12))
gamma=asin(tanh(atanh(sigma)-de)); rm=tanh(acosh(C)/4)
A=iv.gamma(R(1)/3)*iv.gamma(R(11)/12)*sigma/iv.gamma(R(1)/4)
t=R(3)/400; d=(1+2*sqrt(1-9*t*t/4))/3
aa=(1-d)/(d*t*t); bb=(1-d*d-t*t)/(d*t*t)
assert aa<R('0.7501') and R('0.5')<bb<R('0.501') and 1+t/d+aa*t*t<R('1.008')
def reflect(w):return -I/sigma+(sigma**(-2)-1)/(conj(w)-I/sigma)
poles=[reflect(exp(ell/2+I*gamma))*exp(ell/2),reflect(exp(ell-I*gamma))*exp(ell/2)]
us=[log(abs(z)) for z in poles]; vs=[-iv.arg(z) for z in poles]
# Fourier reciprocal on the strip. Use ordinary list polynomial convolution,
# keeping the outward error intervals supplied by the analytic argument.
p0=R('0.00434'); assert 1/(2*tanh(de/2)*cos(R('1.44')))<17 and exp(-kappa*R('1.44'))<p0
m0=tan(atan(sin(alpha)/sinh(ell/4))-pi/3); a=kappa*gamma
fc=1/(s3*A*2*cos(gamma)); r0=p0*exp(a)
assert 17*p0**3/(1-p0)<R('1.41e-6') and 17*r0**3/(1-r0)<R('1.79e-5')
rhs1=-m0/(2*ell)+R(['-0.00000141','0.00000141']);rhs2=(fc-1/ell)/2+R(['-0.0000179','0.0000179'])
d2=(rhs2+rhs1*sinh(a))/(cosh(2*a)-m0*sinh(a)); d1=rhs1+m0*d2
Y=[-ell*q for q in [d2,-d1,0,d1,d2]]
yn=2*ell*(abs(d1)+abs(d2)); zn=34*ell*p0**3/(1-p0)
assert yn+zn<R('0.047')
err=ell*(zn/(1-yn-zn)**2+yn**6/(1-yn)); assert err<R('8.6e-6')
powers=[[R(1)]]
for k in range(1,6):powers.append(conv(powers[-1],Y))
def fourier(n):
    return ell*sum(p[n+2*k] if n+2*k<len(p) else 0 for k,p in enumerate(powers))+R(['-0.0000086','0.0000086'])
c1,c2=fourier(1),fourier(2)
assert R('0.03814')<c1<R('0.03818') and R('0.00095')<c2<R('0.00102')
assert ell*zn+ell*R('0.047')**2/(1-R('0.047'))<R('0.004')
def kernel(n,v):
    x=n*kappa; return ((x-tan(v))*exp(-x*v)+(x+tan(v))*exp(-x*(pi-v)))/(1-exp(-2*pi*x))
qlow=R(0)
for u,v in zip(us,vs):
    r=exp(-kappa*v); tail=R('2.01')*kappa*r**3*(3-2*r)/(1-r)**2
    assert 3*kappa>tan(v) and 2*(1+exp(-3*kappa*pi))/(1-exp(-6*kappa*pi))<R('2.01')
    q12=s3/2*sum(c*((-1)**n-exp(-pi*n*kappa))*kernel(n,v)*sin(kappa*n*u) for n,c in [(1,c1),(2,c2)])
    qlow+=q12-s3/2*R('0.004')*tail
assert qlow>R('0.00045706')
print('q',qlow,flush=True)
# Logarithmic area from oriented geodesic sides, eight panels, degree 64.
def side(a,b,p):
    phi=lambda w:(w-a)/(w+conj(a))
    u=phi(b);w=phi(p)*conj(u)/abs(u);q=(w-rm)/(1-rm*w);delta=rm/8
    val=R(0)
    for j in range(8):
        x=(2*j-7)*delta;a1=delta/(x-q);a2=-delta*conj(q)/(1-x*conj(q));c=log(abs((x-q)/(1-x*conj(q))))
        assert abs(a1)<R('0.5') and abs(a2)<R('0.5') and abs(c)<2
        r=[c]; deriv=[]; z1=a1; z2=a2
        for n in range(1,65):
            r.append((z1-z2).real/n);deriv.append((z1-z2).imag);z1*=-a1;z2*=-a2
        poly=conv(r,deriv);val+=sum(2*poly[i]/(i+1) for i in range(0,len(poly),2))
    return val/(2*pi)
def bot(n):return exp(ell*n-I*alpha)
def top(n):return exp(ell*(2*n+1)/2+I*alpha)
def strip(p):return sum(side(bot(n),bot(n+1),p)+side(top(n),top(n-1),p) for n in range(-5,6))
L0=R('7.8'); assert 11*ell/2-us[1]>L0 and 0<us[0]<us[1] and alpha<vs[0]<vs[1]<pi/2
assert acosh(C)<R('2.56') and 2*cos(vs[0])/(1-2*exp(-L0))<R('0.64') and 2*cos(vs[0])/cos(alpha)/(1-exp(-2*L0))<R('1.1')
tail=4*R('0.65')*R('1.1')*R('2.56')/(2*pi)*exp(-2*L0)/(1-exp(-2*ell)); assert tail<R('2.1e-7')
rh=[bot(0),bot(1),top(1),top(0)];wd=sum(side(rh[j-1],rh[j],poles[1]) for j in range(4));w1,w2=map(strip,poles)
W=6*(w1+w2-wd+2*tail+R('1e-12')); assert W<R('0.500746')
print(json.dumps({k:str(v) for k,v in locals().copy().items() if k in ['A','d','c1','c2','qlow','tail','w1','w2','wd','W','err']},indent=2))
# Negative controls: overly optimistic margins are not certified.
assert not qlow>R('0.00046') and not W<R('0.50070')
print('PASS: both inherited q and W enclosures; both stricter unsupported controls rejected.')
