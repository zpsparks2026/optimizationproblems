'''Directed Decimal evaluation of the positive scalar bounds in Du's pinned
verify_e_head_flint, N=2403,F=1792. This is arithmetic only, not proof of
Peng Appendix A or physical coefficient enclosures. No third-party data bundled.
Usage: python ehead_decimal.py original_physical.json [precision]
'''
from decimal import Decimal as D, Context, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction as Q
from math import factorial, comb
from hashlib import sha1
import json,sys
N,F,M=2403,1792,60
P=48
SRC='047483ec8440c8ce7e9f420874a43bdddf065df3'
def contexts(p):
 global U,L,H
 U=Context(prec=p,rounding=ROUND_CEILING,Emin=-999999,Emax=999999)
 L=Context(prec=p,rounding=ROUND_FLOOR,Emin=-999999,Emax=999999)
 H=Context(prec=p,rounding=ROUND_HALF_EVEN,Emin=-999999,Emax=999999)
contexts(P)
class I:
 def __init__(self,x,y=None):
  if isinstance(x,I): self.l,self.u=x.l,x.u; return
  if isinstance(x,Q):
   self.l=L.divide(D(x.numerator),D(x.denominator));self.u=U.divide(D(x.numerator),D(x.denominator));return
  self.l=D(x);self.u=D(x if y is None else y)
 def __add__(a,b):
  b=I(b);return I(L.add(a.l,b.l),U.add(a.u,b.u))
 __radd__=__add__
 def __neg__(a):return I(a.u.copy_negate(),a.l.copy_negate())
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b); pairs=[(a.l,b.l),(a.l,b.u),(a.u,b.l),(a.u,b.u)];return I(min(L.multiply(x,y) for x,y in pairs),max(U.multiply(x,y) for x,y in pairs))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b)
  if b.l<=0<=b.u:raise ValueError('zero denominator')
  return a*I(L.divide(D(1),b.u),U.divide(D(1),b.l))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  if not isinstance(n,int):raise TypeError('integer powers only')
  if n<0:return 1/(a**(-n))
  r=I(1)
  while n:
   if n&1:r=r*a
   n//=2
   if n:a=a*a
  return r
 def sqrt(a):
  if a.l<0:raise ValueError('sqrt domain')
  return I(max(D(0),L.next_minus(H.sqrt(a.l))),U.next_plus(H.sqrt(a.u)))
 def exp(a):return I(max(D(0),L.next_minus(H.exp(a.l))),U.next_plus(H.exp(a.u)))
 def cosh(a):return (a.exp()+(-a).exp())/2
 def sinh(a):return (a.exp()-(-a).exp())/2

def atan_bounds(x,n=64):
 a=sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0));return a,a+x**(2*n+1)/Q(2*n+1)
def pi_interval():
 a,b=atan_bounds(Q(1,5));c,d=atan_bounds(Q(1,239));return I(I(16*a-4*d).l,I(16*b-4*c).u)
def sqrtu(x):return U.next_plus(H.sqrt(x))
def mul(a,b):return U.multiply(a,b)
def add(a,b):return U.add(a,b)
def upsum(xs):
 s=D(0)
 for x in xs:s=add(s,x)
 return s

def run(phys):
 pi=pi_interval();c=(2/pi).sqrt();delta=pi/20
 amps=[I(abs(Q(z['amplitude']))) for z in phys['outer_profile']];freqs=[I(abs(Q(z['frequency']))) for z in phys['outer_profile']]
 amp=sum(amps,I(0));deriv=sum((a*w for a,w in zip(amps,freqs)),I(0))
 fac=[D(factorial(k)) for k in range(N+M+1)]
 mom=[D(1),c.u]
 for k in range(2,N+M+1):mom.append(mul(D(k-1),mom[k-2]))
 phsum=upsum(U.divide(mul(mom[j+M],mom[j+M]),fac[j]) for j in range(N+1))
 phase=(c*amp**(M+1)/I(fac[M+1])*I(sqrtu(phsum))).u
 # Positive recurrence: sqrt((j+m-1)!/j!) t^{-(j+m-1)/2}
 # multiplied by a^m/m!, so no interval cancellation.
 def mehler(t,a,da):
  mult=(c/(1-t*t).sqrt().sqrt()).u
  inv=(1/t).sqrt().u
  coeff=[U.divide(a.u,D(m)) for m in range(1,M+1)]
  roots=[sqrtu(D(k)) for k in range(N+M+1)]
  step=[mul(roots[k],inv) for k in range(N+M+1)]
  hu=D(1);s=D(1);sp=D(1)
  for m in range(1,M+1):
   hu=mul(mul(hu,coeff[m-1]),step[m]);s=add(s,hu)
   if m<M:sp=add(sp,hu)
  out=[mul(mult,add(s,mul(da.u,sp)))]
  tp=D(1)
  for j in range(1,N+1):
   # sqrt(j) lower endpoint, to make base quotient upper
   rtlo=L.next_minus(H.sqrt(D(j)))
   term=U.divide(tp,rtlo);acc=term
   for m in range(1,M+1):
    term=mul(mul(term,coeff[m-1]),step[j+m-1]);acc=add(acc,term)
   out.append(mul(mult,acc));tp=mul(tp,inv)
  return out
 t=I(Q(997,1000));beta=I(Q(1,3));ap=1+t;base=mehler(t,amp,deriv)
 ell=I(abs(Q(phys['linear'])));sines=[I(abs(Q(q))) for q in phys['sine_coefficients']];ws=[I(abs(Q(phys['frequency_step'])*(i+1))) for i in range(len(sines))]
 var=4*ell*ell;D0=4*sum(sines,I(0));sig=var.sqrt();C=beta*D0*D0/(2*ap*(1-beta));cL=beta*1600/(2*(ap+2*beta*var));mu=(beta*var/(2*ap)).sqrt();e3=(-3*cL).exp();ec=(C-cL).exp()
 if (2*e3).u>=1:raise ValueError('alias convergence')
 aa0=(2*(D0+sig+40*mu)*ec/(1-2*e3)).u;aa=(2*ec/(1-e3)).u
 aliases=[mul(base[0],aa0)]+[mul(v,aa) for v in base[1:]]
 y=I(Q(1,8));T=F*delta;den_inv=1/((2*pi*y*640).exp()-1);gx=2*(y*y/2).exp()*den_inv
 # DN recurrence for binomial(N,k)/k! * y^(2k)
 term=I(1);dn=I(1)
 for k in range(1,N+1):term=term*(N-k+1)*y*y/(k*k);dn=dn+term
 mass=((1+gx)*(1+gx*dn)).sqrt();Bim=ell*y+sum((v*(w*y).sinh() for v,w in zip(sines,ws)),I(0))
 xstrip=2*dn.sqrt()*(y*y/2+T*Bim).exp()*den_inv
 z=32/(2*ap).sqrt();erfc=(-z*z).exp()/(z*pi.sqrt()) # standard upper bound, not equality
 xtail=(1-t*t).sqrt().sqrt()**(-1)*(1/t).sqrt()**N*ap.sqrt()*erfc
 xbin=mass*(T/100)**73/I(fac[73]);eta=I(N+1).sqrt()*(xstrip+xtail+xbin);tensor=4*eta+6*eta**2+4*eta**3+eta**4
 harm=sum((I(Q(1,n)) for n in range(1,F+1)),I(0));inner0=(c*ap.sqrt()*harm*tensor).u;inn=(c*delta*F*ap.sqrt()*tensor).u
 inner=[mul(inner0,base[0])]+[mul(inn,v) for v in base[1:]]
 best=[None]*(N+1)
 for tq in [Q(90,100),Q(94,100),Q(96,100),Q(98,100),Q(99,100),Q(995,1000),Q(998,1000)]:
  tt=I(tq)
  for yq in [Q(15,100),Q(25,100),Q(35,100),Q(45,100),Q(55,100),Q(70,100)]:
   y=I(yq);cs=[(w*y).cosh() for w in freqs];a=sum((v*h for v,h in zip(amps,cs)),I(0));da=sum((v*w*h for v,w,h in zip(amps,freqs,cs)),I(0));factor=(1+tt).sqrt()/2*(y*y/(2*(1-tt))).exp();ey=(-y*(F+1)*delta).exp()/(1-(-y*delta).exp());k=2*c*delta*factor*ey;mc=mehler(tt,a,da)
   k0=(k/((F+1)*delta)).u
   for j,v in enumerate(mc):
    z=mul(v,k0 if j==0 else k.u)
    if best[j] is None or z<best[j]:best[j]=z
 def norm(a):return sqrtu(upsum(mul(v,v) for v in a))
 integ=norm(add(add(a,b),d) for a,b,d in zip(aliases,best,inner));d=I(add(phase,integ));E=(pi/2*d*(2+d)).u
 return {k:str(v) for k,v in {'phase_upper':phase,'alias_l2_upper':norm(aliases),'freq_l2_upper':norm(best),'inner_l2_upper':norm(inner),'E_head_upper':E}.items()}

if __name__=='__main__':
 raw=open(sys.argv[1],'rb').read();blob=sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
 if blob!=SRC:raise ValueError('wrong source Git blob: '+blob)
 contexts(int(sys.argv[2]) if len(sys.argv)>2 else P);out=run(json.loads(raw));print(json.dumps(out,indent=2))
 if not D(out['E_head_upper'])<D('1e-15'):raise ValueError('head error ceiling not established')
