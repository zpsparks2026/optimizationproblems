"""Independent P161 c1 check via Stein and even scalar Fourier quadrature.
No production grid/pairs. Requires IEEE binary64 correct basic ops/sqrt, gradual
underflow, NumPy exact int64 reduction under checked no-overflow bounds.
Run with assertions enabled. All transcendental enclosures use rational/Taylor.
"""
import numpy as np, math, json, time
from fractions import Fraction as F
np.seterr(under='ignore',over='raise',invalid='raise',divide='raise')
D=lambda x:np.nextafter(x,-np.inf); U=lambda x:np.nextafter(x,np.inf)
class I:
 def __init__(s,l,h=None):s.l=np.asarray(l,dtype=np.float64);s.h=s.l if h is None else np.asarray(h,dtype=np.float64)
 def __add__(s,t):t=ii(t);return I(D(s.l+t.l),U(s.h+t.h))
 __radd__=__add__
 def __neg__(s):return I(-s.h,-s.l)
 def __sub__(s,t):return s+-ii(t)
 def __rsub__(s,t):return ii(t)+-s
 def __mul__(s,t):
  t=ii(t);a=s.l*t.l;b=s.l*t.h;c=s.h*t.l;d=s.h*t.h
  return I(D(np.minimum(np.minimum(a,b),np.minimum(c,d))),U(np.maximum(np.maximum(a,b),np.maximum(c,d))))
 __rmul__=__mul__
 def __truediv__(s,t):t=ii(t);assert np.all((t.l>0)|(t.h<0));return s*I(D(1/t.h),U(1/t.l))
 def __rtruediv__(s,t):return ii(t)/s
 def sq(s):
  l=np.minimum(s.l*s.l,s.h*s.h);l=np.where((s.l<=0)&(s.h>=0),0,D(l));return I(np.maximum(l,0),U(np.maximum(s.l*s.l,s.h*s.h)))
 def ab(s):return np.maximum(abs(s.l),abs(s.h))
 def sqrt(s):assert np.all(s.l>=0);return I(np.maximum(0,D(np.sqrt(s.l))),U(np.sqrt(s.h)))
 def clip(s,l,h):
  a=np.maximum(s.l,l);b=np.minimum(s.h,h);assert np.all(a<=b);return I(a,b)
 def __getitem__(s,k):return I(s.l[k],s.h[k])
 def bounds(s):return [float(s.l),float(s.h)]
def ii(t):return t if isinstance(t,I) else I(t)
def rat(f):
 f=F(f);v=float(f);g=F.from_float(v);return I(D(v) if g>f else v,U(v) if g<f else v)
def atan(n,N):
 p=sum((F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(N)),F(0));q=p+F((-1)**N,(2*N+1)*n**(2*N+1));return min(p,q),max(p,q)
a0,a1=atan(5,30);b0,b1=atan(239,12);piL=16*a0-4*b1;piU=16*a1-4*b0
pi=I(rat(piL).l,rat(piU).h)
BF=list(map(F,['-91762684324025364521/50000000000000000000','2630271982013917217/6250000000000000000','-7544371695907842207/50000000000000000000','1412826035912896311/25000000000000000000','-1900116405707627717/100000000000000000000','106820616638860551/25000000000000000000']))
AF=list(map(F,['-683664790512221/5000000000000000','210251029030421/2500000000000000','-2136926142618817/50000000000000000','3815733882548219/250000000000000000']))
ELL=F(17234670337576735171,20000000000000000000);P1=F(905584516072086912,10**18)
T,K,M=64,8192,1024
Q=2**46
# Exact rational exponential guards; e^x positive x.
def exp_bounds(x,n=100):
 x=F(x);assert 0<=x<n+2
 t=F(1);s=t
 for j in range(1,n+1):t=t*x/j;s+=t
 return s,s+t*x/(n+1)/(1-x/(n+2))
def hyper(x):
 lo,hi=exp_bounds(x);return (hi-1/hi)/2,(hi+1/lo)/2

def analytic_guards():
 assert piL>F(25,8) and piU<F(22,7)
 assert sum(map(abs,AF))<1 and 4*sum(map(abs,BF))<10 and 4*ELL**2<3
 assert F(1,2)**22/math.factorial(22)<F(1,2**80)
 assert 2*F(1,2)**25/math.factorial(25)<F(1,2**100)
 L_im=F(1,2)+sum(abs(a)*hyper(F(j))[0] for j,a in enumerate(AF,1))
 L_re=sum(abs(a)*hyper(F(j))[1] for j,a in enumerate(AF,1))
 L_der=1+sum(2*j*abs(a)*hyper(F(j))[1] for j,a in enumerate(AF,1))
 B_im=ELL/8+sum(abs(b)*hyper(F(3*j,32))[0] for j,b in enumerate(BF,1))
 B_der=ELL+sum(F(3*j,4)*abs(b)*hyper(F(3*j,32))[1] for j,b in enumerate(BF,1))
 assert L_im<2 and L_re<2 and L_der<10 and B_im<F(1,2) and B_der<5
 assert exp_bounds(2)[1]<8 and 2*piU<9 and 10*8*7<1024
 # Fourier q tail: 2*1024/T * exp(-3(M+1)/64)/(1-exp(-3/64)).
 qtail=F(2*1024,T)/exp_bounds(F(3*(M+1),64))[0]/(1-1/exp_bounds(F(3,64))[0])
 assert qtail<F(1,10**17)
 # Central-period discrepancy for either q, <20 exp(-31²/2)/(1-exp(-1)).
 # exp(31²/2) >= exp(1)^480, and exp(1)>8/3.
 e=F(8,3);assert exp_bounds(1)[0]>e
 central=20/e**480/(1-1/e); assert central<F(1,10**190)
 # Off central period |S|>32 implies |G|>22, P <= 2exp(-22²/6).
 # q, periodic q <= 11; weighted B' <=5. Bound conservatively by 200 P.
 off=400/e**80; assert off<F(1,10**30)
 assert 2*piU*M/T<101
 # x Poisson alias < 20 exp(-49), tail < 10 exp(-128)/16.
 # Use rational series lower for tighter numerical guard.
 palias=20/exp_bounds(49)[0]; ptail=F(10,16)/e**128
 assert palias+ptail<F(1,10**19)
 assert 5*qtail+off+5*(2*M+1)*central<F(1,10**15)
 return {k:float(v) for k,v in locals().items() if isinstance(v,F)}

def trig(x):
 # The approximate quotient only selects an integer; reduction identity holds for any integer.
 k=np.rint((x.l/2+x.h/2)/(2*math.pi)).astype(np.int64)
 assert np.max(abs(k))<2**40
 z=(x-2*pi*I(k))/8
 assert np.max(z.ab())<=.5
 zz=z.sq();s=z;c=I(1);ts=z;tc=I(1)
 for j in range(1,11):
  ts=-ts*zz/((2*j)*(2*j+1));tc=-tc*zz/((2*j-1)*(2*j));s=s+ts;c=c+tc
 rem=I(-2.**-80,2.**-80);s=(s+rem).clip(-1,1);c=(c+rem).clip(-1,1)
 for _ in range(3):s,c=(2*s*c).clip(-1,1),(c.sq()-s.sq()).clip(-1,1)
 return s,c

def expneg(x):
 # Callers supply known nonpositive mathematical arguments.
 x=x.clip(-np.inf,0);z=x/2048;assert np.max(z.ab())<=.5
 t=I(1);s=t
 for j in range(1,25):t=t*z/j;s=s+t
 s=(s+I(-2.**-100,2.**-100)).clip(0,1)
 for _ in range(11):s=s.sq().clip(0,1)
 return s

def fun(x,co,ell,freq):
 z=I(x)*rat(ell);d=rat(ell)
 for j,a in enumerate(co,1):
  w=freq*j;sin,cos=trig(I(x)*rat(w));z=z+rat(a)*sin;d=d+rat(a*w)*cos
 return z,d

def isum(x):
 # All scaled endpoints exact powers of two; floor/ceil produce int64 under guard.
 l=np.floor(x.l*Q);h=np.ceil(x.h*Q);n=x.l.shape[-1]
 assert np.all(np.isfinite(l)) and np.all(np.isfinite(h))
 assert max(float(np.max(abs(l))),float(np.max(abs(h))))< (2**63-1)//n
 il=l.astype(np.int64).sum(axis=-1,dtype=np.int64);ih=h.astype(np.int64).sum(axis=-1,dtype=np.int64)
 return I(D(il.astype(np.float64))/Q,U(ih.astype(np.float64))/Q)

def main():
 start=time.monotonic();guard=analytic_guards();print('GUARDS',json.dumps(guard),flush=True)
 x=np.arange(2049)/128;B,Bd=fun(x,BF,ELL,F(3,4));phi=expneg(-I(x).sq()/2)/(2*pi).sqrt()
 w=np.full(2049,2.);w[0]=1;phi=phi*I(w)
 s=np.arange(-K//2,K//2)/128;L,Ld=fun(s,AF,F(1),F(2));g=(2/pi).sqrt()*expneg(-L.sq()/2);h=g*Ld
 _,cosgrid=trig(2*pi*I(np.arange(-K//2,K//2))/K)
 rindex=np.arange(-K//2,K//2,dtype=np.int64)
 qa=[];qb=[];pa=[];pb=[]
 for lo in range(0,M+1,16):
  m=np.arange(lo,min(lo+16,M+1),dtype=np.int64)[:,None]
  idx=(m*rindex+K//2)%K
  cg=cosgrid[idx]
  q1=isum(cg*g)/K;q2=isum(cg*h)/K
  _,cs=trig(2*pi*I(m)/T*B)
  p1=isum(cs*phi)/128;p2=isum(cs*phi*Bd)/128
  qa.append(q1);qb.append(q2);pa.append(p1);pb.append(p2)
  if lo%256==0:print('BATCH',lo,flush=True)
 def combine(arr):return I(np.concatenate([a.l for a in arr]),np.concatenate([a.h for a in arr]))
 a,b,p,d=map(combine,(qa,qb,pa,pb));assert len(a.l)==M+1
 # Per-coefficient analytic errors (alias + central discrepancy; x alias + truncation).
 a=a+I(-rat(F(2,10**17)).h,rat(F(2,10**17)).h);b=b+I(-rat(F(2,10**17)).h,rat(F(2,10**17)).h)
 p=p+I(-rat(F(1,10**19)).h,rat(F(1,10**19)).h);d=d+I(-rat(F(1,10**19)).h,rat(F(1,10**19)).h)
 weights=np.full(M+1,2.);weights[0]=1
 # Quantized summation encloses exact finite products, then omitted tail + off-period discrepancy.
 e=rat(F(1,10**15)).h
 A=isum(I(weights)*a*p.sq().sq())+I(-e,e)
 B1=isum(I(weights)*b*d*p.sq()*p)+I(-e,e)
 c=pi/2*(rat(P1)*A.sq()-4*B1.sq())
 out=dict(scope='actual independent c1 only; IEEE arithmetic assumptions; not full head, record or native receipt',A=A.bounds(),B1=B1.bounds(),c1=c.bounds(),width=float(U(c.h-c.l)),M=M,K=K,dx='1/128',T=T,analytic_guards=guard,seconds=time.monotonic()-start,controls={})
 assert c.l>0 and c.h-c.l<1e-8
 # Numerical diagnostic containment is not required: the older output is not certified.
 out['controls']['diagnostic_c1_inside']=bool(c.l<=.8826355000000009<=c.h)
 # Exact identity at zero frequency and sign checks; interval q/p mass of p should contain 1.
 assert p.l[0]<=1<=p.h[0];out['controls']['p_zero_mass']=True
 out['controls']['A_positive']=bool(A.l>0);out['controls']['B1_positive']=bool(B1.l>0)
 print(json.dumps(out,indent=2));open('result.json','w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
