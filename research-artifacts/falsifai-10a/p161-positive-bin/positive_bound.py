"""Outward binary64 arithmetic; exact integer positive convolutions. Requires IEEE binary64, correctly rounded basic operations and sqrt, gradual underflow."""
import numpy as np, math, json
from fractions import Fraction as F
from itertools import product
from collections import Counter
from scipy.ndimage import maximum_filter1d
np.seterr(under='ignore',over='raise',invalid='raise',divide='raise')
D=lambda x:np.nextafter(x,-np.inf); A=lambda x:np.nextafter(x,np.inf)
class I:
 def __init__(s,l,h=None):s.l=np.asarray(l,dtype=np.float64);s.h=s.l if h is None else np.asarray(h,dtype=np.float64)
 def __add__(s,t):t=ii(t);return I(D(s.l+t.l),A(s.h+t.h))
 __radd__=__add__
 def __neg__(s):return I(-s.h,-s.l)
 def __sub__(s,t):return s+-ii(t)
 def __rsub__(s,t):return ii(t)+-s
 def __mul__(s,t):
  t=ii(t);a=s.l*t.l;b=s.l*t.h;c=s.h*t.l;d=s.h*t.h;return I(D(np.minimum(np.minimum(a,b),np.minimum(c,d))),A(np.maximum(np.maximum(a,b),np.maximum(c,d))))
 __rmul__=__mul__
 def __truediv__(s,t):t=ii(t);assert np.all((t.l>0)|(t.h<0));return s*I(D(1/t.h),A(1/t.l))
 def sq(s):
  l=np.minimum(s.l*s.l,s.h*s.h);l=np.where((s.l<=0)&(s.h>=0),0,D(l));return I(np.maximum(l,0),A(np.maximum(s.l*s.l,s.h*s.h)))
 def ab(s):return np.maximum(np.abs(s.l),np.abs(s.h))
 def sqrt(s):assert np.all(s.l>=0);return I(np.maximum(0,D(np.sqrt(s.l))),A(np.sqrt(s.h)))
 def __pow__(s,n):
  assert n>=0
  if n==0:return I(1)
  if n==1:return s
  return s.sq()**(n//2) if n%2==0 else s*(s.sq()**(n//2))
 def clip(s,l,h):return I(np.maximum(s.l,l),np.minimum(s.h,h))
def ii(t):return t if isinstance(t,I) else I(t)
def rat(n,d=1):
 f=F(n,d);v=float(f);g=F.from_float(v);return I(D(v) if g>f else v,A(v) if g<f else v)
assert F(1,2)**24/math.factorial(24)<F(1,2**90)
assert 2*F(1,2)**25/math.factorial(25)<F(1,2**100)
assert F(8,3)**200>2**280
assert sum(F(1,math.factorial(i)) for i in range(5))>F(8,3)
def trig(x):
 z=x/2048;assert np.max(z.ab())<=.5
 zz=z.sq();s=z;c=I(1);ts=z;tc=I(1)
 for j in range(1,12):
  ts=-ts*zz/((2*j)*(2*j+1));tc=-tc*zz/((2*j-1)*(2*j));s=s+ts;c=c+tc
 rem=I(-2.**-90,2.**-90);s=(s+rem).clip(-1,1);c=(c+rem).clip(-1,1)
 for _ in range(11):s,c=(2*s*c).clip(-1,1),(c.sq()-s.sq()).clip(-1,1)
 return s,c
def expneg(z):
 assert np.max(z.h)<1e-300
 z=z.clip(-np.inf,0);y=z/32768;assert np.max(y.ab())<=.5
 t=I(1);s=t
 for k in range(1,25):t=t*y/k;s=s+t
 s=(s+I(-2.**-100,2.**-100)).clip(0,1)
 for _ in range(15):s=s.sq().clip(0,1)
 return s
b=[rat(-91762684324025364521,50000000000000000000),rat(2630271982013917217,6250000000000000000),rat(-7544371695907842207,50000000000000000000),rat(1412826035912896311,25000000000000000000),rat(-1900116405707627717,100000000000000000000),rat(106820616638860551,25000000000000000000)]
a=[rat(-683664790512221,5000000000000000),rat(210251029030421,2500000000000000),rat(-2136926142618817,50000000000000000),rat(3815733882548219,250000000000000000)]
ell=rat(17234670337576735171,20000000000000000000)
def atan(n,N):
 p=sum((F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(N)),F(0));q=p+F((-1)**N,(2*N+1)*n**(2*N+1));return min(p,q),max(p,q)
u,w=atan(5,30);v,z=atan(239,12);lo=16*u-4*z;hi=16*w-4*v
pi=I(rat(lo.numerator,lo.denominator).l,rat(hi.numerator,hi.denominator).h);assert pi.l>3

def ders(x,co,base,freq,delta):
 out=[I(x)*base,base,I(0),I(0),I(0)];G=[I(0),base,I(0),I(0),I(0),I(0)]
 for j,c in enumerate(co,1):
  w=freq*j;s,t=trig(I(x)*w)
  for k in range(5):out[k]=out[k]+c*w**k*[s,t,-s,-t][k%4]
  for k in range(1,6):G[k]=G[k]+I(c.ab())*w**k
 assert all(g.h<1024 for g in G)
 for k in range(5):
  e=(G[k+1]*delta).h;out[k]=out[k]+I(-e,e)
 return out,G

def parts(n):
 if not n:yield [];return
 for p in parts(n-1):
  yield p+[[n-1]]
  for i in range(len(p)):yield [v+[n-1] if i==j else v for j,v in enumerate(p)]
def profiles(q):
 d=Counter()
 for ix in product(range(4),repeat=q):
  vs=[]
  for par in parts(q):
   if all(len(set(ix[j] for j in block))==1 for block in par):
    e=np.zeros((4,4),int)
    for block in par:e[ix[block[0]],len(block)-1]+=1
    vs.append((len(par),e))
  for k,e in vs:
   for l,f in vs:d[(min(k,l),max(k,l),tuple(sorted(tuple(t) for t in e+f)))]+=1
 return d
P=[profiles(q) for q in range(5)];keys=sorted({e for p in P for k,l,es in p for e in es});assert len(keys)==25
assert all(sum(map(sum,es))<=8 for p in P for k,l,es in p);assert all(sum(p.values())<2**16 for p in P)
h=1/128;dx=1/1024;d=1/1024;scale=2**40;gs=2**24
x=np.arange(-20*1024,20*1024)*dx+dx/2;B,G=ders(x,b,ell,.75,dx/2)
idx=np.rint((B[0].l/2+B[0].h/2)/h).astype(np.int64);K=int(np.max(np.abs(idx)));dev=np.max((B[0]-I(idx*h)).ab());rad=math.ceil(float(A(4*dev))/d)+1
X=I(x-dx/2,x+dx/2);w=expneg(-X.sq()/2)/(2*pi).sqrt()*dx
weights={}
for e in keys:
 m=w
 for k,j in enumerate(e):
  if j:m=m*I(B[k+1].ab())**j
 v=A(m.h*scale);assert np.all(np.isfinite(v)) and np.all(v>=0);bins=[0]*(2*K+1)
 for i,z in zip(idx,v):bins[int(i)+K]+=math.ceil(float(z))
 weights[e]=bins
maxmass=max(sum(v) for v in weights.values());nb=math.ceil((4*maxmass.bit_length()+1)/8);base=1<<(8*nb);assert maxmass**4<base
pack={e:int.from_bytes(b''.join(z.to_bytes(nb,'little') for z in v),'little') for e,v in weights.items()};convs={};L=8*K+1
for p in P:
 for k,l,es in p:
  if es not in convs:
   v=math.prod(pack[e] for e in es);raw=v.to_bytes(L*nb,'little');arr=[int.from_bytes(raw[j:j+nb],'little') for j in range(0,len(raw),nb)];assert sum(arr)==math.prod(sum(weights[e]) for e in es);convs[es]=arr
print('PROFILE',len(keys),len(convs),'K',K,'max_dev',dev,'radius',rad,'packed_bytes',nb,flush=True)
step=int(h/d);y=np.arange(-4*K*step-rad,4*K*step+rad+1)*d;U,UG=ders(y,a,I(1),2,d/2);cy=np.arange(-4*K*step,4*K*step+1,step)+4*K*step+rad
caps=[]
for rn in [81,83,85,87,89]:
 r=rat(rn,100);v=1-r;ar=1+r;mu=v*U[0]/ar;var=r*v/ar
 M=[I(1),mu]
 for j in range(2,7):M.append(mu*M[-1]+(j-1)*var*M[-2])
 J=[None,[I(1)],[I(0),I(-1)/v],[-I(1)/v,I(0),I(1)/v.sq()],[I(0),I(3)/v.sq(),I(0),-I(1)/(v**3)]]
 H={}
 for p in range(5):
  for k in range(5-p):
   if p+k==0:continue
   hh=[I(0) for _ in range(4)]
   for par in parts(k):
    co=I(1)
    for bl in par:co=co*U[len(bl)]
    for j,c in enumerate(J[p+len(par)]):hh[j]=hh[j]+c*co
   H[p,k]=hh
 fact=I(2)/(pi*(1-r.sq()).sqrt());assert fact.h<2
 ex=expneg(-U[0].sq()/ar);cache={}
 for p in range(5):
  for q in range(5-p):
   if p+q==0:continue
   total=0
   for (k,l,es),m in P[q].items():
    key=p,k,l
    if key not in cache:
     hh,dd=H[p,k],H[p,l];g=I(0)
     for i in range(4):
      for j in range(4):g=g+hh[i]*dd[j]*M[i+j]
     sup=(ex*I(g.ab())).h;sup=maximum_filter1d(sup,size=2*rad+1,mode='constant',cval=-np.inf)[cy];assert np.all(np.isfinite(sup)) and np.all(sup>=0)
     cache[key]=[math.ceil(float(z)*gs) for z in sup]
    total+=m*sum(x*z for x,z in zip(convs[es],cache[key]))
   result=F(total,scale**4*gs)*F.from_float(float(fact.h))+F(1,2**35)
   cap=(result*10**8).__ceil__();caps.append([rn,p,q,cap]);print(rn,p,q,cap,float(result),flush=True)
print('CAPS_JSON',json.dumps(caps),flush=True)
