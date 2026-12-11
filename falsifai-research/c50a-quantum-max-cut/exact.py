# Independent exact spherical/Hermite projection certificate, stdlib only.
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial as fac, comb, isqrt
import json
from pathlib import Path
K=21; N=110; kap=Q(7,10); eta=1-kap*kap; lam=Q(62,1000); target=Q(6257,10000)
# Machin alternating bounds
def atan(q,n):
 s=sum(((-1)**j)*q**(2*j+1)/(2*j+1) for j in range(n));t=s+(-1)**n*q**(2*n+1)/(2*n+1);return min(s,t),max(s,t)
a,b=atan(Q(1,5),36); c,d=atan(Q(1,239),12);pi=(16*a-4*d,16*b-4*c)
assert Q(314159,100000)<pi[0]<pi[1]<Q(314160,100000)
# intervals represented as fixed-point integers, directed rounding
D=1<<180
def enc(x):return (x.numerator*D//x.denominator,-((-x.numerator*D)//x.denominator))
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,k):return (x[0]*k,x[1]*k) if k>=0 else (x[1]*k,x[0]*k)
def mul(x,y):
 a=[i*j for i in x for j in y];return min(a)//D,-((-max(a))//D)
def sq(x):
 l=0 if x[0]<=0<=x[1] else min(x[0]**2,x[1]**2); h=max(x[0]**2,x[1]**2);return l//D,-((-h)//D)
def divint(x,n):return x[0]//n,-((-x[1])//n)
def powq(x,n):return x**n
PI=(enc(pi[0])[0],enc(pi[1])[1]);INVPI=(enc(1/pi[1])[0],enc(1/pi[0])[1]);ONE=(D,D)
@lru_cache(None)
def df(n):return 1 if n<=0 else n*df(n-2)
# E[cos^p(phi) sin^q(phi)] for even p,q, otherwise zero
@lru_cache(None)
def az(p,q):return Q(df(p-1)*df(q-1),df(p+q)) if p%2==q%2==0 else Q(0)
# Integral_0^1 z^(2c) (1-z^2)^(h/2) dz; returns rational with pi factored out if h odd.
@lru_cache(None)
def iz(c,h):
 if h%2==0:
  b=h//2
  return Q(2**b*fac(b)*df(2*c-1),df(2*c+2*b+1))
 b=(h-1)//2
 return Q(df(2*c-1)*df(2*b+1),2*df(2*c+2*b+2))
weights=[Q(comb(2*r,r),4**r)*eta**r for r in range(N)]
tail=eta**N/(1-eta)
# For each nonzero monomial expectation: all odd-h integrals have pi factor;
# tail bound in units of pi for odd h conservatively use tail (pi>1).
@lru_cache(None)
def zint(c,h,den):
 if not den:return enc(iz(c,h))
 lo=sum(w*iz(c+r,h) for r,w in enumerate(weights)); hi=lo+tail
 return enc(lo)[0],enc(hi)[1]
# f in {u,t,p} = oblate radial, theta, phi. Components from spherical coordinates.
# entries (azimuth x power increment, y incr, z incr, horizontal incr, factor, denominator)
components={
 'u':[(1,0,0,1,Q(1),True),(0,1,0,1,Q(1),True),(0,0,1,0,kap,True)],
 't':[(1,0,1,0,kap,True),(0,1,1,0,kap,True),(0,0,0,1,Q(-1),True)],
 'p':[(0,1,0,0,Q(-1),False),(1,0,0,0,Q(1),False)]}
@lru_cache(None)
def moment(f,i,p,q,r):
 ap,aq,azr,hh,k,den=components[f][i]; a=az(p+ap,q+aq)
 if not a or (r+azr)%2:return (0,0)
 h=p+q+hh; n=p+q+r
 # theta even: radial E[R^n]=(n+1)!!; azimuth/z integral has pi factor.
 # phi odd: radial E[R^n]=2*(n+1)!!/2 *sqrt(2/pi)=(n+1)!! sqrt(2/pi); angular pi factor.
 # u odd: same radial sqrt(2/pi) factor but no angular pi factor.
 assert (h%2)==(f!='u') and n%2==(f!='t')
 radial=df(n+1)
 return mul(zint((r+azr)//2,h,den),enc(k*a*radial))
@lru_cache(None)
def herm(n):return [(n-2*j,(-1)**j*fac(n)//(2**j*fac(j)*fac(n-2*j))) for j in range(n//2+1)]
def coeff(f,n):
 total=(0,0)
 for a in range(n+1):
  for b in range(n-a+1):
   c=n-a-b; norm=fac(a)*fac(b)*fac(c)
   for i in range(len(components[f])):
    ap,aq,azr,*_=components[f][i]
    if (a+ap)%2 or (b+aq)%2 or (c+azr)%2:continue
    v=(0,0)
    for p,cp in herm(a):
     for q,cq in herm(b):
      for r,cr in herm(c):v=add(v,scale(moment(f,i,p,q,r),cp*cq*cr))
    total=add(total,divint(sq(v),norm))
 factor={'u':scale(INVPI,2),'t':sq(PI),'p':scale(PI,2)}[f]
 return mul(total,factor)

def generate():
 out={f:{} for f in components}
 for f in components:
  for n in range(0 if f=='t' else 1,K+1,2):
   l,h=coeff(f,n);assert l>=0 and l<=h;out[f][n]=(l,h)
  assert sum(v[0] for v in out[f].values())<=D
  print(f,[(n,float(Q(l,D)),float(Q(h-l,D))) for n,(l,h) in out[f].items()],flush=True)
 return out

def expbounds(x):
 assert 0<=x<=1
 s=sum((-x)**j/fac(j) for j in range(12)); return s,s+x**12/fac(12)
def sqrtlo(x):
 assert x>=0
 return Q(isqrt(x.numerator*(1<<100)//x.denominator),1<<50)
def evalpoly(cs,x):
 # exact rational lower; nonnegative coefficients, omitted terms nonnegative
 return sum(Q(l,D)*x**n for n,(l,h) in cs.items())
def cert(cs):
 # s=-x, 1/3<=x<=1: no common active neighbours by triangle constraint.
 def lower(x):
  z=(3*x-1)/2; C=expbounds(lam*(1-z))[0]; sn=sqrtlo(1-expbounds(2*lam*z)[1]);
  return 1+C*C*evalpoly(cs['u'],x)+C*sn*(evalpoly(cs['t'],x)+evalpoly(cs['p'],x))
 stack=[(Q(1,3),Q(1))]; cells=0; minmargin=None;maxdepth=0
 while stack:
  a,b=stack.pop(); gap=lower(a)-target*(1+3*b)
  if gap>=0:
   cells+=1;minmargin=gap if minmargin is None else min(minmargin,gap);maxdepth=max(maxdepth,b.denominator.bit_length());continue
  if b-a<Q(1,1<<24):raise ValueError(('unproved',float(a),float(b),float(gap)))
  m=(a+b)/2;stack.extend([(a,m),(m,b)])
 # For x in [1/5,1/3], YY <= lambda*(1-3x), T>=-1/2, numerator margin decreasing:
 # derivative <=1+3lambda/2-3target <0 (sum c<=1, n*x^(n-1)<=1).
 C2=expbounds(2*lam)[0];
 m1=1+C2*evalpoly(cs['u'],Q(1,3))-2*target
 # [0,1/5]: YY <= 1-C2, T>=-1/2. F0>= c1*x. affine margin endpoints.
 c1=Q(cs['u'][1][0],D); m0=(1+C2)/2-target; m2=(1+C2)/2+C2*c1/5-target*Q(8,5)
 # positive s: F0(s)<=s; theta/phi coefficient >=-1; numerator>=C2-s; margin endpoints.
 m3=C2-target; m4=C2-Q(1,3)
 assert min(m1,m0,m2,m3,m4)>0 and 1+3*lam/2-3*target<0
 result={'cells':cells,'min_cell_margin_approx':float(minmargin),'boundary_margins':[float(m) for m in [m1,m0,m2,m3,m4]],'max_denominator_bits':maxdepth}
 print('CERT',result,flush=True);return result
if __name__=='__main__':
 cs=generate(); result=cert(cs)
 Path(__file__).with_name('EXACT_RESULT.json').write_text(json.dumps({'K':K,'N':N,'scale':str(D),'kap':str(kap),'lambda':str(lam),'target':str(target),'coefficients':{f:{str(n):[str(l),str(h)] for n,(l,h) in v.items()} for f,v in cs.items()},'certificate':result,'scope':'exact conditional scalar envelope; Hermite/physical/rounding theorem proof must be independently verified; no native execution'},indent=2)+'\n')
