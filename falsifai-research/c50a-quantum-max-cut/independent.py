# Independent Fraction replay; Hermite recurrence, alternative Machin identity,
# exact moment arithmetic, decimal lower coefficients, ternary subdivision.
from fractions import Fraction as F
from math import factorial, comb, isqrt
from functools import cache
from pathlib import Path
import json
N=120; K=21; eta=F(51,100); kap=F(7,10); lam=F(31,500); alpha=F(6257,10000)
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cpow(a,n):
 out=(1,0)
 for _ in range(n):out=cmul(out,a)
 return out
v=cmul(cmul(cpow((18,1),12),cpow((57,1),8)),cpow((239,-1),5));assert v[0]==v[1]>0
# all angles sum to (0,1), so equal positive real/imag is pi/4; use alternating atan brackets.
def at(q,n=60):
 x=F(1,q);s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n));return s,s+x**(2*n+1)/(2*n+1)
a,b=at(18);c,d=at(57);e,f=at(239);pi=(48*a+32*c-20*f,48*b+32*d-20*e)
assert F(314159,100000)<pi[0]<pi[1]<F(314160,100000)
@cache
def df(n):return 1 if n<=0 else n*df(n-2)
@cache
def herm(n):
 if n==0:return (1,)
 if n==1:return (0,1)
 prev=herm(n-1);old=herm(n-2);r=[0]+list(prev)
 for i,k in enumerate(old):r[i]-=(n-1)*k
 return tuple(r)
@cache
def z0(c,h):
 # use beta recurrence in c: B(c+3/2,h/2+1)/B(c+1/2,h/2+1)
 if c:return z0(c-1,h)*F(2*c-1,2*c+h+1)
 if h==0:return F(1)
 if h==1:return F(1,4) # pi removed
 return z0(0,h-2)*F(h,h+1)
@cache
def ang(c,h,den):
 if not den:return z0(c,h),F(0)
 # binomial recurrence, rather than direct comb powers
 w=F(1);res=F(0)
 for r in range(N):
  res+=w*z0(c+r,h);w*=eta*F(2*r+1,2*r+2)
 return res,eta**N/(1-eta)
# radial prefactor pi factored out as in the analytic derivation
components={
 'u':[(1,0,0,1,F(1),True),(0,1,0,1,F(1),True),(0,0,1,0,kap,True)],
 't':[(1,0,1,0,kap,True),(0,1,1,0,kap,True),(0,0,0,1,F(-1),True)],
 'p':[(0,1,0,0,F(-1),False),(1,0,0,0,F(1),False)]}
@cache
def moment(f,i,p,q,r):
 a,b,c,h,scale,den=components[f][i];a+=p;b+=q;c+=r;h+=p+q
 if a%2 or b%2 or c%2:return F(0),F(0)
 az=F(comb(a,a//2)*comb(b,b//2),4**((a+b)//2)*comb((a+b)//2,a//2))
 l,err=ang(c//2,h,den);v=scale*az*df(p+q+r+1)
 return v*(l+err/2),abs(v)*err/2

def square_bounds(mid,err):
 l=mid-err;h=mid+err;return (F(0) if l<=0<=h else min(l*l,h*h)),max(l*l,h*h)
def coefficient(f,n):
 lo=F(0);hi=F(0)
 for a in range(n+1):
  for b in range(n-a+1):
   c=n-a-b;norm=factorial(a)*factorial(b)*factorial(c)
   for i in range(len(components[f])):
    ar,br,cr,*_=components[f][i]
    if (a+ar)%2 or (b+br)%2 or (c+cr)%2:continue
    mid=F(0);err=F(0)
    for p,ap in enumerate(herm(a)):
     if not ap:continue
     for q,bq in enumerate(herm(b)):
      if not bq:continue
      for r,cr in enumerate(herm(c)):
       if not cr:continue
       x,y=moment(f,i,p,q,r);m=ap*bq*cr;mid+=m*x;err+=abs(m)*y
    l,h=square_bounds(mid,err);lo+=l/norm;hi+=h/norm
 pf={'u':(2/pi[1],2/pi[0]),'t':(pi[0]**2,pi[1]**2),'p':(2*pi[0],2*pi[1])}[f]
 return lo*pf[0],hi*pf[1]

def floor(x,D):return x.numerator*D//x.denominator

def check():
 original=json.loads(Path(__file__).with_name('EXACT_RESULT.json').read_text());D=int(original['scale']);coeffs={f:{} for f in components};contained=0;phi_checks=0
 for f in components:
  for n in range(0 if f=='t' else 1,K+1,2):
   l,h=coefficient(f,n);a,b=map(int,original['coefficients'][f][str(n)]);assert F(a,D)<=l<=h<=F(b,D),(f,n,float(l-F(a,D)),float(F(b,D)-h));contained+=1
   coeffs[f][n]=F(floor(l,10**15),10**15)
   if f=='p':
    j=(n-1)//2;v=F(1,4)
    for r in range(j):v*=F((2*r+1)**2,4*(r+1)*(r+2))
    assert l<=v*pi[1] and v*pi[0]<=h;phi_checks+=1
  assert sum(coeffs[f].values())<=1
  print(f,'containment passed',flush=True)
 return coeffs,contained,phi_checks

def exp(x,upper=False):
 p=sum((-x)**j/factorial(j) for j in range(10));return p+x**10/factorial(10) if upper else p
def sqrt_floor(x):return F(isqrt(x.numerator*10**28//x.denominator),10**14)
def poly(c,x):return sum(a*x**n for n,a in c.items())
def run():
 cs,contained,phi=check();stack=[(F(1,3),F(1))];cells=0;minmargin=None
 def lb(a):
  z=(3*a-1)/2;C=exp(lam*(1-z));sin=sqrt_floor(1-exp(2*lam*z,True));return 1+C*C*poly(cs['u'],a)+C*sin*(poly(cs['t'],a)+poly(cs['p'],a))
 while stack:
  a,b=stack.pop();gap=lb(a)-alpha*(1+3*b)
  if gap>=0:cells+=1;minmargin=gap if minmargin is None else min(minmargin,gap);continue
  assert b-a>F(1,3**20),(a,b,gap)
  m=a+(b-a)/3;n=a+2*(b-a)/3;stack.extend([(a,m),(m,n),(n,b)])
 C=exp(2*lam);bound=1+C*poly(cs['u'],F(1,3))-2*alpha
 assert bound>0 and 1+3*lam/2-3*alpha<0
 assert min((1+C)/2-alpha,(1+C)/2+C*cs['u'][1]/5-alpha*F(8,5),C-alpha,C-F(1,3))>0
 # independent negative control at fixed scalar boundary, use original upper intervals and Parseval tail.
 original=json.loads(Path(__file__).with_name('EXACT_RESULT.json').read_text());D=int(original['scale']);x=F(1,3);u={int(n):(F(int(a),D),F(int(b),D)) for n,(a,b) in original['coefficients']['u'].items()};up=sum(h*x**n for n,(l,h) in u.items())+(1-sum(l for l,h in u.values()))*x**23
 assert (1+exp(2*lam,True)*up)/2<F(62571,100000)
 out={'contained_coefficients':contained,'independent_phi_series_checks':phi,'ternary_cells':cells,'min_margin_floor_1e15':floor(minmargin,10**15),'middle_boundary_margin_floor_1e15':floor(bound,10**15),'negative_overshoot_rejected':True,'scope':'independent exact Fraction coefficient and scalar replay; not native or full theorem'}
 print(out,flush=True);Path(__file__).with_name('INDEPENDENT_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
