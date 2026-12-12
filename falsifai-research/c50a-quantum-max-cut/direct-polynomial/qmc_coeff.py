from fractions import Fraction as Q
from math import factorial as fac, comb, prod
from functools import lru_cache

def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v),max(v)
def scalar(a,s):return mul(a,(s,s))
def square(a):return (0 if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))
def atan(q,N):
 a=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(N)),Q(0)); b=a+Q((-1)**N,(2*N+1)*q**(2*N+1));return min(a,b),max(a,b)
pi=add(scalar(atan(5,40),16),scalar(atan(239,20),-4)); eta=Q(51,100);N=96
@lru_cache(None)
def J(c,h):
 b=h//2
 if h%2==0:return Q(2**b*fac(b),prod(range(2*c+1,2*c+2*b+2,2)))
 return Q(fac(2*c)*fac(2*b+2),2*4**(c+b+1)*fac(c)*fac(b+1)*fac(c+b+1))
@lru_cache(None)
def angular(c,h,oblate):
 if not oblate:return (J(c,h),)*2
 a=sum((Q(comb(2*j,j),4**j)*eta**j*J(c+j,h) for j in range(N)),Q(0)); return a,a+eta**N/(1-eta)
def df(n):return prod(range(n,0,-2))
entries={'u':[(1,0,0,1,Q(1),True),(0,1,0,1,Q(1),True),(0,0,1,0,Q(7,10),True)],'t':[(1,0,1,0,Q(7,10),True),(0,1,1,0,Q(7,10),True),(0,0,0,1,Q(-1),True)],'p':[(0,1,0,0,Q(-1),False),(1,0,0,0,Q(1),False)]}
@lru_cache(None)
def moment(f,i,p,q,r):
 a,b,c,h,k,o=entries[f][i];a+=p;b+=q;c+=r;h+=p+q
 if (a%2 or b%2 or c%2):return Q(0),Q(0)
 assert h%2==int(f!='u') and (p+q+r)%2==int(f!='t')
 return scalar(angular(c//2,h,o),k*Q(df(a-1)*df(b-1)*df(p+q+r+1),df(a+b)))
def herm(n):return [(n-2*j,Q((-1)**j*fac(n),2**j*fac(j)*fac(n-2*j))) for j in range(n//2+1)]
factor={'u':(2/pi[1],2/pi[0]),'t':square(pi),'p':scalar(pi,2)}
def coeff(f,n):
 s=(Q(0),Q(0))
 for a in range(n+1):
  for b in range(n-a+1):
   c=n-a-b
   for i in range(len(entries[f])):
    m=(Q(0),Q(0))
    for p,A in herm(a):
     for q,B in herm(b):
      for r,C in herm(c):m=add(m,scalar(moment(f,i,p,q,r),A*B*C))
    s=add(s,scalar(square(m),Q(1,fac(a)*fac(b)*fac(c))))
 return mul(s,factor[f])
if __name__=='__main__':
 from qmc_independent import U,T,R
 for f,cs,parity in [('u',U,1),('t',T,0),('p',R,1)]:
  for j,v in enumerate(cs[:4]):
   n=2*j+parity;lo,hi=coeff(f,n);assert lo>=Q(v,10**15) and hi<Q(v+1,10**15),(f,n,v,float(lo),float(hi));print(f,n,v,'enclosed')
 print(moment.cache_info(),angular.cache_info())
