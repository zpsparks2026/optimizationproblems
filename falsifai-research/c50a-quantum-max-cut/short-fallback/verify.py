from fractions import Fraction as Q
from math import comb, factorial as fac, prod
from functools import lru_cache
import json
# Exact interval coefficient calculations (adapted from the author's pinned qmc_coeff.py).
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 v=[x*y for x in a for y in b];return min(v),max(v)
def scale(a,s):return mul(a,(s,s))
def square(a):return (0 if a[0]<=0<=a[1] else min(a[0]**2,a[1]**2),max(a[0]**2,a[1]**2))
def atan(q,N):
 a=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(N)),Q(0));b=a+Q((-1)**N,(2*N+1)*q**(2*N+1));return min(a,b),max(a,b)
pi=add(scale(atan(5,12),16),scale(atan(239,6),-4));eta=Q(51,100);N=32
@lru_cache(None)
def J(c,h):
 b=h//2
 if h%2==0:return Q(2**b*fac(b),prod(range(2*c+1,2*c+2*b+2,2)))
 return Q(fac(2*c)*fac(2*b+2),2*4**(c+b+1)*fac(c)*fac(b+1)*fac(c+b+1))
@lru_cache(None)
def angular(c,h,o):
 if not o:return (J(c,h),)*2
 a=sum((Q(comb(2*j,j),4**j)*eta**j*J(c+j,h) for j in range(N)),Q(0));return a,a+eta**N/(1-eta)
def df(n):return prod(range(n,0,-2))
entries={'u':[(1,0,0,1,Q(1),True),(0,1,0,1,Q(1),True),(0,0,1,0,Q(7,10),True)],'t':[(1,0,1,0,Q(7,10),True),(0,1,1,0,Q(7,10),True),(0,0,0,1,Q(-1),True)],'p':[(0,1,0,0,Q(-1),False),(1,0,0,0,Q(1),False)]}
@lru_cache(None)
def moment(f,i,p,q,r):
 a,b,c,h,k,o=entries[f][i];a+=p;b+=q;c+=r;h+=p+q
 if a%2 or b%2 or c%2:return Q(0),Q(0)
 assert h%2==int(f!='u') and (p+q+r)%2==int(f!='t')
 return scale(angular(c//2,h,o),k*Q(df(a-1)*df(b-1)*df(p+q+r+1),df(a+b)))
def herm(n):return [(n-2*j,Q((-1)**j*fac(n),2**j*fac(j)*fac(n-2*j))) for j in range(n//2+1)]
factor={'u':(2/pi[1],2/pi[0]),'t':square(pi),'p':scale(pi,2)}
def coeff(f,n):
 s=(Q(0),Q(0))
 for a in range(n+1):
  for b in range(n-a+1):
   c=n-a-b
   for i in range(len(entries[f])):
    m=(Q(0),Q(0))
    for p,A in herm(a):
     for q,B in herm(b):
      for r,C in herm(c):m=add(m,scale(moment(f,i,p,q,r),A*B*C))
    s=add(s,scale(square(m),Q(1,fac(a)*fac(b)*fac(c))))
 return mul(s,factor[f])
U=[84377,8664,2827];T=[72049,13559];R=[78539,9817];D=100000
A=Q(93988,D);B=Q(35213,D);L=Q(31,500);alpha=Q(6232,10000)
def padd(*ps):
 p=[Q(0)]*max(map(len,ps))
 for a in ps:
  for i,v in enumerate(a):p[i]+=v
 return p
def pmul(p,q):
 a=[Q(0)]*(len(p)+len(q)-1)
 for i,v in enumerate(p):
  for j,w in enumerate(q):a[i+j]+=v*w
 return a
def ph(cs,parity):
 return padd(*([Q(cs[j]*comb(n,i//2)*2**(i//2),D*3**n) if i%2==0 else Q(0) for i in range(2*n+1)] for j in range(len(cs)) for n in [2*j+parity]))
def margin(a=alpha,u=U):
 c=[A,0,A*L,0,A*L*L/2];sine=[0,B,0,-B*L/2]
 return padd([1-2*a,0,-2*a],pmul(pmul(c,c),ph(u,1)),pmul(pmul(c,sine),padd(ph(T,0),ph(R,1))))
def bern(p,a,b):
 n=len(p)-1
 q=[sum((p[j]*comb(j,i)*a**(j-i)*(b-a)**i for j in range(i,n+1)),Q(0)) for i in range(n+1)]
 return [sum((q[j]*Q(comb(i,j),comb(n,j)) for j in range(i+1)),Q(0)) for i in range(n+1)]
def floor9(x):return (x*10**9).__floor__()
if __name__=='__main__':
 checks=[]
 for f,cs,parity in [('u',U,1),('t',T,0),('p',R,1)]:
  for j,v in enumerate(cs):
   n=2*j+parity;lo,hi=coeff(f,n);assert lo>=Q(v,D);checks.append([f,n,v,floor9(lo-Q(v,D))])
 assert A<=sum(((-L)**j/Q(fac(j)) for j in range(8)),Q(0)) and B*B<=2*L and Q(5,12)>L/3
 p=margin();cells=[min(bern(p,Q(i,4),Q(i+1,4))) for i in range(4)];assert min(cells)>0
 c2=A*A;pu=sum(Q(v,D)*Q(1,3)**(2*j+1) for j,v in enumerate(U))
 other=[1+c2*pu-2*alpha,(1+c2)/2-alpha,(1+c2)/2+c2*Q(U[0],D)/5-alpha*Q(8,5),c2-alpha,c2-Q(1,3),3*alpha-1-3*L/2];assert min(other)>0
 # Negative controls target the sufficient envelope, not the actual ratio.
 neg=[min(min(bern(margin(Q(624,1000)),Q(i,4),Q(i+1,4))) for i in range(4)),min(min(bern(margin(u=U[:2]),Q(i,4),Q(i+1,4))) for i in range(4))];assert max(neg)<0
 target=Q(62319,100000);assert (alpha-target)/2>Q(11,10**7)
 print(json.dumps(dict(ideal=str(alpha),target=str(target),coefficient_checks=checks,degree=len(p)-1,bernstein_count=4*len(p),cell_min_floor9=list(map(floor9,cells)),other_margin_floor9=list(map(floor9,other)),negative_controls_floor9=list(map(floor9,neg)),normalized_remaining_margin=str((alpha-target)/2-Q(11,10**7))),indent=2))
