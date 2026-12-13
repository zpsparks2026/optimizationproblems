from itertools import product
from math import isqrt,gcd

def primes(n):
 n=abs(n);out=[]
 for p in range(2,isqrt(n)+1):
  if n%p==0:
   out.append(p)
   while n%p==0:n//=p
   if n==1:break
 if n>1:out.append(n)
 return out

def sf(n):
 out=1
 for p in primes(n):
  k=0
  while n%p==0:n//=p;k+=1
  if k%2:out*=p
 return out

def divs(n):
 out=[1]
 for p in primes(n):out += [p*x for x in out]
 return out

def classes(roots):
 r0,r1,r2=roots;assert r0==0 and r1<r2<0
 b1s=divs(r1*r2);b2s=divs(r1*(r1-r2));b3s=set(divs(r2*(r1-r2)));out=[]
 for b1,b2 in product(b1s,b2s):
  b3=sf(b1*b2)
  if b3 in b3s:out.extend([(b1,b2,b3),(-b1,b2,-b3)])
 print('roots',roots,'initial',len(out))
 for p in primes(r1*r2*(r1-r2)):
  e=11 if p==2 else 7 if p==3 else 2 if p<100 else 1;n=p**e
  def local(c):
   b1,b2,b3=c;s2={b2*i*i%n for i in range(n)};s3={b3*i*i%n for i in range(n)}
   for u in range(n):
    if (b1*u*u-r1)%n in s2 and (b1*u*u-r2)%n in s3:return True
   for t in range(0,n,p):
    if (b1-r1*t*t)%n in s2 and (b1-r2*t*t)%n in s3:return True
   return False
  out=[c for c in out if local(c)]
  print('prime',p,'exponent',e,'remaining',len(out))
 print(sorted(out));return out
c1=classes((0,-1753**2,-295**2));c2=classes((0,-59**4,-5**4))
assert len(c2)==8
for j in [1,2]: assert len({v[j] for v in c2})==8
# Include exceptional Kummer classes explicitly (the coordinate at a root is the
# product of its two differences, not zero).
roots=(0,-59**4,-5**4)
def signed_sf(x): return sf(abs(x))*(1 if x>0 else -1)
for i,r in enumerate(roots):
 v=tuple(signed_sf((r-roots[(i+1)%3])*(r-roots[(i+2)%3])) if j==i else signed_sf(r-z) for j,z in enumerate(roots))
 print('2-torsion',r,v);assert v in c2
# Literal order-4 point on E2 with x=59^2*5^2, y=59^2*5^2*(59^2+5^2).
x=59**2*5**2;y=x*(59**2+5**2);assert y*y==x*(x+59**4)*(x+5**4)
assert (x*x-59**4*5**4)==0 and y!=0
for p,n in [(13,16),(23,24)]:
 assert pow(-191%p,(p-1)//2,p)==1
 count=1+sum(1 if (z:=x*(x+59**4)*(x+5**4)%p)==0 else 2 if pow(z,(p-1)//2,p)==1 else 0 for x in range(p))
 assert count==n
assert all(191%p for p in [2,3,5,59,1753]) and 191 not in primes(59**4*5**4*(59**4-5**4))
from fractions import Fraction as F
h=16*F(13821,1000)*F(12725,1000)*F(1205,1000)/(2*F(13,10**6))
assert 2*h/F(69,100)+87+40+22<400000000
T=3200089197
assert F(23,25)*T>6*400000000
print('effective height upper',float(h),'width bits upper',float(2*h/F(69,100)+149),'finite cutoff',T,'all strengthened guards passed')
