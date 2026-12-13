from fractions import Fraction as F
from math import comb,isqrt
A,B,D=1024,729,-191
N=16*3*(A*A-B*B)
assert A*A-B*B==5*59*1753
assert A==32**2 and B==27**2
assert (A+B)**2-(A-B)**2==1728**2
assert 1753+1728==59**2 and 1753-1728==5**2
for n in [A*A-B*B,59**4-5**4]: assert isqrt(n)**2!=n
assert D%8==1
for p in (3,5,59,1753,13,23): assert pow(D%p,(p-1)//2,p)==1
def count(p):
 return 1+sum(1 if (z:=x*(x-A*A)*(x-B*B)%p)==0 else 2 if pow(z,(p-1)//2,p)==1 else 0 for x in range(p))
assert count(13)==16 and count(23)==24
isog={3:7,5:7,7:17,11:13,13:7,17:7,19:7,37:19,43:17,67:17,163:17}
for ell,p in isog.items():
 ap=p+1-count(p);disc=(ap*ap-4*p)%ell
 assert p!=ell and N%p and pow(disc,(ell-1)//2,ell)==ell-1
 print('isogeny obstruction',ell,p,ap,disc)
mu=F(B*B,A*A)
def s(m): return sum(F(comb(2*n,n)**2,16**n)*m**n for n in range(9))
area=F(314159,100000)**2/A**2*s(mu)*s(1-mu)
assert area>F(13,10**6)
assert F(13821,1000)**2>191
# Gross-Zagier canonical-height upper bound, using stated L-values and c<=8.
h=64*F(13821,1000)*F(12725,1000)*F(1205,1000)/(2*F(13,10**6))
P=A*A*B*B;res=256*P**4*(A*A-B*B)**4
assert res<2**256
# h_x(2P)>=4 h_x(P)-259 ln2, so h_x(P)<=2 hhat(P)+87 ln2.
assert F(314159,100000)>3 and F(69,100)<F(2,3)+F(2,81)+F(2,1215) # ln2 positive atanh series
assert F(B*B,A*A)<F(51,100) and F(A*A,B*B)>F(19,10)
assert F(49,100)**2>F(1,5)
assert 2*h/F(69,100)+87+40+22<1600000000
T=11000000000
assert F(23,25)*T>6*1600000000
assert F(40547972,10000000)*3200089197+F(1,32)>T
# all-mask geometry and remainder / absorption checks
assert F(49,100)>F(435618001,10**9)+F(1,100)
assert F(496,1000)+F(435618001,10**9)+F(1,100)<1
assert 3-72*F(1,100)**2>2
assert F(2,1)**1>F(1024,729)
assert 6*F(1024,729)<9
assert 2*(4+4*F(1024,729))/720<1
print('height upper',float(h),'width bits upper',float(2*h/F(69,100)+149))
print('area lower',float(area),'cutoff',T,'all guards passed')
