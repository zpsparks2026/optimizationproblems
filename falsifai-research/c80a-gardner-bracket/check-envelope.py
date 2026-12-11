from fractions import Fraction as F
from math import factorial
E=lambda x,n:sum((x**k/F(factorial(k)) for k in range(n+1)),F(0))
assert E(F(75),150)>3*10**32
assert E(F(72),150)>F(10**32,6)
x=F(49,100); n=20
assert E(x,n)+x**(n+1)/factorial(n+1)/(1-x/F(n+2))<F(164,100)
assert F(35625,10**6)*F(1469,100)*F(164,100)<F(9,10)
assert F(1469,100)*F(164,100)*10<250
T=F(12)+F(1,768);r=F(1,32)
assert T*F(114,100)<F(1369,100)
assert F(1369,100)*F(35625,10**6)+F(35625,10**6)**2/2<x
hor=4*T*10**6/(3*10**32-1); vert=4*r*F(6,10**32)*10**6; tail=F(1,10**27)
assert hor+vert+tail<F(1,10**24)
m0=F(6,10**32)/12;m1=F(6,10**32);m2=12*m1+m0
assert 2*(m0+4*m1+4*m2)<tail
assert F('0.8330785997395')<F('0.8330785997395792')<F('0.8330785997395793')<F('0.8330785997396')
assert (F('0.8330785997396')-F('0.8330785997395'))/(F('0.8330785997395793')-F('0.8330785997395792'))==1000
print('PASS exact rational envelope and comparator inequalities')
print('horizontal upper ~',float(hor),'vertical upper ~',float(vert),'tail upper',float(tail))
