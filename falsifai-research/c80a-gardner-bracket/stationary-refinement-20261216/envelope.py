from fractions import Fraction as F
from math import factorial
# The inherited strip argument and uniform derivative proof are pinned in README.md.
T=F(12)+F(1,1024); r=F(1,32); h=F(1,512)
qlo,qmid,qhi=map(F,['0.56394908008455','0.563949080084565','0.56394908008458'])
qlim,qmax=map(F,['0.56394907949','0.56394908030'])
assert qlim<qlo<qmid<qhi<qmax
assert qmax/(1-qmax)<F('1.14')**2
assert T*F('1.14')<F('13.69')
d=F('0.035625'); assert d==r*F('1.14')
x=F('0.49'); n=20
E=lambda x,n:sum((x**k/F(factorial(k)) for k in range(n+1)),F(0))
assert F('13.69')*d+d*d/2<x
assert E(x,n)+x**(n+1)/factorial(n+1)/(1-x/F(n+2))<F('1.64')
assert d*F('14.69')*F('1.64')<F('0.9')
assert F('14.69')*F('1.64')*10<250
assert 2*F(25,8)*r/h==100
assert E(F(100),200)>10**43
assert E(F(72),150)>F(10**32,6)
M0=F(6,10**32)/12; M1=F(6,10**32); M2=12*M1+M0
horizontal=4*T*10**6/(10**43-1)
vertical=4*r*F(6,10**32)*10**6
tail=2*(M0+4*M1+4*M2)
assert horizontal+vertical+tail<F('1e-26')
stationary=F(12)*max(qmid-qlo,qhi-qmid)**2/4
assert stationary==F('6.75e-28')
a,b,c,d=map(F,['0.833078599739579233689','0.8330785997395792336890868','0.8330785997395792336890870','0.833078599739579233690'])
assert a<b<c<d
assert (d-a)/(c-b)==5000
print('PASS exact envelope; quadrature error < 1e-26; stationary correction =',stationary)
print('PASS exact endpoint ordering; width ratio =', (d-a)/(c-b))
